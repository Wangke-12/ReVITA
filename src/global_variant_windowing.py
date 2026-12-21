#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import sys
import math
import multiprocessing as mp
from collections import defaultdict


if len(sys.argv) != 4:
    raise SystemExit("Usage: python global_variant_windowing.py <extracted_raw_variant_reads.txt> <read_stats.txt> <out_prefix>")

file_in = sys.argv[1]
stats_file = sys.argv[2]
out_prefix = sys.argv[3]

NORMAL_COVERAGE_FRAC = 0.70
RESCUE_STRICT_MIN_SHARED = 2
RESCUE_RELAXED_MIN_SHARED = 1
DEFAULT_WORKERS = 8
MAX_WORKERS = 8

try:
    REQUESTED_WORKERS = int(os.environ.get("REVITA_THREADS") or os.environ.get("SLURM_CPUS_PER_TASK") or DEFAULT_WORKERS)
except ValueError:
    REQUESTED_WORKERS = DEFAULT_WORKERS

WORKER_COUNT = max(1, min(REQUESTED_WORKERS, mp.cpu_count(), MAX_WORKERS))
FORK_AVAILABLE = "fork" in mp.get_all_start_methods()

_G_VARIANTS = None
_G_POS_TO_READS = None
_G_WINDOWS = None


def load_statistics(stats_path):
    avg_length = None
    ref_length = None

    with open(stats_path, "r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("Average_read_length:"):
                avg_length = int(float(line.split(":", 1)[1].strip()))
            elif line.startswith("Reference_length:"):
                ref_length = int(float(line.split(":", 1)[1].strip()))

    if avg_length is None or avg_length <= 0:
        raise RuntimeError("Invalid Average_read_length.")
    if ref_length is None or ref_length <= 0:
        raise RuntimeError("Invalid Reference_length.")

    return avg_length, ref_length


def normalize_variant_state(state):
    state = state.strip()
    if not state:
        return None

    if "|" in state:
        parts = [part.strip() for part in state.split("|") if part.strip()]
        base_state = next((part for part in parts if not part.startswith(("I>", "D>"))), None)
        if base_state is not None:
            return base_state.upper()
        if not parts:
            return None
        state = parts[0]

    if state.startswith("I>"):
        sequence = state[2:].strip().upper()
        return f"(I{sequence})" if sequence else None

    if state.startswith("D>"):
        sequence = state[2:].strip().upper()
        return f"(D{sequence})" if sequence else None

    return state.upper()


def load_extracted_reads(txt_file):
    variants = defaultdict(dict)
    all_positions = set()

    with open(txt_file, "r", encoding="utf-8") as handle:
        next(handle, None)
        for line in handle:
            line = line.strip()
            if not line or line.startswith(("=", "#")):
                continue

            parts = line.split("\t", 1)
            if len(parts) != 2:
                continue

            read_name = parts[0].strip()
            for item in parts[1].split(","):
                if ":" not in item:
                    continue

                pos_text, raw_state = item.split(":", 1)
                try:
                    pos = int(pos_text.strip())
                except ValueError:
                    continue

                state = normalize_variant_state(raw_state)
                if state is None:
                    continue

                variants[read_name][pos] = state
                all_positions.add(pos)

    return dict(variants), sorted(all_positions)


def build_position_to_reads(variants):
    pos_to_reads = defaultdict(set)
    for read_name, profile in variants.items():
        for pos in profile:
            pos_to_reads[pos].add(read_name)
    return pos_to_reads


def pattern_gap_count(pattern):
    return sum(state == "-" for state in pattern)


def pattern_to_string(pattern):
    return "".join(pattern)


def micro_cluster_profile_reads(profile_reads):
    if not profile_reads:
        return {}

    if not any("-" in pattern for pattern in profile_reads):
        return dict(sorted(profile_reads.items(), key=lambda item: (-len(item[1]), pattern_gap_count(item[0]), item[0])))

    sorted_items = sorted(profile_reads.items(), key=lambda item: (-len(item[1]), pattern_gap_count(item[0]), item[0]))
    active = {tuple(pattern): set(reads) for pattern, reads in sorted_items}
    sequences = [tuple(pattern) for pattern, _ in sorted_items]
    done = set()

    for i, sequence_i in enumerate(sequences):
        if sequence_i in done or sequence_i not in active:
            continue

        for j in range(i + 1, len(sequences)):
            sequence_j = sequences[j]
            if sequence_j in done or sequence_j not in active:
                continue
            if "-" not in sequence_i and "-" not in sequence_j:
                continue

            if any(a != "-" and b != "-" and a != b for a, b in zip(sequence_i, sequence_j)):
                continue

            merged_pattern = tuple(b if a == "-" and b != "-" else a for a, b in zip(sequence_i, sequence_j))
            reads_i = active.pop(sequence_i, set())
            reads_j = active.pop(sequence_j, set())
            active[merged_pattern] = reads_i | reads_j | active.pop(merged_pattern, set())
            sequence_i = merged_pattern
            done.add(sequence_j)

        done.add(sequences[i])

    return dict(sorted(active.items(), key=lambda item: (-len(item[1]), pattern_gap_count(item[0]), item[0])))


def process_window_chunk(chunk):
    start_idx, end_idx = chunk
    variants = _G_VARIANTS
    pos_to_reads = _G_POS_TO_READS
    global_windows = _G_WINDOWS

    if start_idx >= end_idx:
        return []

    first_window = global_windows[start_idx]
    window_size = len(first_window)
    min_required = max(1, int(window_size * NORMAL_COVERAGE_FRAC))
    read_touch_count = defaultdict(int)

    for pos in first_window:
        for read_name in pos_to_reads.get(pos, ()):
            read_touch_count[read_name] += 1

    results = []

    for win_idx in range(start_idx, end_idx):
        if win_idx > start_idx:
            previous_window = global_windows[win_idx - 1]
            current_window = global_windows[win_idx]
            old_pos = previous_window[0]
            new_pos = current_window[-1]

            for read_name in pos_to_reads.get(old_pos, ()):
                new_count = read_touch_count[read_name] - 1
                if new_count <= 0:
                    del read_touch_count[read_name]
                else:
                    read_touch_count[read_name] = new_count

            for read_name in pos_to_reads.get(new_pos, ()):
                read_touch_count[read_name] += 1

        win_positions = global_windows[win_idx]
        if not read_touch_count:
            continue

        win_profiles = defaultdict(set)
        for read_name, overlap_count in read_touch_count.items():
            if overlap_count >= min_required:
                pattern = tuple(variants[read_name].get(pos, "-") for pos in win_positions)
                win_profiles[pattern].add(read_name)

        clean_profile_reads = micro_cluster_profile_reads(win_profiles)
        clean_profiles = {pattern: len(reads) for pattern, reads in clean_profile_reads.items()}
        clean_profiles = dict(sorted(clean_profiles.items(), key=lambda item: (-item[1], pattern_gap_count(item[0]), item[0])))
        coverage_reads = sum(clean_profiles.values())

        if coverage_reads <= 0:
            continue

        results.append({
            "num": win_idx + 1,
            "start": win_positions[0],
            "end": win_positions[-1],
            "cov_reads": coverage_reads,
            "total_reads": len(read_touch_count),
            "variant_count": len(win_positions),
            "variant_list": ",".join(map(str, win_positions)),
            "patterns": clean_profiles,
            "pattern_reads": clean_profile_reads,
            "rescued": False,
            "rescue_level": ""
        })

    return results


def split_window_chunks(total_windows, worker_count):
    worker_count = max(1, min(worker_count, total_windows))
    base = total_windows // worker_count
    extra = total_windows % worker_count
    chunks = []
    start = 0

    for i in range(worker_count):
        size = base + (1 if i < extra else 0)
        end = start + size
        if start < end:
            chunks.append((start, end))
        start = end

    return chunks


def process_global_windows_fast(variants, pos_to_reads, global_windows):
    global _G_VARIANTS, _G_POS_TO_READS, _G_WINDOWS

    _G_VARIANTS = variants
    _G_POS_TO_READS = pos_to_reads
    _G_WINDOWS = global_windows

    total_windows = len(global_windows)
    num_workers = min(WORKER_COUNT, total_windows) if FORK_AVAILABLE else 1
    chunks = split_window_chunks(total_windows, num_workers)

    if num_workers == 1:
        chunk_results = [process_window_chunk(chunk) for chunk in chunks]
    else:
        context = mp.get_context("fork")
        with context.Pool(processes=num_workers) as pool:
            chunk_results = pool.map(process_window_chunk, chunks)

    window_map = {}
    for results in chunk_results:
        for entry in results:
            window_map[entry["num"]] = entry

    return window_map


def read_matches_anchor(read_profile, anchor_pos_to_idx, anchor_pattern, shared_positions, min_shared):
    matched = 0

    for pos in shared_positions:
        idx = anchor_pos_to_idx.get(pos)
        if idx is None or idx >= len(anchor_pattern):
            continue

        anchor_state = anchor_pattern[idx]
        if anchor_state == "-" or pos not in read_profile:
            continue
        if read_profile[pos] != anchor_state:
            return False

        matched += 1

    return matched >= min_shared


def collect_rescue_from_anchor(target_wid, anchor_wid, anchor_entry, variants, pos_to_reads, global_windows, min_shared):
    target_positions = global_windows[target_wid - 1]
    anchor_positions = global_windows[anchor_wid - 1]
    target_set = set(target_positions)
    anchor_set = set(anchor_positions)
    shared_positions = [pos for pos in anchor_positions if pos in target_set]
    new_positions = [pos for pos in target_positions if pos not in anchor_set]

    if not shared_positions or not new_positions:
        return {}

    candidate_reads = set()
    for pos in new_positions:
        candidate_reads.update(pos_to_reads.get(pos, ()))
    if not candidate_reads:
        return {}

    anchor_pos_to_idx = {pos: idx for idx, pos in enumerate(anchor_positions)}
    anchor_patterns = tuple(anchor_entry["patterns"])
    profile_reads = defaultdict(set)

    for read_name in candidate_reads:
        read_profile = variants.get(read_name)
        if not read_profile:
            continue

        if not any(pos in read_profile for pos in new_positions):
            continue

        if not any(read_matches_anchor(read_profile, anchor_pos_to_idx, pattern, shared_positions, min_shared) for pattern in anchor_patterns):
            continue

        target_pattern = tuple(read_profile.get(pos, "-") for pos in target_positions)
        profile_reads[target_pattern].add(read_name)

    return profile_reads


def rescue_target_window(target_wid, window_map, variants, pos_to_reads, global_windows):
    neighbor_wids = [wid for wid in (target_wid - 1, target_wid + 1) if wid in window_map]
    if not neighbor_wids:
        return None

    def collect_with_level(min_shared):
        merged_profile_reads = defaultdict(set)
        for anchor_wid in neighbor_wids:
            profile_reads = collect_rescue_from_anchor(
                target_wid,
                anchor_wid,
                window_map[anchor_wid],
                variants,
                pos_to_reads,
                global_windows,
                min_shared
            )
            for pattern, reads in profile_reads.items():
                merged_profile_reads[pattern].update(reads)
        return merged_profile_reads

    raw_profile_reads = collect_with_level(RESCUE_STRICT_MIN_SHARED)
    rescue_level = "STRICT"

    if not raw_profile_reads:
        raw_profile_reads = collect_with_level(RESCUE_RELAXED_MIN_SHARED)
        rescue_level = "RELAXED"

    if not raw_profile_reads:
        return None

    clean_profile_reads = micro_cluster_profile_reads(raw_profile_reads)
    if not clean_profile_reads:
        return None

    clean_patterns = {pattern: len(reads) for pattern, reads in clean_profile_reads.items()}
    clean_patterns = dict(sorted(clean_patterns.items(), key=lambda item: (-item[1], pattern_gap_count(item[0]), item[0])))
    all_support_reads = set()
    for reads in clean_profile_reads.values():
        all_support_reads.update(reads)

    positions = global_windows[target_wid - 1]
    return {
        "num": target_wid,
        "start": positions[0],
        "end": positions[-1],
        "cov_reads": len(all_support_reads),
        "total_reads": len(all_support_reads),
        "variant_count": len(positions),
        "variant_list": ",".join(map(str, positions)),
        "patterns": clean_patterns,
        "pattern_reads": clean_profile_reads,
        "rescued": True,
        "rescue_level": rescue_level
    }


def rescue_missing_windows(window_map, variants, pos_to_reads, global_windows):
    total_windows = len(global_windows)
    initial_missing = [wid for wid in range(1, total_windows + 1) if wid not in window_map]
    if not initial_missing:
        return [], []

    remaining = set(initial_missing)
    round_id = 0

    while remaining and round_id < total_windows:
        round_id += 1
        progress = False

        for wid in sorted(remaining):
            if wid in window_map:
                continue

            entry = rescue_target_window(wid, window_map, variants, pos_to_reads, global_windows)
            if entry is None:
                continue

            window_map[wid] = entry
            remaining.remove(wid)
            progress = True

        if not progress:
            break

    rescued = sorted(set(initial_missing) - remaining)
    return rescued, sorted(remaining)


def write_global_window_file(window_map, global_windows, out_pref):
    out_file = f"{out_pref}_fixed_windows.txt"
    out_dir = os.path.dirname(os.path.abspath(out_file))
    os.makedirs(out_dir, exist_ok=True)

    header = (
        "Window number\tStart position\tEnd position\t"
        "Coverage reads count\tTotal reads in the window\t"
        "Coverage variant count\tVariant site list\t"
        "Variant combination count\tCombination and count\t"
        "Rescued\tRescue level"
    )

    with open(out_file, "w", encoding="utf-8") as handle:
        handle.write(f"# Global Fixed Window Output (L={len(global_windows[0]) if global_windows else 0})\n")
        handle.write(header + "\n")

        for wid in sorted(window_map):
            entry = window_map[wid]
            pattern_string = "; ".join(f"{pattern_to_string(pattern)}:{count}" for pattern, count in entry["patterns"].items())
            combination_count = len(entry["patterns"])
            rescued = "YES" if entry.get("rescued") else "NO"
            rescue_level = entry.get("rescue_level", "") if entry.get("rescued") else "-"

            handle.write(
                f"{entry['num']}\t{entry['start']}\t{entry['end']}\t"
                f"{entry['cov_reads']}\t{entry['total_reads']}\t"
                f"{entry['variant_count']}\t{entry['variant_list']}\t"
                f"{combination_count}\t{pattern_string}\t"
                f"{rescued}\t{rescue_level}\n"
            )

    return out_file



def write_all_pattern_reads(out_pref, window_map):
    out_file = f"{out_pref}_all_pattern_reads.txt"
    with open(out_file, "w", encoding="utf-8") as handle:
        handle.write("Window_ID\tPattern\tRead_Count\tRead_Names\n")
        for wid in sorted(window_map):
            entry = window_map[wid]
            for pattern, reads in sorted(entry.get("pattern_reads", {}).items(), key=lambda item: (-len(item[1]), pattern_gap_count(item[0]), item[0])):
                handle.write(f"{wid}\t{pattern_to_string(pattern)}\t{len(reads)}\t{','.join(sorted(reads))}\n")
    return out_file


def main():
    avg_read_length, ref_length = load_statistics(stats_file)
    variants, all_variant_positions = load_extracted_reads(file_in)

    if not all_variant_positions:
        raise RuntimeError("No valid variant sites loaded; cannot perform window partitioning.")

    variant_density = len(all_variant_positions) / ref_length
    calc_l = variant_density * avg_read_length * 0.1
    current_window_size = max(5, min(25, int(round(calc_l))))
    fixed_window_size = max(1, int(round(current_window_size - math.sqrt(current_window_size))))

    global_windows = [
        all_variant_positions[i:i + fixed_window_size]
        for i in range(len(all_variant_positions) - fixed_window_size + 1)
    ]

    if not global_windows:
        raise RuntimeError("Number of valid variant sites is smaller than the fixed window size; cannot generate windows.")

    pos_to_reads = build_position_to_reads(variants)
    window_map = process_global_windows_fast(variants, pos_to_reads, global_windows)
    normal_window_count = len(window_map)
    rescued, unresolved = rescue_missing_windows(window_map, variants, pos_to_reads, global_windows)
    window_file = write_global_window_file(window_map, global_windows, out_prefix)
    write_all_pattern_reads(out_prefix, window_map)

    print(
        f"[*] Global windowing completed (L={fixed_window_size}): "
        f"{len(window_map)}/{len(global_windows)} windows "
        f"(normal={normal_window_count}, rescued={len(rescued)}, unresolved={len(unresolved)}) -> {window_file}"
    )


if __name__ == "__main__":
    main()
