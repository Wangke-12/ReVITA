#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import sys
import os
import math
import multiprocessing as mp
from collections import defaultdict

try:
    mp.set_start_method("fork", force=True)
except RuntimeError:
    pass

if len(sys.argv) != 4:
    print("Usage: python global_variant_windowing.py <extracted_raw_variant_reads.txt> <read_stats.txt> <out_prefix>")
    sys.exit(1)

file_in = sys.argv[1]
stats_file = sys.argv[2]
out_prefix = sys.argv[3]

NORMAL_COVERAGE_FRAC = 0.70
RESCUE_STRICT_MIN_SHARED = 2
RESCUE_RELAXED_MIN_SHARED = 1

_G_VARIANTS = None
_G_POS_TO_READS = None
_G_WINDOWS = None


def load_statistics(stats_path):
    avg_length, depth, ref_length = None, None, None
    with open(stats_path, 'r', encoding='utf-8') as f:
        for line in f:
            if line.startswith("Average_read_length:"):
                avg_length = int(float(line.split(':', 1)[1].strip()))
            elif line.startswith("Sequencing_depth:"):
                depth = float(line.split(':', 1)[1].strip())
            elif line.startswith("Reference_length:"):
                ref_length = int(float(line.split(':', 1)[1].strip()))

    if avg_length is None or avg_length <= 0:
        raise RuntimeError("Invalid Average_read_length.")
    if ref_length is None or ref_length <= 0:
        raise RuntimeError("Invalid Reference_length.")

    return avg_length, depth, ref_length


def normalize_variant_state(state):
    state = state.strip()
    if not state:
        return None

    if '|' in state:
        parts = [x.strip() for x in state.split('|') if x.strip()]
        for part in parts:
            if not part.startswith('I>') and not part.startswith('D>'):
                return part.upper()
        state = parts[0]

    if state.startswith('I>'):
        seq = state[2:].strip().upper()
        return f"(I{seq})" if seq else None

    if state.startswith('D>'):
        seq = state[2:].strip().upper()
        return f"(D{seq})" if seq else None

    return state.upper()


def load_extracted_reads(txt_file):
    variants = defaultdict(dict)
    all_positions = set()

    with open(txt_file, 'r', encoding='utf-8') as f:
        f.readline()

        for line in f:
            line = line.strip()
            if not line or line.startswith('=') or line.startswith('#'):
                continue

            parts = line.split('\t')
            if len(parts) < 2:
                continue

            read_name = parts[0].strip()

            for item in parts[1].split(', '):
                if ':' not in item:
                    continue

                pos_str, raw_state = item.split(':', 1)
                try:
                    pos = int(pos_str)
                except ValueError:
                    continue

                state = normalize_variant_state(raw_state.strip())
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
    return sum(1 for state in pattern if state == '-')


def pattern_to_string(pattern):
    return ''.join(pattern)


def micro_cluster_profiles(profiles):
    if not profiles:
        return {}

    if not any('-' in pattern for pattern in profiles):
        return dict(sorted(profiles.items(), key=lambda x: (-x[1], pattern_gap_count(x[0]), x[0])))

    sorted_items = sorted(profiles.items(), key=lambda x: (-x[1], pattern_gap_count(x[0]), x[0]))
    active = {tuple(pattern): count for pattern, count in sorted_items}
    seqs = [tuple(pattern) for pattern, _ in sorted_items]
    done = set()

    for i in range(len(seqs)):
        s_i = seqs[i]
        if s_i in done or s_i not in active:
            continue

        count_i = active[s_i]

        for j in range(i + 1, len(seqs)):
            s_j = seqs[j]
            if s_j in done or s_j not in active:
                continue

            if '-' not in s_i and '-' not in s_j:
                continue

            is_match = True
            for idx in range(len(s_i)):
                if s_i[idx] != '-' and s_j[idx] != '-' and s_i[idx] != s_j[idx]:
                    is_match = False
                    break

            if not is_match:
                continue

            new_i = list(s_i)
            for idx in range(len(new_i)):
                if new_i[idx] == '-' and s_j[idx] != '-':
                    new_i[idx] = s_j[idx]

            new_tuple = tuple(new_i)
            c_i = active.pop(s_i, count_i)
            c_j = active.pop(s_j, active.get(s_j, 0))
            active[new_tuple] = active.get(new_tuple, 0) + c_i + c_j

            s_i = new_tuple
            count_i = active[s_i]
            done.add(s_j)

        done.add(seqs[i])

    return dict(sorted(active.items(), key=lambda x: (-x[1], pattern_gap_count(x[0]), x[0])))


def micro_cluster_profile_reads(profile_reads):
    if not profile_reads:
        return {}

    if not any('-' in pattern for pattern in profile_reads):
        return dict(sorted(profile_reads.items(), key=lambda x: (-len(x[1]), pattern_gap_count(x[0]), x[0])))

    sorted_items = sorted(profile_reads.items(), key=lambda x: (-len(x[1]), pattern_gap_count(x[0]), x[0]))
    active = {tuple(pattern): set(reads) for pattern, reads in sorted_items}
    seqs = [tuple(pattern) for pattern, _ in sorted_items]
    done = set()

    for i in range(len(seqs)):
        s_i = seqs[i]
        if s_i in done or s_i not in active:
            continue

        for j in range(i + 1, len(seqs)):
            s_j = seqs[j]
            if s_j in done or s_j not in active:
                continue

            if '-' not in s_i and '-' not in s_j:
                continue

            is_match = True
            for idx in range(len(s_i)):
                if s_i[idx] != '-' and s_j[idx] != '-' and s_i[idx] != s_j[idx]:
                    is_match = False
                    break

            if not is_match:
                continue

            new_i = list(s_i)
            for idx in range(len(new_i)):
                if new_i[idx] == '-' and s_j[idx] != '-':
                    new_i[idx] = s_j[idx]

            new_tuple = tuple(new_i)
            reads_i = active.pop(s_i, set())
            reads_j = active.pop(s_j, set())
            merged_reads = set(reads_i) | set(reads_j) | set(active.pop(new_tuple, set()))

            active[new_tuple] = merged_reads
            s_i = new_tuple
            done.add(s_j)

        done.add(seqs[i])

    return dict(sorted(active.items(), key=lambda x: (-len(x[1]), pattern_gap_count(x[0]), x[0])))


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

        for read_name in sorted(read_touch_count):
            overlap_count = read_touch_count[read_name]
            if overlap_count < min_required:
                continue

            read_profile = variants[read_name]
            pattern = tuple(read_profile.get(pos, '-') for pos in win_positions)
            win_profiles[pattern].add(read_name)

        clean_profile_reads = micro_cluster_profile_reads(win_profiles)
        clean_profiles = {pattern: len(reads) for pattern, reads in clean_profile_reads.items()}
        clean_profiles = dict(sorted(clean_profiles.items(), key=lambda x: (-x[1], pattern_gap_count(x[0]), x[0])))

        coverage_reads = sum(clean_profiles.values())
        if coverage_reads <= 0:
            continue

        results.append({
            'num': win_idx + 1,
            'start': win_positions[0],
            'end': win_positions[-1],
            'cov_reads': coverage_reads,
            'total_reads': len(read_touch_count),
            'variant_count': len(win_positions),
            'variant_list': ",".join(map(str, win_positions)),
            'patterns': clean_profiles,
            'rescued': False,
            'pattern_reads': clean_profile_reads,
            'rescue_anchors': [],
            'rescue_level': ''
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
    available_cores = max(1, mp.cpu_count() - 1)
    num_workers = min(available_cores, total_windows)

    chunks = split_window_chunks(total_windows, num_workers)

    if num_workers == 1:
        chunk_results = [process_window_chunk(chunks[0])]
    else:
        with mp.Pool(processes=num_workers) as pool:
            chunk_results = pool.map(process_window_chunk, chunks)

    window_map = {}
    for results in chunk_results:
        for entry in results:
            window_map[entry['num']] = entry

    return window_map


def read_matches_anchor(read_profile, anchor_positions, anchor_pattern, shared_positions, min_shared):
    pos_to_idx = {pos: idx for idx, pos in enumerate(anchor_positions)}
    matched = 0

    for pos in shared_positions:
        idx = pos_to_idx.get(pos)
        if idx is None or idx >= len(anchor_pattern):
            continue

        anchor_state = anchor_pattern[idx]
        if anchor_state == '-':
            continue

        if pos not in read_profile:
            continue

        read_state = read_profile[pos]
        if read_state != anchor_state:
            return False, matched

        matched += 1

    return matched >= min_shared, matched


def collect_rescue_from_anchor(target_wid, anchor_wid, anchor_entry, variants, pos_to_reads, global_windows, min_shared):
    target_positions = global_windows[target_wid - 1]
    anchor_positions = global_windows[anchor_wid - 1]

    target_set = set(target_positions)
    anchor_set = set(anchor_positions)

    shared_positions = [pos for pos in anchor_positions if pos in target_set]
    new_positions = [pos for pos in target_positions if pos not in anchor_set]

    if not shared_positions or not new_positions:
        return {}, set()

    candidate_reads = set()
    for pos in new_positions:
        candidate_reads.update(pos_to_reads.get(pos, set()))

    if not candidate_reads:
        return {}, set()

    profile_reads = defaultdict(set)
    accepted_reads = set()
    anchor_patterns = list(anchor_entry['patterns'].keys())

    for read_name in sorted(candidate_reads):
        read_profile = variants.get(read_name, {})
        if not read_profile:
            continue

        if not any(pos in read_profile for pos in new_positions):
            continue

        matched_any = False
        for anchor_pattern in anchor_patterns:
            ok, matched = read_matches_anchor(
                read_profile,
                anchor_positions,
                anchor_pattern,
                shared_positions,
                min_shared
            )
            if ok:
                matched_any = True
                break

        if not matched_any:
            continue

        target_pattern = tuple(read_profile.get(pos, '-') for pos in target_positions)
        profile_reads[target_pattern].add(read_name)
        accepted_reads.add(read_name)

    return profile_reads, accepted_reads


def rescue_target_window(target_wid, window_map, variants, pos_to_reads, global_windows):
    neighbor_wids = []
    if target_wid - 1 in window_map:
        neighbor_wids.append(target_wid - 1)
    if target_wid + 1 in window_map:
        neighbor_wids.append(target_wid + 1)

    if not neighbor_wids:
        return None

    def collect_with_level(min_shared):
        merged_profile_reads = defaultdict(set)
        accepted_all = set()
        used_anchors = []

        for anchor_wid in sorted(neighbor_wids):
            anchor_entry = window_map[anchor_wid]
            profile_reads, accepted = collect_rescue_from_anchor(
                target_wid,
                anchor_wid,
                anchor_entry,
                variants,
                pos_to_reads,
                global_windows,
                min_shared
            )
            if not profile_reads:
                continue

            used_anchors.append(anchor_wid)
            for pattern, reads in profile_reads.items():
                merged_profile_reads[pattern].update(reads)
            accepted_all.update(accepted)

        return merged_profile_reads, accepted_all, used_anchors

    raw_profile_reads, accepted_reads, used_anchors = collect_with_level(RESCUE_STRICT_MIN_SHARED)
    rescue_level = "STRICT"

    if not raw_profile_reads:
        raw_profile_reads, accepted_reads, used_anchors = collect_with_level(RESCUE_RELAXED_MIN_SHARED)
        rescue_level = "RELAXED"

    if not raw_profile_reads:
        return None

    clean_profile_reads = micro_cluster_profile_reads(raw_profile_reads)
    if not clean_profile_reads:
        return None

    clean_patterns = {pattern: len(reads) for pattern, reads in clean_profile_reads.items()}
    clean_patterns = dict(sorted(clean_patterns.items(), key=lambda x: (-x[1], pattern_gap_count(x[0]), x[0])))

    all_support_reads = set()
    for reads in clean_profile_reads.values():
        all_support_reads.update(reads)

    positions = global_windows[target_wid - 1]

    return {
        'num': target_wid,
        'start': positions[0],
        'end': positions[-1],
        'cov_reads': len(all_support_reads),
        'total_reads': len(all_support_reads),
        'variant_count': len(positions),
        'variant_list': ",".join(map(str, positions)),
        'patterns': clean_patterns,
        'rescued': True,
        'pattern_reads': clean_profile_reads,
        'rescue_anchors': sorted(set(used_anchors)),
        'rescue_level': rescue_level
    }


def rescue_missing_windows(window_map, variants, pos_to_reads, global_windows):
    total_windows = len(global_windows)
    originally_present = set(window_map)
    initial_missing = [wid for wid in range(1, total_windows + 1) if wid not in originally_present]

    if not initial_missing:
        return [], [], [], []

    remaining = set(initial_missing)
    rescue_records = []
    round_id = 0

    while remaining and round_id < total_windows:
        round_id += 1
        progress = False

        for wid in sorted(list(remaining)):
            if wid in window_map:
                remaining.remove(wid)
                continue

            entry = rescue_target_window(wid, window_map, variants, pos_to_reads, global_windows)
            if entry is None:
                continue

            window_map[wid] = entry
            remaining.remove(wid)
            progress = True

            rescue_records.append({
                'window': wid,
                'anchors': ','.join(map(str, entry['rescue_anchors'])),
                'level': entry['rescue_level'],
                'support_reads': entry['cov_reads'],
                'patterns': '; '.join(f"{pattern_to_string(pattern)}:{count}" for pattern, count in entry['patterns'].items())
            })

        if not progress:
            break

    rescued = sorted(set(initial_missing) - remaining)
    unresolved = sorted(remaining)

    return initial_missing, rescued, unresolved, rescue_records


def write_global_window_file(window_map, global_windows, out_pref):
    out_file = f"{out_pref}_fixed_windows.txt"

    header = (
        "Window number\tStart position\tEnd position\t"
        "Coverage reads count\tTotal reads in the window\t"
        "Coverage variant count\tVariant site list\t"
        "Variant combination count\tCombination and count\t"
        "Rescued\tRescue level"
    )

    with open(out_file, 'w', encoding='utf-8') as f:
        f.write(f"# Global Fixed Window Output (L={len(global_windows[0]) if global_windows else 0})\n")
        f.write(header + "\n")

        for wid in sorted(window_map):
            entry = window_map[wid]
            pattern_string = "; ".join(f"{pattern_to_string(pattern)}:{count}" for pattern, count in entry['patterns'].items())
            combination_count = len(entry['patterns'])
            rescued = "YES" if entry.get('rescued') else "NO"
            rescue_level = entry.get('rescue_level', '') if entry.get('rescued') else '-'

            f.write(
                f"{entry['num']}\t{entry['start']}\t{entry['end']}\t"
                f"{entry['cov_reads']}\t{entry['total_reads']}\t"
                f"{entry['variant_count']}\t{entry['variant_list']}\t"
                f"{combination_count}\t{pattern_string}\t"
                f"{rescued}\t{rescue_level}\n"
            )

    return out_file


def write_rescue_summary(out_pref, initial_missing, rescued, unresolved, rescue_records):
    out_file = f"{out_pref}_missing_window_rescue_summary.txt"

    with open(out_file, 'w', encoding='utf-8') as f:
        f.write(f"# Initial_Missing\t{','.join(map(str, initial_missing)) if initial_missing else '-'}\n")
        f.write(f"# Rescued_Windows\t{','.join(map(str, rescued)) if rescued else '-'}\n")
        f.write(f"# Unresolved_Windows\t{','.join(map(str, unresolved)) if unresolved else '-'}\n")
        f.write("Window_ID\tAnchor_Windows\tRescue_Level\tUnique_Support_Reads\tPatterns\n")

        for record in sorted(rescue_records, key=lambda x: x['window']):
            f.write(
                f"{record['window']}\t{record['anchors']}\t"
                f"{record['level']}\t{record['support_reads']}\t"
                f"{record['patterns']}\n"
            )

    return out_file


def write_all_pattern_reads(out_pref, window_map):
    out_file = f"{out_pref}_all_pattern_reads.txt"

    with open(out_file, 'w', encoding='utf-8') as f:
        f.write("Window_ID\tPattern\tRead_Count\tRead_Names\n")

        for wid in sorted(window_map):
            entry = window_map[wid]

            for pattern, reads in sorted(
                entry.get('pattern_reads', {}).items(),
                key=lambda x: (-len(x[1]), pattern_gap_count(x[0]), x[0])
            ):
                f.write(
                    f"{wid}\t{pattern_to_string(pattern)}\t"
                    f"{len(reads)}\t{','.join(sorted(reads))}\n"
                )

    return out_file


if __name__ == "__main__":
    avg_read_length, sequencing_depth, ref_length = load_statistics(stats_file)
    variants, all_variant_positions = load_extracted_reads(file_in)

    if not all_variant_positions:
        raise RuntimeError("No valid variant sites loaded; cannot perform window partitioning.")

    variant_density = len(all_variant_positions) / ref_length
    calc_L = variant_density * avg_read_length * 0.1
    current_window_size = max(5, min(25, int(round(calc_L))))
    adjusted_window_float = current_window_size - math.sqrt(current_window_size)
    fixed_window_size = max(1, int(round(adjusted_window_float)))

    global_windows = [
        all_variant_positions[i:i + fixed_window_size]
        for i in range(len(all_variant_positions) - fixed_window_size + 1)
    ]

    if not global_windows:
        raise RuntimeError("Number of valid variant sites is smaller than the fixed window size; cannot generate windows.")

    pos_to_reads = build_position_to_reads(variants)
    window_map = process_global_windows_fast(variants, pos_to_reads, global_windows)
    normal_window_count = len(window_map)

    initial_missing, rescued, unresolved, rescue_records = rescue_missing_windows(
        window_map,
        variants,
        pos_to_reads,
        global_windows
    )

    window_file = write_global_window_file(window_map, global_windows, out_prefix)
    write_rescue_summary(out_prefix, initial_missing, rescued, unresolved, rescue_records)
    write_all_pattern_reads(out_prefix, window_map)

    print(
        f"[*] Global windowing completed (L={fixed_window_size}): "
        f"{len(window_map)}/{len(global_windows)} windows "
        f"(normal={normal_window_count}, rescued={len(rescued)}, unresolved={len(unresolved)}) -> {window_file}"
    )