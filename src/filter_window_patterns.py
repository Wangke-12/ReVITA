#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import re
import math
import csv
import sys
from collections import defaultdict, Counter


if len(sys.argv) != 5:
    raise SystemExit("Usage: python filter_window_patterns.py <fixed_windows.txt> <merged_variants.txt> <indel_threshold.txt> <out_prefix>")

WINDOW_FILE = sys.argv[1]
MERGED_VARIANTS_FILE = sys.argv[2]
INDEL_THRESHOLD_FILE = sys.argv[3]
OUT_PREFIX = sys.argv[4]

MIN_FREQ = 0.002
ERROR_RATE = 0.05
POISSON_Z = 2
TOKEN_RE = re.compile(r'\((?:I|D)[A-Z]+\)|[ACGTN-]')


def normalize_variant_mark(mark):
    mark = mark.strip()
    if not mark or mark in {".", "-"}:
        return None
    if mark.startswith("(") and mark.endswith(")"):
        mark = mark[1:-1].strip()
    if mark.startswith("I>"):
        return "I" + mark[2:].strip().upper()
    if mark.startswith("D>"):
        return "D" + mark[2:].strip().upper()
    return mark.upper()


def load_merged_variants(merged_file):
    pos_variants = defaultdict(set)
    pos_ref = {}
    pos_deletion_first_base = {}

    with open(merged_file, "r", encoding="utf-8") as handle:
        header_map = None
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if not parts:
                continue
            if header_map is None and parts[0].strip().lower() == "position":
                header_map = {name.strip().lower(): idx for idx, name in enumerate(parts)}
                continue

            try:
                pos = int(parts[0].strip())
            except (ValueError, IndexError):
                continue

            if header_map and "variants" in header_map:
                ref_idx = header_map.get("ref", 1)
                var_idx = header_map["variants"]
                indel_idx = header_map.get("indels", -1)
                ref = parts[ref_idx].strip() if ref_idx < len(parts) else "."
                variants_field = parts[var_idx].strip() if var_idx < len(parts) else "."
                indels_field = parts[indel_idx].strip() if 0 <= indel_idx < len(parts) else "."
                variant_items = [item.strip() for item in variants_field.split(",") if item.strip() and item.strip() != "."]
                indel_items = [item.strip() for item in indels_field.split(",") if item.strip() and item.strip() not in {".", "-"}]
            else:
                if len(parts) < 4:
                    continue
                ref = parts[1].strip() if len(parts) > 1 else "."
                var1 = parts[2].strip() if len(parts) > 2 else "."
                var2 = parts[3].strip() if len(parts) > 3 else "."
                indels_field = parts[4].strip() if len(parts) > 4 else "."
                variant_items = [item for item in (var1, var2) if item and item != "."]
                indel_items = [item.strip() for item in indels_field.split(",") if item.strip() and item.strip() not in {".", "-"}]

            if ref and ref not in {".", "-"}:
                ref = ref.upper()
                pos_variants[pos].add(ref)
                pos_ref[pos] = ref

            for item in variant_items:
                mark = normalize_variant_mark(item)
                if mark:
                    pos_variants[pos].add(mark)

            for item in indel_items:
                mark = normalize_variant_mark(item)
                if mark:
                    pos_variants[pos].add(mark)
                    if mark.startswith("D") and len(mark) > 1:
                        pos_deletion_first_base[pos] = mark[1]

    return pos_variants, pos_ref, pos_deletion_first_base


def parse_pattern_uploaded(pattern_str):
    if not pattern_str or ":" not in pattern_str:
        return None, None
    try:
        pattern, count_str = pattern_str.rsplit(":", 1)
        count = int(count_str)
    except ValueError:
        return None, None

    bases = []
    i = 0
    while i < len(pattern):
        if pattern[i] == "(":
            j = pattern.find(")", i)
            if j == -1:
                return None, None
            bases.append(pattern[i:j + 1])
            i = j + 1
        else:
            bases.append(pattern[i])
            i += 1
    return bases, count


def has_valid_variants_uploaded(bases, positions, pos_variants, pos_ref, pos_deletion_first_base):
    if not bases or not positions or len(bases) != len(positions):
        return False

    for pos, base in zip(positions, bases):
        if base.startswith("(") and base.endswith(")"):
            indel_mark = base[1:-1]
            if pos not in pos_variants or indel_mark not in pos_variants[pos]:
                return False
            continue

        if pos not in pos_variants:
            return False

        if pos in pos_deletion_first_base and (base == pos_deletion_first_base[pos] or base == pos_ref.get(pos, "")):
            continue

        variant_set = pos_variants[pos]
        if all(value.startswith("I") for value in variant_set):
            if base in variant_set or base == pos_ref.get(pos, ""):
                continue
            return False

        if base not in variant_set:
            return False

    return True


def has_indel_pattern_uploaded(bases):
    return any(base.startswith("(") and base.endswith(")") for base in bases)


def split_pattern_tokens(value):
    return TOKEN_RE.findall(value.strip()) if value else []


def parse_pattern_orig(pattern):
    if not pattern:
        return None, 0
    if ":" in pattern:
        base, count_text = pattern.rsplit(":", 1)
        try:
            count = int(count_text)
        except ValueError:
            count = 0
    else:
        base, count = pattern, 0
    return split_pattern_tokens(base), count


def ordered_unique(items):
    seen = set()
    result = []
    for item in items:
        if item not in seen:
            seen.add(item)
            result.append(item)
    return result


def load_indel_threshold(path):
    try:
        with open(path, "r", encoding="utf-8") as handle:
            value = handle.read().strip()
        return float(value) if value else 0.12
    except (OSError, ValueError):
        return 0.12


def load_window_file(path):
    windows = {}
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            try:
                wid = int(parts[0])
            except ValueError:
                continue
            try:
                coverage = int(parts[3])
            except ValueError:
                coverage = 0
            try:
                positions = tuple(int(value) for value in parts[6].split(",") if value.strip())
            except ValueError:
                positions = ()
            patterns = [pattern.strip() for pattern in parts[8].split("; ") if pattern.strip()]
            windows[wid] = {"parts": parts, "positions": positions, "coverage": coverage, "patterns": patterns}
    return windows


def iter_window_pattern_reads(filepath):
    if not os.path.isfile(filepath):
        print(f"[!] Reads mapping file not found: {filepath}; read-linkage rescue is unavailable.")
        return

    with open(filepath, "r", encoding="utf-8") as handle:
        current_wid = None
        current_map = defaultdict(set)

        for line in handle:
            if not line.strip() or line.startswith(("Window_ID", "#")):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            try:
                wid = int(parts[0])
            except ValueError:
                continue

            if current_wid is not None and wid < current_wid:
                raise ValueError(f"Read mapping file is not sorted by window ID: {filepath}")

            if current_wid is not None and wid != current_wid:
                yield current_wid, current_map
                current_map = defaultdict(set)

            current_wid = wid
            pattern = parts[1]
            current_map[pattern].update(read.strip() for read in parts[3].split(",") if read.strip())

        if current_wid is not None:
            yield current_wid, current_map


def stepB_rescue_by_read_linkage(stepA_candidates, stepB_strict_keep, prev_window_kept_reads, current_window_reads_map, forward_ratio_thr=0.6):
    if not prev_window_kept_reads or not current_window_reads_map:
        return stepB_strict_keep

    strict_kept_set = set(stepB_strict_keep)
    rescued_patterns = []

    for candidate in stepA_candidates:
        if candidate in strict_kept_set:
            continue
        candidate_base = candidate.split(":")[0]
        candidate_reads = current_window_reads_map.get(candidate_base, set())
        if not candidate_reads:
            continue

        for previous_reads in prev_window_kept_reads:
            if previous_reads and len(candidate_reads.intersection(previous_reads)) / len(previous_reads) >= forward_ratio_thr:
                rescued_patterns.append(candidate)
                break

    return ordered_unique(stepB_strict_keep + rescued_patterns)


def poisson_threshold(coverage, error_rate=ERROR_RATE, z=POISSON_Z):
    lam = coverage * error_rate
    threshold = lam + z * math.sqrt(lam) if lam > 0 else 1
    return int(math.ceil(threshold))


def stepA_initial_filter_lowcount(window_info, indel_thr, pos_variants, pos_ref, pos_deletion_first_base):
    positions = window_info["positions"]
    coverage = window_info["coverage"] or 0
    parsed_all = []

    for pattern in window_info["patterns"]:
        bases, count = parse_pattern_uploaded(pattern)
        if bases is None or count is None or len(bases) != len(positions):
            continue
        if not has_valid_variants_uploaded(bases, positions, pos_variants, pos_ref, pos_deletion_first_base):
            continue
        parsed_all.append((pattern, bases, count))

    if not parsed_all:
        return [], []

    poisson_thr = poisson_threshold(coverage)
    abs_min = max(1, int(round(coverage * MIN_FREQ)))
    min_req = min(abs_min, poisson_thr)
    stepA_keep = []

    for original, bases, count in parsed_all:
        if has_indel_pattern_uploaded(bases):
            if count >= coverage * indel_thr:
                stepA_keep.append(original if ":" in original else f"{''.join(bases)}:{count}")
        elif count >= min_req:
            stepA_keep.append(original if ":" in original else f"{''.join(bases)}:{count}")

    return stepA_keep, parsed_all


def stepB_cooccurrence_filter_lowcount(stepA_keep):
    if not stepA_keep:
        return []

    parsed_patterns = []
    for pattern in stepA_keep:
        tokens, count = parse_pattern_uploaded(pattern)
        if tokens is None:
            tokens, count = parse_pattern_orig(pattern)
        if tokens is not None:
            parsed_patterns.append((tokens, int(count), pattern))

    if not parsed_patterns:
        return []

    parsed_patterns.sort(key=lambda item: item[1], reverse=True)
    max_count = parsed_patterns[0][1]
    threshold_count = max_count * 0.1
    top_two_patterns = parsed_patterns[:2]

    return [f"{''.join(tokens)}:{count}" for tokens, count, pattern in parsed_patterns if count >= threshold_count or (tokens, count, pattern) in top_two_patterns]


def find_common_base_positions(patterns, positions):
    if not patterns or len(patterns) < 2:
        return {}

    parsed_patterns = []
    for pattern in patterns:
        tokens, _ = parse_pattern_uploaded(pattern)
        if tokens is not None and len(tokens) == len(positions):
            parsed_patterns.append(tokens)

    if len(parsed_patterns) < 2:
        return {}

    common_positions = {}
    for index in range(len(positions)):
        first_state = parsed_patterns[0][index]
        if all(tokens[index] == first_state for tokens in parsed_patterns[1:]):
            common_positions[index] = first_state
    return common_positions


def find_diverse_patterns(stepB_patterns, all_parsed_patterns, common_positions, min_different_positions_ratio=0.2):
    if not common_positions or not all_parsed_patterns:
        return []

    stepB_bases = set()
    for pattern in stepB_patterns:
        tokens, _ = parse_pattern_uploaded(pattern)
        if tokens is not None:
            stepB_bases.add("".join(tokens))

    min_different_positions = max(1, int(len(common_positions) * min_different_positions_ratio))
    candidates = []

    for _, bases, count in all_parsed_patterns:
        base_str = "".join(bases)
        if base_str in stepB_bases:
            continue
        different_count = sum(bases[index] != common_base for index, common_base in common_positions.items() if index < len(bases))
        if different_count >= min_different_positions:
            candidates.append((base_str, count, different_count))

    if not candidates:
        return []

    max_count_candidate = max(candidates, key=lambda item: item[1])
    max_difference_candidate = max(candidates, key=lambda item: item[2])
    return ordered_unique([f"{max_count_candidate[0]}:{max_count_candidate[1]}", f"{max_difference_candidate[0]}:{max_difference_candidate[1]}"])


def stepB_plus_diversity(stepB_keep, parsed_all, positions):
    if not stepB_keep:
        return stepB_keep
    common_positions = find_common_base_positions(stepB_keep, positions)
    if common_positions:
        diverse_patterns = find_diverse_patterns(stepB_keep, parsed_all, common_positions)
        if diverse_patterns:
            stepB_keep.extend(diverse_patterns)
    return stepB_keep


def hamming(tokens1, tokens2):
    if len(tokens1) != len(tokens2):
        return max(len(tokens1), len(tokens2))
    return sum(a != b for a, b in zip(tokens1, tokens2))


def stepC_cluster_selective_patterns(b_top_keep, b_plus_keep):
    def get_base_patterns(pattern_list):
        result = set()
        for pattern in pattern_list:
            tokens, _ = parse_pattern_uploaded(pattern)
            if tokens is not None:
                result.add("".join(tokens))
        return result

    b_top_bases = get_base_patterns(b_top_keep)
    supplemental_bases = get_base_patterns(b_plus_keep) - b_top_bases
    supplemental_patterns = []

    for pattern in b_plus_keep:
        tokens, count = parse_pattern_uploaded(pattern)
        if tokens is not None and "".join(tokens) in supplemental_bases:
            supplemental_patterns.append({"tokens": tokens, "count": count, "base_str": "".join(tokens)})

    def calculate_similarity(tokens1, tokens2):
        if len(tokens1) != len(tokens2):
            return 0.0
        return sum(a == b for a, b in zip(tokens1, tokens2)) / len(tokens1)

    clusters = []
    for candidate in supplemental_patterns:
        best_cluster_idx = None
        best_similarity = 0.0
        for index, cluster in enumerate(clusters):
            similarity = calculate_similarity(candidate["tokens"], cluster["center"])
            if similarity >= 0.8 and similarity > best_similarity:
                best_cluster_idx = index
                best_similarity = similarity

        if best_cluster_idx is None:
            clusters.append({"members": [candidate], "center": candidate["tokens"][:], "center_str": candidate["base_str"], "total_count": candidate["count"]})
            continue

        cluster = clusters[best_cluster_idx]
        cluster["members"].append(candidate)
        cluster["total_count"] += candidate["count"]
        new_center = []
        for index in range(len(candidate["tokens"])):
            base_counter = Counter()
            for member in cluster["members"]:
                base_counter[member["tokens"][index]] += member["count"]
            new_center.append(base_counter.most_common(1)[0][0])
        cluster["center"] = new_center
        cluster["center_str"] = "".join(new_center)

    clustered_patterns = []
    for cluster in clusters:
        if len(cluster["members"]) > 1:
            clustered_patterns.append(f"{cluster['center_str']}:{cluster['total_count']}")
        else:
            member = cluster["members"][0]
            clustered_patterns.append(f"{member['base_str']}:{member['count']}")

    unique_patterns = {}
    for pattern in clustered_patterns + b_top_keep:
        tokens, count = parse_pattern_uploaded(pattern)
        if tokens is None:
            continue
        base_str = "".join(tokens)
        previous = unique_patterns.get(base_str)
        if previous is None or count > previous["count"]:
            unique_patterns[base_str] = {"pattern": pattern, "count": count}

    all_patterns = [item["pattern"] for item in unique_patterns.values()]
    parsed_patterns = []
    max_count = 0

    for pattern in all_patterns:
        tokens, count = parse_pattern_uploaded(pattern)
        if tokens is not None:
            parsed_patterns.append({"pattern": pattern, "tokens": tokens, "count": count, "base_str": "".join(tokens)})
            max_count = max(max_count, count)

    count_threshold = max_count * 0.1
    high_count_patterns = {}
    low_count_patterns = []

    for item in parsed_patterns:
        if item["count"] >= count_threshold:
            high_count_patterns[item["base_str"]] = item
        else:
            low_count_patterns.append(item)

    for low in low_count_patterns:
        best_match = None
        for high_item in high_count_patterns.values():
            if hamming(low["tokens"], high_item["tokens"]) == 1:
                best_match = high_item
                break

        if best_match is not None:
            new_count = best_match["count"] + low["count"]
            best_match["count"] = new_count
            best_match["pattern"] = f"{best_match['base_str']}:{new_count}"
        else:
            high_count_patterns[low["base_str"]] = low
            low["pattern"] = f"{low['base_str']}:{low['count']}"

    return [item["pattern"] for item in high_count_patterns.values()]


def run_pipeline_lowcount(window_file, merged_variants_file, indel_file, out_prefix):
    output_dir = os.path.dirname(os.path.abspath(out_prefix))
    os.makedirs(output_dir, exist_ok=True)

    output_file = f"{out_prefix}_filtered_window_analysis.txt"
    stats_file = os.path.splitext(output_file)[0] + "_step_stats.csv"
    all_reads_file = window_file.replace("_fixed_windows.txt", "_all_pattern_reads.txt")

    indel_thr = load_indel_threshold(indel_file)
    pos_variants, pos_ref, pos_deletion_first_base = load_merged_variants(merged_variants_file)
    windows = load_window_file(window_file)
    if not windows:
        raise RuntimeError(f"No valid windows found in window file: {window_file}")

    for info in windows.values():
        while len(info["parts"]) < 11:
            info["parts"].append("-")

    read_maps = iter_window_pattern_reads(all_reads_file)
    next_read_map = next(read_maps, None)
    prev_window_kept_reads = []
    stats = []

    for wid in sorted(windows):
        info = windows[wid]
        current_reads_map = {}

        while next_read_map is not None and next_read_map[0] < wid:
            next_read_map = next(read_maps, None)

        if next_read_map is not None and next_read_map[0] == wid:
            current_reads_map = next_read_map[1]
            next_read_map = next(read_maps, None)

        positions = info["positions"]
        coverage = info["coverage"]
        original_pattern_count = len(info["patterns"])
        a_keep, parsed_all = stepA_initial_filter_lowcount(info, indel_thr, pos_variants, pos_ref, pos_deletion_first_base)
        b_strict_keep = stepB_cooccurrence_filter_lowcount(a_keep)
        b_keep = stepB_rescue_by_read_linkage(a_keep, b_strict_keep, prev_window_kept_reads, current_reads_map, 0.6)

        current_kept_reads = []
        for pattern in b_keep:
            read_set = current_reads_map.get(pattern.split(":")[0], set())
            if read_set:
                current_kept_reads.append(read_set)
        prev_window_kept_reads = current_kept_reads

        b_top_keep = b_keep.copy()
        b_plus_keep = stepB_plus_diversity(b_top_keep.copy(), parsed_all, positions)
        c_keep = stepC_cluster_selective_patterns(b_top_keep, b_plus_keep)

        info["parts"][7] = str(len(c_keep))
        info["parts"][8] = "; ".join(c_keep) if c_keep else " "
        stats.append((wid, original_pattern_count, len(a_keep), len(b_keep), len(b_plus_keep), len(c_keep)))

    header = "Window number\tStart position\tEnd position\tCoverage reads count\tTotal reads in the window\tCoverage variant count\tVariant site list\tVariant combination count\tCombination and count\tRescued\tRescue level\n"
    with open(output_file, "w", encoding="utf-8") as handle:
        handle.write(header)
        for info in windows.values():
            handle.write("\t".join(info["parts"]) + "\n")

    with open(stats_file, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["window", "raw_patterns", "A_keep", "B_keep", "B_plus_diversity", "C_keep_after_supplement"])
        writer.writerows(stats)

    print(f"[*] Initial window pattern filtering completed ({len(windows)} windows) -> {output_file}")


run_pipeline_lowcount(WINDOW_FILE, MERGED_VARIANTS_FILE, INDEL_THRESHOLD_FILE, OUT_PREFIX)
