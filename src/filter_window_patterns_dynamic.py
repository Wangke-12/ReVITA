#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import re
import math
import sys
from collections import defaultdict, Counter

import numpy as np


if len(sys.argv) != 6:
    raise SystemExit("Usage: python filter_window_patterns_dynamic.py <fixed_windows.txt> <merged_variants.txt> <indel_threshold.txt> <first_filter_output.txt> <out_prefix>")

WINDOW_FILE = sys.argv[1]
MERGED_VARIANTS_FILE = sys.argv[2]
INDEL_THRESHOLD_FILE = sys.argv[3]
FIRST_CODE_OUTPUT_FILE = sys.argv[4]
OUT_PREFIX = sys.argv[5]

MIN_FREQ = 0.002
ERROR_RATE = 0.05
POISSON_Z = 2
RESCUE_FORWARD_RATIO = 0.6
TOKEN_RE = re.compile(r'\([ID][A-Z]+\)|[ACGTN-]')


def normalize_indel_mark(indel):
    value = indel.strip().upper()
    if not value or value in {".", "-"}:
        return None
    if value.startswith(("I>", "D>")):
        return value[0] + value[2:]
    return value


def split_multi_values(text):
    if not text:
        return []
    text = text.strip()
    if not text or text in {".", "-"}:
        return []
    return [value.strip() for value in text.split(",") if value.strip() and value.strip() not in {".", "-"}]


def load_merged_variants(merged_file):
    pos_variants = defaultdict(set)
    header_map = None

    with open(merged_file, "r", encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if header_map is None and parts and parts[0].strip().lower() == "position":
                header_map = {name.strip().lower(): idx for idx, name in enumerate(parts)}
                continue

            try:
                pos = int(parts[0])
            except (ValueError, IndexError):
                continue

            ref = parts[header_map.get("ref", 1)].strip().upper() if header_map and header_map.get("ref", 1) < len(parts) else (parts[1].strip().upper() if len(parts) > 1 else ".")
            if ref and ref not in {".", "-"}:
                pos_variants[pos].add(ref)

            if header_map and "variants" in header_map:
                var_idx = header_map["variants"]
                indel_idx = header_map.get("indels")
                variants_text = parts[var_idx] if var_idx < len(parts) else "."
                indels_text = parts[indel_idx] if indel_idx is not None and indel_idx < len(parts) else "."
                variant_items = split_multi_values(variants_text)
                indel_items = split_multi_values(indels_text)
            else:
                var1 = parts[2].strip() if len(parts) > 2 else "."
                var2 = parts[3].strip() if len(parts) > 3 else "."
                indels_text = parts[4].strip() if len(parts) > 4 else "."
                variant_items = [value for value in (var1, var2) if value and value != "."]
                indel_items = split_multi_values(indels_text)

            for variant in variant_items:
                pos_variants[pos].add(variant.upper())

            for indel in indel_items:
                mark = normalize_indel_mark(indel)
                if mark:
                    pos_variants[pos].add(mark)

    return pos_variants


def parse_pattern_uploaded(pattern_str):
    if not pattern_str or ":" not in pattern_str:
        return None, None
    try:
        pattern, count = pattern_str.rsplit(":", 1)
        count = int(count)
    except ValueError:
        return None, None

    tokens = []
    index = 0
    while index < len(pattern):
        if pattern[index] == "(":
            end = pattern.find(")", index)
            if end == -1:
                return None, None
            tokens.append(pattern[index:end + 1])
            index = end + 1
        else:
            tokens.append(pattern[index])
            index += 1
    return tokens, count


def has_valid_variants_uploaded(bases, positions, pos_variants):
    if not bases or not positions or len(bases) != len(positions):
        return False

    for pos, base in zip(positions, bases):
        if pos not in pos_variants:
            return False
        allowed = pos_variants[pos]

        if base == "-":
            continue

        if base.startswith("(") and base.endswith(")"):
            if base[1:-1].upper() not in allowed:
                return False
            continue

        if base.upper() not in allowed:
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
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 9:
                continue
            try:
                wid = int(parts[0])
            except ValueError:
                continue
            try:
                coverage = int(parts[3])
            except (ValueError, IndexError):
                coverage = 0
            try:
                positions = tuple(int(value) for value in parts[6].split(",") if value.strip())
            except (ValueError, IndexError):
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
            parts = line.rstrip("\r\n").split("\t")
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
            current_map[parts[1]] = set(parts[3].split(","))

        if current_wid is not None:
            yield current_wid, current_map


def ordered_unique(items):
    seen = set()
    result = []
    for item in items:
        if item not in seen:
            seen.add(item)
            result.append(item)
    return result


def stepB_rescue_by_read_linkage(stepA_candidates, stepB_strict_keep, prev_window_kept_reads, current_window_reads_map, forward_ratio_thr=RESCUE_FORWARD_RATIO):
    if not prev_window_kept_reads or not current_window_reads_map:
        return stepB_strict_keep

    strict_kept_set = set(stepB_strict_keep)
    rescued_patterns = []

    for candidate in stepA_candidates:
        if candidate in strict_kept_set:
            continue
        candidate_reads = current_window_reads_map.get(candidate.split(":", 1)[0], set())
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


def stepA_initial_filter_lowcount(window_info, indel_thr, pos_variants):
    positions = window_info["positions"]
    coverage = window_info["coverage"] or 0
    parsed_all = []

    for pattern in window_info["patterns"]:
        bases, count = parse_pattern_uploaded(pattern)
        if bases is None or count is None or len(bases) != len(positions):
            continue
        if not has_valid_variants_uploaded(bases, positions, pos_variants):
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


def read_first_code_output_and_calc_n(first_code_output_file):
    counts = []
    try:
        with open(first_code_output_file, "r", encoding="utf-8") as handle:
            for line in handle:
                if not line.strip() or line.startswith("#"):
                    continue
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) < 8:
                    continue
                try:
                    counts.append(int(parts[7]))
                except (ValueError, IndexError):
                    continue
    except OSError:
        return 10

    if not counts:
        return 10
    return Counter(counts).most_common(1)[0][0]


def stepB_dynamic_abundance_filtering(stepA_keep, first_filter_n):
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

    counts = [count for _, count, _ in parsed_patterns]
    mean_count = np.mean(counts)
    std_count = np.std(counts)
    cv = std_count / mean_count if mean_count > 0 else 0.0

    n = max(1, first_filter_n)
    theta = 0.03 + 0.15 * (1.96 / math.sqrt(n)) - 0.05 * cv
    theta = max(0.05, min(0.25, theta))

    parsed_patterns.sort(key=lambda item: item[1], reverse=True)
    threshold_count = parsed_patterns[0][1] * theta
    top_two_patterns = parsed_patterns[:2]

    final_keep = []
    for tokens, count, original in parsed_patterns:
        if (tokens, count, original) in top_two_patterns or count >= threshold_count:
            final_keep.append(f"{''.join(tokens)}:{count}")

    return final_keep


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

    max_count = max(item[1] for item in candidates)
    max_count_candidates = [item for item in candidates if item[1] == max_count]
    max_diff = max(item[2] for item in candidates)
    max_diff_candidates = [item for item in candidates if item[2] == max_diff]
    selected = max_count_candidates + max_diff_candidates
    return ordered_unique([f"{base_str}:{count}" for base_str, count, _ in selected])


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
    return sum(token1 != token2 for token1, token2 in zip(tokens1, tokens2))


def stepC_cluster_selective_patterns(b_top_keep, b_plus_keep, first_filter_n):
    b_top_bases = set()
    for pattern in b_top_keep:
        tokens, _ = parse_pattern_uploaded(pattern)
        if tokens is not None:
            b_top_bases.add("".join(tokens))

    supplemental_patterns = []
    for pattern in b_plus_keep:
        tokens, count = parse_pattern_uploaded(pattern)
        if tokens is not None:
            base_str = "".join(tokens)
            if base_str not in b_top_bases:
                supplemental_patterns.append({"tokens": tokens, "count": count, "base_str": base_str})

    num_candidates = len(supplemental_patterns)
    clustered_patterns = []

    if num_candidates:
        weights = [item["count"] for item in supplemental_patterns]
        max_weight = max(weights)
        pair_similarities = []

        for i in range(num_candidates):
            tokens_i = supplemental_patterns[i]["tokens"]
            for j in range(i + 1, num_candidates):
                tokens_j = supplemental_patterns[j]["tokens"]
                similarity = sum(token1 == token2 for token1, token2 in zip(tokens_i, tokens_j)) / len(tokens_i) if len(tokens_i) == len(tokens_j) and tokens_i else 0.0
                pair_similarities.append(similarity * (weights[i] + weights[j]) / (2 * max_weight))

        dynamic_threshold = float(np.median(pair_similarities) + 0.5 * np.std(pair_similarities)) if pair_similarities else 0.8

        clusters = []
        for candidate in supplemental_patterns:
            best_cluster_idx = None
            best_similarity = 0.0
            for idx, cluster in enumerate(clusters):
                center = cluster["center"]
                similarity = sum(a == b for a, b in zip(candidate["tokens"], center)) / len(candidate["tokens"]) if len(candidate["tokens"]) == len(center) and candidate["tokens"] else 0.0
                if similarity >= dynamic_threshold and similarity > best_similarity:
                    best_cluster_idx = idx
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

        for cluster in clusters:
            if len(cluster["members"]) > 1:
                clustered_patterns.append(f"{cluster['center_str']}:{cluster['total_count']}")
            else:
                member = cluster["members"][0]
                clustered_patterns.append(f"{member['base_str']}:{member['count']}")

    unique_patterns = {}
    for pattern in clustered_patterns + b_top_keep:
        tokens, count = parse_pattern_uploaded(pattern)
        if tokens is None or count is None:
            continue
        base_str = "".join(tokens)
        previous = unique_patterns.get(base_str)
        if previous is None or count > previous["count"]:
            unique_patterns[base_str] = {"pattern": pattern, "count": count}

    parsed_patterns = [
        {"tokens": parse_pattern_uploaded(item["pattern"])[0], "count": item["count"], "base_str": base_str, "pattern": item["pattern"]}
        for base_str, item in unique_patterns.items()
    ]

    if not parsed_patterns:
        return [], 0.0

    count_values = [item["count"] for item in parsed_patterns]
    mean_count = np.mean(count_values)
    std_count = np.std(count_values)
    cv = std_count / mean_count if mean_count > 0 else 0.0

    if len(parsed_patterns[0]["tokens"]) <= 4:
        return [item["pattern"] for item in parsed_patterns], cv

    cv_coefficient = 0.12 if first_filter_n <= 5 else 0.05
    dynamic_merge_thr = min(0.2, cv_coefficient * cv)
    count_threshold = max(count_values) * dynamic_merge_thr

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

    return [item["pattern"] for item in high_count_patterns.values()], cv


def ensure_output_parts(parts):
    output = list(parts)
    while len(output) < 11:
        output.append("-" if len(output) == 10 else "NO")
    return output[:11]


def run_pipeline_lowcount(window_file, merged_variants_file, indel_file, first_code_output_file, out_prefix):
    output_file = f"{out_prefix}_dynamic_filtered_window_analysis.txt"
    output_dir = os.path.dirname(out_prefix) or "."
    os.makedirs(output_dir, exist_ok=True)
    prefix_name = os.path.basename(out_prefix)
    stepBplus_output_file = os.path.join(output_dir, f"{prefix_name}_dynamic_stepB_plus_diversity_results.txt")

    indel_thr = load_indel_threshold(indel_file)
    pos_variants = load_merged_variants(merged_variants_file)
    windows = load_window_file(window_file)
    if not windows:
        raise RuntimeError(f"No valid windows found in window file: {window_file}")

    first_filter_n = read_first_code_output_and_calc_n(first_code_output_file)
    all_reads_file = f"{out_prefix}_all_pattern_reads.txt"
    read_maps = iter_window_pattern_reads(all_reads_file)
    next_read_map = next(read_maps, None)
    prev_window_kept_reads = []
    final_candidates = {}

    header = "Window number\tStart position\tEnd position\tCoverage reads count\tTotal reads in the window\tCoverage variant count\tVariant site list\tVariant combination count\tCombination and count\tRescued\tRescue level\n"

    with open(stepBplus_output_file, "w", encoding="utf-8") as bplus_handle:
        bplus_handle.write(header)

        for wid in sorted(windows):
            info = windows[wid]
            while next_read_map is not None and next_read_map[0] < wid:
                next_read_map = next(read_maps, None)

            current_reads_map = {}
            if next_read_map is not None and next_read_map[0] == wid:
                current_reads_map = next_read_map[1]
                next_read_map = next(read_maps, None)

            positions = info["positions"]
            a_keep, parsed_all = stepA_initial_filter_lowcount(info, indel_thr, pos_variants)
            b_strict_keep = stepB_dynamic_abundance_filtering(a_keep, first_filter_n)
            b_keep = stepB_rescue_by_read_linkage(a_keep, b_strict_keep, prev_window_kept_reads, current_reads_map)

            current_kept_reads = []
            for pattern in b_keep:
                read_set = current_reads_map.get(pattern.split(":", 1)[0], set())
                if read_set:
                    current_kept_reads.append(read_set)
            prev_window_kept_reads = current_kept_reads

            b_top_keep = b_keep.copy()
            b_plus_keep = stepB_plus_diversity(b_top_keep.copy(), parsed_all, positions)
            b_union_keep = ordered_unique(b_keep + b_plus_keep)

            bplus_parts = ensure_output_parts(info["parts"])
            bplus_parts[7] = str(len(b_union_keep))
            bplus_parts[8] = "; ".join(b_union_keep) if b_union_keep else " "
            bplus_handle.write("\t".join(bplus_parts) + "\n")

            c_keep, _ = stepC_cluster_selective_patterns(b_top_keep, b_plus_keep, first_filter_n)
            final_candidates[wid] = c_keep

    with open(output_file, "w", encoding="utf-8") as output_handle:
        output_handle.write(header)
        for wid, info in windows.items():
            parts = ensure_output_parts(info["parts"])
            patterns = final_candidates.get(wid, [])
            parts[7] = str(len(patterns))
            parts[8] = "; ".join(patterns) if patterns else " "
            output_handle.write("\t".join(parts) + "\n")

    print(f"[*] Dynamic window filtering completed: {len(windows)} windows -> {output_file}")


run_pipeline_lowcount(WINDOW_FILE, MERGED_VARIANTS_FILE, INDEL_THRESHOLD_FILE, FIRST_CODE_OUTPUT_FILE, OUT_PREFIX)
