#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import sys
import shutil
from collections import defaultdict
from bisect import bisect_left, bisect_right

import pysam
import networkx as nx


if len(sys.argv) != 6:
    raise SystemExit("Usage: python find_haplotype_paths.py <graph.graphml> <dynamic_stepB_plus_diversity_results.txt> <sam/bam/cram> <reference.fasta> <out_dir>")

GRAPHML_FILE = sys.argv[1]
STEP_B_PLUS_FILE = sys.argv[2]
ALIGNMENT_FILE = sys.argv[3]
REFERENCE_FASTA = sys.argv[4]
OUTPUT_DIR = sys.argv[5]

MIN_RESCUE_READS = 2
MIN_RESCUE_EDGE_READS = 2
TRIE_END = object()


def parse_positions(value):
    if not value or str(value).lower() == "none":
        return []
    return [int(item.strip()) for item in str(value).split(",") if item.strip()]


def parse_patterns(value):
    result = {}
    if not value:
        return result
    for item in str(value).split(";"):
        item = item.strip()
        if ":" not in item:
            continue
        pattern, count = item.rsplit(":", 1)
        try:
            result[pattern.strip()] = float(count.strip())
        except ValueError:
            continue
    return result


def tokenize_pattern(pattern):
    tokens = []
    pattern = str(pattern or "").strip().upper()
    index = 0
    while index < len(pattern):
        if pattern[index] == "(":
            end = pattern.find(")", index)
            if end > index:
                tokens.append(pattern[index:end + 1])
                index = end + 1
            else:
                tokens.append(pattern[index])
                index += 1
        else:
            tokens.append(pattern[index])
            index += 1
    return tokens


def check_overlap_match(pos1, seq1, pos2, seq2):
    if not pos1 or not pos2 or not seq1 or not seq2:
        return False
    tokens1 = tokenize_pattern(seq1)
    tokens2 = tokenize_pattern(seq2)
    if len(tokens1) != len(pos1) or len(tokens2) != len(pos2):
        return False
    map1 = dict(zip(pos1, tokens1))
    map2 = dict(zip(pos2, tokens2))
    overlap = [pos for pos in pos1 if pos in map2]
    if not overlap:
        return False
    return all(map1[pos] == map2[pos] for pos in overlap)


def get_overlap_indices(pos1, pos2):
    pos2_index = {pos: index for index, pos in enumerate(pos2)}
    overlap = [pos for pos in pos1 if pos in pos2_index]
    pos1_index = {pos: index for index, pos in enumerate(pos1)}
    return overlap, [pos1_index[pos] for pos in overlap], [pos2_index[pos] for pos in overlap]


def alignment_mode(path):
    lower = path.lower()
    if lower.endswith(".sam"):
        return "r"
    if lower.endswith(".cram"):
        return "rc"
    return "rb"


def build_window_pattern_tries(graph):
    window_positions = {}
    window_tries = {}
    position_to_windows = defaultdict(set)
    window_patterns = defaultdict(list)

    for node, data in graph.nodes(data=True):
        wid = int(data["window"])
        positions = list(data["positions_list"])
        window_positions[wid] = positions
        window_patterns[wid].append((node, data["base_str"]))

    for wid, positions in window_positions.items():
        root = {}
        for node, pattern in window_patterns[wid]:
            tokens = tokenize_pattern(pattern)
            if len(tokens) != len(positions) or not any(token != "-" for token in tokens):
                continue
            branch = root
            for token in tokens:
                branch = branch.setdefault(token, {})
            branch.setdefault(TRIE_END, []).append(node)
        window_tries[wid] = root
        for pos in positions:
            position_to_windows[pos].add(wid)

    return window_positions, window_tries, position_to_windows


def match_window_trie(read_states, positions, trie):
    active = [trie]
    for pos in positions:
        observed = read_states.get(pos, ())
        next_active = []
        for branch in active:
            wildcard = branch.get("-")
            if wildcard is not None:
                next_active.append(wildcard)
            for state in observed:
                child = branch.get(state)
                if child is not None:
                    next_active.append(child)
        if not next_active:
            return []
        active = next_active

    matched = []
    for branch in active:
        matched.extend(branch.get(TRIE_END, ()))
    return matched


def load_STEPB_PLUS_library(path):
    if not os.path.isfile(path):
        raise FileNotFoundError(f"STEP B PLUS file not found: {path}")

    plus_lib = defaultdict(list)
    seen = defaultdict(set)

    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 9:
                continue
            try:
                wid = int(parts[0].strip())
            except ValueError:
                continue
            positions = parse_positions(parts[6])
            patterns = parse_patterns(parts[8])
            if not positions or not patterns:
                continue
            for sequence, count in patterns.items():
                sequence = sequence.strip().upper()
                if len(tokenize_pattern(sequence)) != len(positions) or sequence in seen[wid]:
                    continue
                seen[wid].add(sequence)
                plus_lib[wid].append({"seq": sequence, "count": float(count), "positions": positions})

    for wid in plus_lib:
        plus_lib[wid].sort(key=lambda item: (-item["count"], item["seq"].count("-"), item["seq"]))
    return dict(plus_lib)


def load_and_clean_graph(graphml_path):
    print(f"[*] Loading global GraphML graph: {graphml_path}")
    graph = nx.read_graphml(graphml_path)
    for _, data in graph.nodes(data=True):
        try:
            data["window"] = int(float(data.get("window", -1)))
        except (TypeError, ValueError):
            data["window"] = -1
        data["base_str"] = str(data.get("base_str", "")).strip().upper()
        data["positions_list"] = parse_positions(data.get("positions", ""))
    print(f"[*] Original graph: nodes={graph.number_of_nodes()}, edges={graph.number_of_edges()}")
    return graph


def state_key(window, pattern):
    return int(window), str(pattern).strip().upper()


def graph_state_index(graph):
    index = {}
    for node, data in graph.nodes(data=True):
        key = state_key(data.get("window", -1), data.get("base_str", ""))
        if key not in index or str(node) < str(index[key]):
            index[key] = node
    return index


def candidate_node_id(window, pattern):
    return f"{int(window)}|{str(pattern).strip().upper()}"


def make_validation_graph(graph, plus_lib):
    validation_graph = nx.DiGraph()
    for node, data in graph.nodes(data=True):
        validation_graph.add_node(node, **dict(data))

    index = graph_state_index(validation_graph)
    for wid in sorted(plus_lib):
        for candidate in plus_lib[wid]:
            key = state_key(wid, candidate["seq"])
            if key in index:
                continue
            node_id = candidate_node_id(wid, candidate["seq"])
            if validation_graph.has_node(node_id):
                node_id = f"plusCandidate|{wid}|{candidate['seq']}"
            validation_graph.add_node(node_id, window=int(wid), base_str=candidate["seq"], positions=",".join(map(str, candidate["positions"])), positions_list=list(candidate["positions"]), count=float(candidate["count"]), is_plus_candidate=True)
            index[key] = node_id

    return validation_graph


def shared_read_count(node_reads, source, target):
    return len(node_reads.get(source, set()) & node_reads.get(target, set()))


def build_exact_projection_trie(node_ids, graph, target_indices):
    root = {}
    for node_id in node_ids:
        tokens = tokenize_pattern(graph.nodes[node_id]["base_str"])
        if len(tokens) != len(graph.nodes[node_id]["positions_list"]) or any(index >= len(tokens) for index in target_indices):
            continue
        branch = root
        for index in target_indices:
            branch = branch.setdefault(tokens[index], {})
        branch.setdefault(TRIE_END, []).append(node_id)
    return root


def query_exact_projection_trie(source_tokens, source_indices, trie):
    branch = trie
    for index in source_indices:
        if index >= len(source_tokens):
            return []
        branch = branch.get(source_tokens[index])
        if branch is None:
            return []
    return branch.get(TRIE_END, [])


def patch_graph_with_stepB_PLUS(graph, plus_lib, node_reads, min_node_reads=MIN_RESCUE_READS, min_edge_reads=MIN_RESCUE_EDGE_READS):
    print("[*] Starting Step B PLUS read-backed graph rescue")

    state_to_node = graph_state_index(graph)
    all_windows = sorted(set(data["window"] for _, data in graph.nodes(data=True)) | set(plus_lib))
    all_window_set = set(all_windows)

    validation_id = {}
    for wid in sorted(plus_lib):
        for candidate in plus_lib[wid]:
            key = state_key(wid, candidate["seq"])
            if key in state_to_node:
                validation_id[key] = state_to_node[key]
            else:
                node_id = candidate_node_id(wid, candidate["seq"])
                alternative_id = f"plusCandidate|{wid}|{candidate['seq']}"
                if node_id not in node_reads and alternative_id in node_reads:
                    node_id = alternative_id
                validation_id[key] = node_id

    nodes_by_window = defaultdict(list)
    for node, data in graph.nodes(data=True):
        nodes_by_window[int(data["window"])].append(node)
    dirty_windows = set(nodes_by_window)

    def nodes_in_window(wid):
        if wid not in nodes_by_window:
            return []
        if wid in dirty_windows:
            nodes_by_window[wid].sort(key=lambda node: (-len(node_reads.get(node, set())), str(graph.nodes[node].get("base_str", "")).count("-"), str(graph.nodes[node].get("base_str", "")), str(node)))
            dirty_windows.discard(wid)
        return nodes_by_window[wid]

    added_edges = 0
    for wid in all_windows:
        if wid + 1 not in all_window_set:
            continue
        left_nodes = nodes_in_window(wid)
        right_nodes = nodes_in_window(wid + 1)
        if not left_nodes or not right_nodes:
            continue
        left_positions = graph.nodes[left_nodes[0]]["positions_list"]
        right_positions = graph.nodes[right_nodes[0]]["positions_list"]
        overlap, left_indices, right_indices = get_overlap_indices(left_positions, right_positions)
        if not overlap:
            continue
        target_trie = build_exact_projection_trie(right_nodes, graph, right_indices)
        for source in left_nodes:
            source_tokens = tokenize_pattern(graph.nodes[source]["base_str"])
            if len(source_tokens) != len(graph.nodes[source]["positions_list"]):
                continue
            targets = query_exact_projection_trie(source_tokens, left_indices, target_trie)
            for target in targets:
                if graph.has_edge(source, target):
                    continue
                support = shared_read_count(node_reads, source, target)
                if support >= min_edge_reads:
                    graph.add_edge(source, target, rescued=True, rescue_source="STEP_B_PLUS_READ_SUPPORTED_EXISTING_EDGE", read_support=int(support))
                    added_edges += 1

    added_nodes = 0
    while True:
        progress = False
        for wid in sorted(plus_lib):
            for candidate in plus_lib[wid]:
                key = state_key(wid, candidate["seq"])
                if key in state_to_node:
                    continue

                validation_node = validation_id.get(key, candidate_node_id(wid, candidate["seq"]))
                candidate_reads = node_reads.get(validation_node, set())
                if len(candidate_reads) < min_node_reads:
                    continue

                left_exists = wid - 1 in all_window_set
                right_exists = wid + 1 in all_window_set
                left_nodes = nodes_in_window(wid - 1) if left_exists else []
                right_nodes = nodes_in_window(wid + 1) if right_exists else []
                candidate_positions = candidate["positions"]
                candidate_pattern = candidate["seq"]

                left_supported = []
                right_supported = []
                for node in left_nodes:
                    data = graph.nodes[node]
                    if check_overlap_match(data["positions_list"], data["base_str"], candidate_positions, candidate_pattern):
                        support = len(node_reads.get(node, set()) & candidate_reads)
                        if support >= min_edge_reads:
                            left_supported.append((node, support))

                for node in right_nodes:
                    data = graph.nodes[node]
                    if check_overlap_match(candidate_positions, candidate_pattern, data["positions_list"], data["base_str"]):
                        support = len(candidate_reads & node_reads.get(node, set()))
                        if support >= min_edge_reads:
                            right_supported.append((node, support))

                if left_exists and not left_supported:
                    continue
                if right_exists and not right_supported:
                    continue
                if not left_exists and not right_exists:
                    continue

                new_node = candidate_node_id(wid, candidate_pattern)
                if graph.has_node(new_node):
                    new_node = f"Rescue|{wid}|{candidate_pattern}"

                graph.add_node(new_node, window=int(wid), base_str=candidate_pattern, positions=",".join(map(str, candidate_positions)), positions_list=list(candidate_positions), count=float(candidate["count"]), ratio=0.0, coverage=0, rescued=True, rescue_level="STEP_B_PLUS_READ_BRIDGE", rescue_source="STEP_B_PLUS", read_support=int(len(candidate_reads)))

                if new_node != validation_node:
                    node_reads[new_node] = set(candidate_reads)
                state_to_node[key] = new_node
                nodes_by_window[wid].append(new_node)
                dirty_windows.add(wid)
                added_nodes += 1
                progress = True

                for source, support in left_supported:
                    if not graph.has_edge(source, new_node):
                        graph.add_edge(source, new_node, rescued=True, rescue_source="STEP_B_PLUS_READ_BRIDGE", read_support=int(support))
                        added_edges += 1
                for target, support in right_supported:
                    if not graph.has_edge(new_node, target):
                        graph.add_edge(new_node, target, rescued=True, rescue_source="STEP_B_PLUS_READ_BRIDGE", read_support=int(support))
                        added_edges += 1

        if not progress:
            break

    print(f"[*] BPLUS rescue completed: added {added_nodes} nodes and {added_edges} edges.")
    return graph


def parse_sam_and_map_reads(alignment_file, reference_fasta, graph):
    print("[*] Scanning alignments and extracting read-level variant evidence.")
    node_reads = defaultdict(set)
    raw_read_profiles = {}

    window_positions, window_tries, position_to_windows = build_window_pattern_tries(graph)
    if not position_to_windows:
        return node_reads, raw_read_profiles

    sorted_positions = sorted(position_to_windows)
    relevant_position_set = set(sorted_positions)
    mode = alignment_mode(alignment_file)

    with pysam.FastaFile(reference_fasta) as fasta:
        reference_sequences = {name: fasta.fetch(name).upper() for name in fasta.references}

    if mode == "rc":
        alignment = pysam.AlignmentFile(alignment_file, mode, reference_filename=reference_fasta)
    else:
        alignment = pysam.AlignmentFile(alignment_file, mode)

    processed = 0
    try:
        for read in alignment.fetch(until_eof=True):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail or not read.query_sequence:
                continue

            processed += 1
            read_name = read.query_name
            sequence = read.query_sequence.upper()
            reference_name = read.reference_name
            if reference_name is None:
                continue

            read_states = defaultdict(set)
            query_pos = 0
            reference_pos0 = int(read.reference_start)

            for operation, length in read.cigartuples or ():
                if operation in {0, 7, 8}:
                    start1 = reference_pos0 + 1
                    end1 = reference_pos0 + length
                    left = bisect_left(sorted_positions, start1)
                    right = bisect_right(sorted_positions, end1)
                    for pos in sorted_positions[left:right]:
                        query_index = query_pos + pos - start1
                        if 0 <= query_index < len(sequence):
                            base = sequence[query_index]
                            if base in {"A", "C", "G", "T", "N"}:
                                read_states[pos].add(base)
                    query_pos += length
                    reference_pos0 += length
                elif operation == 1:
                    insertion = sequence[query_pos:query_pos + length]
                    anchor_pos = reference_pos0
                    if anchor_pos in relevant_position_set and insertion:
                        read_states[anchor_pos].add(f"(I{insertion})")
                    query_pos += length
                elif operation == 2:
                    deletion_start = reference_pos0 + 1
                    if deletion_start in relevant_position_set:
                        reference_sequence = reference_sequences.get(reference_name, "")
                        deletion = reference_sequence[reference_pos0:reference_pos0 + length]
                        if deletion:
                            read_states[deletion_start].add(f"(D{deletion})")
                    reference_pos0 += length
                elif operation == 3:
                    reference_pos0 += length
                elif operation == 4:
                    query_pos += length
                elif operation in {5, 6}:
                    continue
                else:
                    query_pos += length
                    reference_pos0 += length

            if not read_states:
                continue

            candidate_windows = set()
            for pos in read_states:
                candidate_windows.update(position_to_windows.get(pos, ()))

            matched_nodes = []
            for wid in candidate_windows:
                matched_nodes.extend(match_window_trie(read_states, window_positions[wid], window_tries[wid]))

            if read_name in raw_read_profiles or matched_nodes:
                raw_read_profiles[read_name] = {pos: set(states) for pos, states in read_states.items()}

            for node in matched_nodes:
                node_reads[node].add(read_name)

    finally:
        alignment.close()

    print(f"[*] Alignment parsing completed: scanned {processed} primary reads; {len(raw_read_profiles)} read profiles retained.")
    return node_reads, raw_read_profiles


def check_partial_read_bridge(source_reads, candidate_reads, last_info, candidate_info, raw_read_profiles):
    bridge_count = 0

    for read_name in candidate_reads:
        profile = raw_read_profiles.get(read_name, {})
        matched = 0
        valid = True
        for pos, token in zip(last_info["positions"], last_info["tokens"]):
            if token == "-" or pos not in profile:
                continue
            if token not in profile[pos]:
                valid = False
                break
            matched += 1
        if valid and matched >= 2:
            bridge_count += 1

    for read_name in source_reads:
        profile = raw_read_profiles.get(read_name, {})
        matched = 0
        valid = True
        for pos, token in zip(candidate_info["positions"], candidate_info["tokens"]):
            if token == "-" or pos not in profile:
                continue
            if token not in profile[pos]:
                valid = False
                break
            matched += 1
        if valid and matched >= 2:
            bridge_count += 1

    return bridge_count


def dynamic_mitosis_multiseed_threading(graph, node_reads, raw_read_profiles, min_abundance=2):
    print("[*] Starting three-priority multi-seed path inference.")

    all_windows = sorted({data["window"] for _, data in graph.nodes(data=True)})
    window_nodes = defaultdict(list)
    node_info = {}

    for node, data in graph.nodes(data=True):
        window = int(data["window"])
        positions = list(data.get("positions_list", []))
        tokens = tokenize_pattern(data.get("base_str", ""))
        node_info[node] = {
            "positions": positions,
            "tokens": tokens,
            "token_map": dict(zip(positions, tokens)),
            "position_set": set(positions),
            "window": window,
            "ratio": float(data.get("ratio", 0.0)),
        }
        window_nodes[window].append(node)

    candidate_lists = {}
    active_rank_by_window = {}
    for wid, nodes in window_nodes.items():
        ordered = sorted(nodes, key=lambda node: len(node_reads.get(node, set())), reverse=True)
        candidate_lists[wid] = ordered
        active_nodes = [node for node in ordered if node_reads.get(node, set())]
        active_rank_by_window[wid] = {node: rank for rank, node in enumerate(active_nodes)}

    active_strains = []
    global_covered_reads = set()

    for wid in all_windows:
        candidates = candidate_lists[wid]
        if not candidates:
            continue

        for strain in active_strains:
            strain["claimed_this_window"] = False

        new_forks = []

        for candidate_rank, candidate in enumerate(candidates):
            candidate_reads = node_reads.get(candidate, set())
            if not candidate_reads:
                continue

            candidate_info = node_info[candidate]
            candidate_positions = candidate_info["positions"]
            candidate_tokens = candidate_info["tokens"]
            candidate_position_set = candidate_info["position_set"]
            candidate_ratio = candidate_info["ratio"]

            best_strain = None
            best_score = -1
            best_overlap = 0
            best_has_edge = False
            best_is_soft_bridge = False

            for strain in active_strains:
                overlap = len(strain["identity_reads"] & candidate_reads)
                score = overlap * 1.0
                has_graph_edge = bool(strain["path"] and graph.has_edge(strain["path"][-1], candidate))
                if has_graph_edge:
                    score += overlap * 1.5 + 10000
                if score > best_score and (overlap > 0 or has_graph_edge):
                    best_score = score
                    best_strain = strain
                    best_overlap = overlap
                    best_has_edge = has_graph_edge
                    best_is_soft_bridge = False

            if not best_strain and active_strains:
                best_bridge_count = 0
                for strain in active_strains:
                    if strain["claimed_this_window"]:
                        continue
                    last_node = strain["path"][-1]
                    bridge_count = check_partial_read_bridge(strain["identity_reads"], candidate_reads, node_info[last_node], candidate_info, raw_read_profiles)
                    if bridge_count > best_bridge_count and bridge_count >= 1:
                        best_bridge_count = bridge_count
                        best_strain = strain
                        best_overlap = 0
                        best_has_edge = True
                        best_is_soft_bridge = True

            if not best_strain and active_strains:
                best_blind_score = float("inf")
                for strain in active_strains:
                    if strain["claimed_this_window"]:
                        continue
                    last_node = strain["path"][-1]
                    last_info = node_info[last_node]
                    last_window = last_info["window"]
                    last_positions = last_info["positions"]
                    if not last_positions or not candidate_positions:
                        continue
                    physical_distance = candidate_positions[0] - last_positions[-1]
                    if physical_distance > 1500 or physical_distance < 0:
                        continue

                    conflict = False
                    for pos in candidate_position_set & last_info["position_set"]:
                        candidate_token = candidate_info["token_map"][pos]
                        last_token = last_info["token_map"][pos]
                        if candidate_token != last_token and not (candidate_token.startswith("(") or last_token.startswith("(")):
                            conflict = True
                            break
                    if conflict:
                        continue

                    historical_ratios = [node_info[node]["ratio"] for node in strain["path"]]
                    average_historical_ratio = sum(historical_ratios) / len(historical_ratios) if historical_ratios else last_info["ratio"]
                    source_rank = active_rank_by_window.get(last_window, {}).get(last_node, 0)
                    rank_difference = abs(source_rank - candidate_rank)
                    source_length = len(strain["identity_reads"])
                    candidate_length = len(candidate_reads)
                    ratio_difference = abs(average_historical_ratio - candidate_ratio)
                    count_ratio = max(source_length, candidate_length) / max(min(source_length, candidate_length), 1)

                    if ratio_difference <= 0.10 and rank_difference <= 2 and count_ratio < 5.0:
                        blind_score = ratio_difference * 10 + rank_difference + physical_distance * 0.001
                        if blind_score < best_blind_score:
                            best_blind_score = blind_score
                            best_strain = strain
                            best_overlap = 0
                            best_has_edge = False
                            best_is_soft_bridge = False

            min_fork_reads = max(2, int(len(best_strain["identity_reads"]) * 0.002)) if best_strain else min_abundance

            if best_strain:
                if not best_strain["claimed_this_window"]:
                    best_strain["path"].append(candidate)
                    best_strain["current_node"] = candidate
                    best_strain["claimed_this_window"] = True
                    if best_overlap == 0 or best_is_soft_bridge:
                        best_strain["identity_reads"].update(candidate_reads)
                elif best_overlap >= min_fork_reads or best_has_edge:
                    new_strain = {
                        "id": len(active_strains) + len(new_forks) + 1,
                        "path": best_strain["path"][:-1] + [candidate],
                        "identity_reads": best_strain["identity_reads"].copy(),
                        "current_node": candidate,
                        "claimed_this_window": True,
                    }
                    if best_overlap == 0 or best_is_soft_bridge:
                        new_strain["identity_reads"].update(candidate_reads)
                    new_forks.append(new_strain)
            else:
                novel_reads = candidate_reads - global_covered_reads
                if len(novel_reads) >= min_abundance:
                    new_forks.append({
                        "id": len(active_strains) + len(new_forks) + 1,
                        "path": [candidate],
                        "identity_reads": set(novel_reads),
                        "current_node": candidate,
                        "claimed_this_window": True,
                    })
                    global_covered_reads.update(novel_reads)

        for strain in active_strains:
            if not strain["claimed_this_window"]:
                strain["current_node"] = None

        active_strains.extend(new_forks)

        for strain in active_strains:
            if not strain["current_node"]:
                continue
            candidate_reads = node_reads.get(strain["current_node"], set())
            diverged_reads = set()
            for other in active_strains:
                if other["current_node"] and other["current_node"] != strain["current_node"]:
                    diverged_reads.update(node_reads.get(other["current_node"], set()))
            potential_reads = strain["identity_reads"] - diverged_reads
            if len(potential_reads) >= min_abundance:
                strain["identity_reads"] = potential_reads

            same_path_competitor_history = set()
            for other in active_strains:
                if other["id"] != strain["id"] and other["current_node"] == strain["current_node"]:
                    same_path_competitor_history.update(other["identity_reads"])
            safe_new_reads = candidate_reads - diverged_reads - same_path_competitor_history
            strain["identity_reads"].update(safe_new_reads)
            global_covered_reads.update(safe_new_reads)

        strains_by_node = defaultdict(list)
        for strain in active_strains:
            if strain["current_node"]:
                strains_by_node[strain["current_node"]].append(strain)

        path_window_maps = {strain["id"]: {int(graph.nodes[node]["window"]): node for node in strain["path"]} for strain in active_strains}
        strains_to_remove = set()

        for occupants in strains_by_node.values():
            if len(occupants) <= 1:
                continue
            for i in range(len(occupants)):
                for j in range(i + 1, len(occupants)):
                    first = occupants[i]
                    second = occupants[j]
                    if first["id"] in strains_to_remove or second["id"] in strains_to_remove:
                        continue

                    first_path = path_window_maps[first["id"]]
                    second_path = path_window_maps[second["id"]]
                    intersecting_windows = first_path.keys() & second_path.keys()
                    overlap_length = len(intersecting_windows)
                    if overlap_length <= 0:
                        continue

                    difference_count = sum(first_path[window] != second_path[window] for window in intersecting_windows)
                    first_length = len(first_path)
                    second_length = len(second_path)
                    tail_length = min(first_length, second_length) - overlap_length
                    dynamic_difference_threshold = max(4, int(overlap_length * 0.002))
                    subset_tolerance = max(5, int(min(first_length, second_length) * 0.015))

                    if difference_count <= dynamic_difference_threshold and tail_length <= subset_tolerance:
                        if len(first["identity_reads"]) >= len(second["identity_reads"]):
                            first["identity_reads"].update(second["identity_reads"])
                            strains_to_remove.add(second["id"])
                        else:
                            second["identity_reads"].update(first["identity_reads"])
                            strains_to_remove.add(first["id"])

        active_strains = [strain for strain in active_strains if strain["id"] not in strains_to_remove]

    if not active_strains:
        return []

    max_path_length = max(len(strain["path"]) for strain in active_strains)
    max_reads = max(len(strain["identity_reads"]) for strain in active_strains)
    dynamic_length_cutoff = max_path_length * 0.02
    privilege_abundance = max(min_abundance, max_reads * 0.001)
    relative_abundance_cutoff = max(min_abundance, max_reads * 0.001)

    print(f"[*] Global path inference completed: maximum path length={max_path_length}; maximum strain read support={max_reads}.")

    valid_strains = []
    for strain in active_strains:
        path_length = len(strain["path"])
        reads_count = len(strain["identity_reads"])
        pass_length = path_length >= dynamic_length_cutoff or reads_count >= privilege_abundance
        pass_depth = reads_count / path_length >= 0.01
        pass_relative = reads_count >= relative_abundance_cutoff
        if pass_length and pass_depth and pass_relative:
            valid_strains.append(strain)

    valid_strains.sort(key=lambda strain: len(strain["identity_reads"]), reverse=True)
    final_paths = [strain["path"] for strain in valid_strains]
    for rank, strain in enumerate(valid_strains, 1):
        print(f" -> [Retained strain - No.{rank}] windows spanned: {len(strain['path'])}; strain-specific reads: {len(strain['identity_reads'])}")
    return final_paths


def main():
    if os.path.exists(OUTPUT_DIR):
        for filename in os.listdir(OUTPUT_DIR):
            path = os.path.join(OUTPUT_DIR, filename)
            try:
                if os.path.isfile(path) or os.path.islink(path):
                    os.unlink(path)
                elif os.path.isdir(path):
                    shutil.rmtree(path)
            except OSError:
                continue
    else:
        os.makedirs(OUTPUT_DIR, exist_ok=True)

    graph = load_and_clean_graph(GRAPHML_FILE)
    plus_lib = load_STEPB_PLUS_library(STEP_B_PLUS_FILE)
    validation_graph = make_validation_graph(graph, plus_lib)
    node_reads, raw_read_profiles = parse_sam_and_map_reads(ALIGNMENT_FILE, REFERENCE_FASTA, validation_graph)
    patched_graph = patch_graph_with_stepB_PLUS(graph, plus_lib, node_reads)
    final_paths = dynamic_mitosis_multiseed_threading(patched_graph, node_reads, raw_read_profiles, min_abundance=2)

    for index, path in enumerate(final_paths, 1):
        output_file = os.path.join(OUTPUT_DIR, f"strain_{index}_path.txt")
        with open(output_file, "w", encoding="utf-8") as handle:
            handle.write(f"# Strain {index} node path\n# Number of nodes: {len(path)}\nWindow_ID\tBase_Str\tRead_Support\n")
            for node in path:
                read_support = len(node_reads.get(node, set()))
                if "|" in node:
                    parts = node.split("|")
                    if parts[0] in {"Rescue", "plusCandidate"} and len(parts) >= 3:
                        window = parts[1]
                        base = "|".join(parts[2:])
                    else:
                        window, base = node.split("|", 1)
                    handle.write(f"{window}\t{base}\t{read_support}\n")
                else:
                    handle.write(f"{node}\t-\t{read_support}\n")

    print(f"[*] Assembly completed: reconstructed {len(final_paths)} strain paths.")
    print(f"[*] Path files saved to: {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
