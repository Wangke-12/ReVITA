#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import re
import sys
from collections import defaultdict

import networkx as nx


if len(sys.argv) != 3:
    raise SystemExit("Usage: python build_variant_graph.py <dynamic_filtered_windows.txt> <out_prefix>")

WINDOW_FILE = sys.argv[1]
OUT_PREFIX = sys.argv[2]

TOKEN_RE = re.compile(r'\((?:I|D)[A-Z]+\)|[ACGTN-]')
BASE_STATES = ("A", "C", "G", "T", "N")
GAP_STATES = ("-", "A", "C", "G", "T", "N")
TRIE_END = object()


def split_pattern_tokens(value):
    return TOKEN_RE.findall(value.strip()) if value else []


def parse_pattern_str(pattern_str):
    if not pattern_str or ":" not in pattern_str:
        return None, None, None
    try:
        base, count_text = pattern_str.rsplit(":", 1)
        count = int(count_text)
    except (ValueError, TypeError):
        return None, None, None
    tokens = split_pattern_tokens(base)
    if not tokens:
        return None, None, None
    return tokens, count, "".join(tokens)


def load_window_file(path):
    if not os.path.isfile(path):
        raise FileNotFoundError(f"Window file not found: {path}")

    windows = {}
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 9:
                continue
            try:
                wid = int(parts[0].strip())
            except ValueError:
                continue
            try:
                coverage = int(float(parts[3].strip()))
            except ValueError:
                coverage = 0
            try:
                positions = tuple(int(value.strip()) for value in parts[6].split(",") if value.strip())
            except ValueError:
                positions = ()
            patterns = [pattern.strip() for pattern in parts[8].split(";") if pattern.strip()]
            rescued = len(parts) >= 10 and parts[9].strip().upper() in {"YES", "Y", "TRUE", "1", "是"}
            rescue_level = parts[10].strip() or "-" if len(parts) >= 11 else "-"
            windows[wid] = {"positions": positions, "coverage": coverage, "patterns": patterns, "rescued": rescued, "rescue_level": rescue_level}

    return windows


def build_vertices(windows):
    vertices = {}
    invalid_pattern_count = 0

    for wid in sorted(windows):
        info = windows[wid]
        window_vertices = {}

        for pattern in info["patterns"]:
            tokens, count, base_str = parse_pattern_str(pattern)
            if tokens is None or len(tokens) != len(info["positions"]):
                invalid_pattern_count += 1
                continue

            if base_str in window_vertices:
                window_vertices[base_str]["count"] += count
            else:
                window_vertices[base_str] = {"tokens": tokens, "count": count}

        total_count = sum(item["count"] for item in window_vertices.values())

        for base_str, item in window_vertices.items():
            count = item["count"]
            vid = f"{wid}|{base_str}"
            vertices[vid] = {
                "window": wid,
                "tokens": item["tokens"],
                "base_str": base_str,
                "positions": info["positions"],
                "count": count,
                "ratio": count / total_count if total_count > 0 else 0.0,
                "coverage": info["coverage"],
                "rescued": info["rescued"],
                "rescue_level": info["rescue_level"],
            }

    return vertices, invalid_pattern_count


def get_overlap_indices(source_positions, target_positions):
    target_set = set(target_positions)
    overlap_positions = [pos for pos in source_positions if pos in target_set]
    source_pos_to_idx = {pos: idx for idx, pos in enumerate(source_positions)}
    target_pos_to_idx = {pos: idx for idx, pos in enumerate(target_positions)}
    source_indices = [source_pos_to_idx[pos] for pos in overlap_positions if pos in source_pos_to_idx]
    target_indices = [target_pos_to_idx[pos] for pos in overlap_positions if pos in target_pos_to_idx]
    return overlap_positions, source_indices, target_indices


def build_target_trie(target_vids, vertices, target_indices):
    root = {}

    for vid in target_vids:
        tokens = vertices[vid]["tokens"]
        if any(index >= len(tokens) for index in target_indices):
            continue
        node = root
        for index in target_indices:
            token = tokens[index]
            if token not in node:
                node[token] = {}
            node = node[token]
        node.setdefault(TRIE_END, []).append(vid)

    return root


def find_compatible_targets(source_tokens, source_indices, trie, allow_gap_base_match):
    active_nodes = [trie]

    for index in source_indices:
        token = source_tokens[index]
        if allow_gap_base_match and token == "-":
            allowed_states = GAP_STATES
        elif allow_gap_base_match and token in BASE_STATES:
            allowed_states = (token, "-")
        else:
            allowed_states = (token,)

        next_nodes = []
        for node in active_nodes:
            for state in allowed_states:
                child = node.get(state)
                if child is not None:
                    next_nodes.append(child)

        if not next_nodes:
            return []
        active_nodes = next_nodes

    matches = []
    for node in active_nodes:
        matches.extend(node.get(TRIE_END, ()))
    return matches


def build_graph(window_file, out_prefix):
    os.makedirs(os.path.dirname(os.path.abspath(out_prefix)), exist_ok=True)

    windows = load_window_file(window_file)
    if not windows:
        raise RuntimeError(f"No valid windows found in file: {window_file}")

    vertices, invalid_pattern_count = build_vertices(windows)
    sorted_vids = sorted(vertices, key=lambda vid: (vertices[vid]["window"], -vertices[vid]["count"], vertices[vid]["base_str"].count("-"), vertices[vid]["base_str"]))

    graph = nx.DiGraph()
    for vid in sorted_vids:
        vertex = vertices[vid]
        graph.add_node(vid, window=int(vertex["window"]), base_str=vertex["base_str"], positions=",".join(map(str, vertex["positions"])), count=int(vertex["count"]), ratio=float(vertex["ratio"]), coverage=int(vertex["coverage"]), rescued=bool(vertex["rescued"]), rescue_level=str(vertex["rescue_level"]), gap_count=int(vertex["base_str"].count("-")))

    nodes_by_window = defaultdict(list)
    for vid in sorted_vids:
        nodes_by_window[vertices[vid]["window"]].append(vid)

    edge_records = []
    sorted_window_ids = sorted(windows)
    existing_window_ids = set(sorted_window_ids)

    for source_wid in sorted_window_ids:
        target_wid = source_wid + 1
        if target_wid not in existing_window_ids:
            continue

        source_info = windows[source_wid]
        target_info = windows[target_wid]
        overlap_positions, source_indices, target_indices = get_overlap_indices(source_info["positions"], target_info["positions"])

        if not overlap_positions or len(source_indices) != len(target_indices):
            continue

        source_vids = nodes_by_window.get(source_wid, ())
        target_vids = nodes_by_window.get(target_wid, ())
        if not source_vids or not target_vids:
            continue

        allow_gap_base_match = bool(source_info["rescued"] or target_info["rescued"])
        target_trie = build_target_trie(target_vids, vertices, target_indices)
        overlap_text = ",".join(map(str, overlap_positions))
        overlap_count = len(overlap_positions)

        for source_vid in source_vids:
            source_tokens = vertices[source_vid]["tokens"]
            if any(index >= len(source_tokens) for index in source_indices):
                continue

            compatible_vids = find_compatible_targets(source_tokens, source_indices, target_trie, allow_gap_base_match)
            for target_vid in compatible_vids:
                edge_records.append((source_vid, target_vid, overlap_text, overlap_count, allow_gap_base_match))

    edge_records.sort(key=lambda edge: (vertices[edge[0]]["window"], vertices[edge[1]]["window"], -vertices[edge[0]]["count"], -vertices[edge[1]]["count"], vertices[edge[0]]["base_str"].count("-"), vertices[edge[1]]["base_str"].count("-"), edge[0], edge[1]))

    for source_vid, target_vid, overlap_text, overlap_count, rescue_relaxed in edge_records:
        if graph.has_edge(source_vid, target_vid):
            continue
        graph.add_edge(source_vid, target_vid, overlap_positions=overlap_text, overlap_count=int(overlap_count), rescue_relaxed=bool(rescue_relaxed))

    graphml_file = f"{out_prefix}_graph.graphml"
    nx.write_graphml(graph, graphml_file)

    if invalid_pattern_count:
        print(f"[!] Skipped {invalid_pattern_count} invalid window patterns.")
    print(f"[*] Variant graph built: {graph.number_of_nodes()} vertices, {graph.number_of_edges()} edges.")

    return graph


build_graph(WINDOW_FILE, OUT_PREFIX)
