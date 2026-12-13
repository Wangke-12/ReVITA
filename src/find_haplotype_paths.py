#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import sys
import os
import pysam
import networkx as nx
import shutil
from collections import defaultdict
from bisect import bisect_left, bisect_right

if len(sys.argv) != 6:
    print("Usage: python find_haplotype_paths.py <graph.graphml> <dynamic_stepB_plus_diversity_results.txt> <sam/bam/cram> <reference.fasta> <out_dir>")
    sys.exit(1)

GRAPHML_FILE = sys.argv[1]
STEP_B_PLUS_FILE = sys.argv[2]
ALIGNMENT_FILE = sys.argv[3]
REFERENCE_FASTA = sys.argv[4]
OUTPUT_DIR = sys.argv[5]

MIN_RESCUE_READS = 2
MIN_RESCUE_EDGE_READS = 2


def parse_positions(pos_str):
    if not pos_str or str(pos_str).lower() == 'none':
        return []
    return [int(x.strip()) for x in str(pos_str).split(',') if x.strip()]


def parse_patterns(pattern_str):
    res = {}
    if not pattern_str:
        return res
    for item in str(pattern_str).split(';'):
        item = item.strip()
        if ':' not in item:
            continue
        seq, cnt = item.rsplit(':', 1)
        try:
            res[seq.strip()] = float(cnt.strip())
        except ValueError:
            continue
    return res


def tokenize_pattern(pat):
    tokens = []
    i = 0
    pat = str(pat or '').strip().upper()
    while i < len(pat):
        if pat[i] == '(':
            end = pat.find(')', i)
            if end > i:
                tokens.append(pat[i:end + 1])
                i = end + 1
            else:
                tokens.append(pat[i])
                i += 1
        else:
            tokens.append(pat[i])
            i += 1
    return tokens


def token_is_insertion(token):
    return token.startswith('(I') and token.endswith(')') and len(token) > 3


def token_is_deletion(token):
    return token.startswith('(D') and token.endswith(')') and len(token) > 3


def check_overlap_match(pos1, seq1, pos2, seq2):
    if not pos1 or not pos2 or not seq1 or not seq2:
        return False
    tok1 = tokenize_pattern(seq1)
    tok2 = tokenize_pattern(seq2)
    if len(tok1) != len(pos1) or len(tok2) != len(pos2):
        return False
    map1 = dict(zip(pos1, tok1))
    map2 = dict(zip(pos2, tok2))
    overlap = [p for p in pos1 if p in map2]
    if not overlap:
        return False
    for p in overlap:
        a, b = map1[p], map2[p]
        if a == b:
            continue
        return False
    return True


def alignment_mode(path):
    lower = path.lower()
    if lower.endswith('.sam'):
        return 'r'
    if lower.endswith('.cram'):
        return 'rc'
    return 'rb'


def build_read_states(base_calls, insertion_calls, deletion_calls):
    read_states = defaultdict(set)
    for pos, base in base_calls.items():
        if base in {'A', 'C', 'G', 'T', 'N'}:
            read_states[pos].add(base)
    for pos, ins in insertion_calls.items():
        if ins:
            read_states[pos].add(ins)
    for pos, dele in deletion_calls.items():
        if dele:
            read_states[pos].add(dele)
    return read_states


def read_matches_graph_pattern(read_states, positions, graph_pattern):
    graph_tokens = tokenize_pattern(graph_pattern)
    if len(graph_tokens) != len(positions):
        return False
    informative = 0
    for pos, graph_token in zip(positions, graph_tokens):
        if graph_token == '-':
            continue
        informative += 1
        observed_states = read_states.get(pos)
        if not observed_states:
            return False
        if graph_token not in observed_states:
            return False
    return informative > 0


def load_stepB_plus_library(path):
    if not os.path.isfile(path):
        raise FileNotFoundError(f"Step B+ diversity file not found: {path}")

    union_lib = defaultdict(list)
    seen = defaultdict(set)

    with open(path, 'r', encoding='utf-8') as fh:
        for raw in fh:
            line = raw.rstrip('\n')
            if not line.strip() or line.startswith('#'):
                continue
            parts = line.split('\t')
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

            for seq, count in patterns.items():
                seq = str(seq).strip().upper()
                toks = tokenize_pattern(seq)
                if len(toks) != len(positions):
                    continue
                if seq in seen[wid]:
                    continue
                seen[wid].add(seq)
                union_lib[wid].append({
                    'seq': seq,
                    'count': float(count),
                    'positions': list(positions),
                })

    for wid in union_lib:
        union_lib[wid].sort(
            key=lambda x: (-x['count'], x['seq'].count('-'), x['seq'])
        )
    return dict(union_lib)


def load_and_clean_graph(graphml_path):
    G = nx.read_graphml(graphml_path)

    for node, data in G.nodes(data=True):
        try:
            window = int(float(data.get('window', -1)))
        except (TypeError, ValueError):
            window = -1
        base_str = str(data.get('base_str', '')).strip().upper()
        positions = parse_positions(data.get('positions', ''))
        data['window'] = window
        data['positions_list'] = positions
        data['base_str'] = base_str

    return G


def state_key(window, pattern):
    return int(window), str(pattern).strip().upper()


def graph_state_index(G):
    idx = {}
    for node, data in G.nodes(data=True):
        key = state_key(data.get('window', -1), data.get('base_str', ''))
        if key not in idx or str(node) < str(idx[key]):
            idx[key] = node
    return idx


def candidate_node_id(window, pattern):
    return f"{int(window)}|{str(pattern).strip().upper()}"


def make_validation_graph(G, union_lib):
    V = G.copy()
    idx = graph_state_index(V)

    for wid in sorted(union_lib):
        for cand in union_lib[wid]:
            key = state_key(wid, cand['seq'])
            if key in idx:
                continue
            node_id = candidate_node_id(wid, cand['seq'])
            if V.has_node(node_id):
                node_id = f"UnionCandidate|{wid}|{cand['seq']}"

            V.add_node(
                node_id,
                window=int(wid),
                base_str=cand['seq'],
                positions=','.join(map(str, cand['positions'])),
                positions_list=list(cand['positions']),
                count=float(cand['count']),
                is_union_candidate=True,
            )
            idx[key] = node_id

    return V


def shared_read_count(node_reads, u, v):
    return len(node_reads.get(u, set()) & node_reads.get(v, set()))


def patch_graph_with_stepB_plus(G, union_lib, node_reads, min_node_reads=MIN_RESCUE_READS, min_edge_reads=MIN_RESCUE_EDGE_READS):
    state_to_node = graph_state_index(G)
    all_windows = sorted(
        set(d['window'] for _, d in G.nodes(data=True))
        | set(union_lib.keys())
    )
    all_window_set = set(all_windows)

    validation_id = {}
    for wid in sorted(union_lib):
        for cand in union_lib[wid]:
            key = state_key(wid, cand['seq'])
            if key in state_to_node:
                validation_id[key] = state_to_node[key]
            else:
                cid = candidate_node_id(wid, cand['seq'])
                if cid not in node_reads:
                    alt = f"UnionCandidate|{wid}|{cand['seq']}"
                    cid = alt if alt in node_reads else cid
                validation_id[key] = cid

    rescue_records = []

    def nodes_in_window(window):
        return sorted(
            [n for n, d in G.nodes(data=True) if int(d['window']) == int(window)],
            key=lambda n: (
                -len(node_reads.get(n, set())),
                str(G.nodes[n].get('base_str', '')).count('-'),
                str(G.nodes[n].get('base_str', '')),
                str(n),
            )
        )

    existing_edge_additions = []
    for w in all_windows:
        if w + 1 not in all_window_set:
            continue
        left_nodes = nodes_in_window(w)
        right_nodes = nodes_in_window(w + 1)
        for u in left_nodes:
            for v in right_nodes:
                if G.has_edge(u, v):
                    continue
                du, dv = G.nodes[u], G.nodes[v]
                if not check_overlap_match(du['positions_list'], du['base_str'], dv['positions_list'], dv['base_str']):
                    continue
                support = shared_read_count(node_reads, u, v)
                if support >= min_edge_reads:
                    existing_edge_additions.append((u, v, support))

    for u, v, support in existing_edge_additions:
        if not G.has_edge(u, v):
            G.add_edge(u, v, rescued=True, rescue_source='STEP_B_PLUS_READ_SUPPORTED_EXISTING_EDGE', read_support=int(support))

    while True:
        progress = False
        for wid in sorted(union_lib):
            for cand in union_lib[wid]:
                key = state_key(wid, cand['seq'])
                if key in state_to_node:
                    continue

                cand_validation_id = validation_id.get(key, candidate_node_id(wid, cand['seq']))
                cand_reads = node_reads.get(cand_validation_id, set())
                if len(cand_reads) < min_node_reads:
                    continue

                left_exists = (wid - 1) in all_window_set
                right_exists = (wid + 1) in all_window_set
                left_nodes = nodes_in_window(wid - 1) if left_exists else []
                right_nodes = nodes_in_window(wid + 1) if right_exists else []

                cand_positions = cand['positions']
                cand_pattern = cand['seq']

                left_supported, right_supported = [], []
                for u in left_nodes:
                    du = G.nodes[u]
                    if check_overlap_match(du['positions_list'], du['base_str'], cand_positions, cand_pattern):
                        support = len(node_reads.get(u, set()) & cand_reads)
                        if support >= min_edge_reads:
                            left_supported.append((u, support))

                for v in right_nodes:
                    dv = G.nodes[v]
                    if check_overlap_match(cand_positions, cand_pattern, dv['positions_list'], dv['base_str']):
                        support = len(cand_reads & node_reads.get(v, set()))
                        if support >= min_edge_reads:
                            right_supported.append((v, support))

                if left_exists and not left_supported:
                    continue
                if right_exists and not right_supported:
                    continue
                if not left_exists and not right_exists:
                    continue

                new_vid = candidate_node_id(wid, cand_pattern)
                if G.has_node(new_vid):
                    new_vid = f"Rescue|{wid}|{cand_pattern}"

                G.add_node(
                    new_vid, window=int(wid), base_str=cand_pattern,
                    positions=','.join(map(str, cand_positions)), positions_list=list(cand_positions),
                    count=float(cand['count']), ratio=0.0, coverage=0, rescued=True,
                    rescue_level='STEP_B_PLUS_READ_BRIDGE', rescue_source='STEP_B_PLUS', read_support=int(len(cand_reads))
                )

                if new_vid != cand_validation_id:
                    node_reads[new_vid] = set(cand_reads)
                state_to_node[key] = new_vid
                progress = True

                for u, support in left_supported:
                    if not G.has_edge(u, new_vid):
                        G.add_edge(u, new_vid, rescued=True, rescue_source='STEP_B_PLUS_READ_BRIDGE', read_support=int(support))
                for v, support in right_supported:
                    if not G.has_edge(new_vid, v):
                        G.add_edge(new_vid, v, rescued=True, rescue_source='STEP_B_PLUS_READ_BRIDGE', read_support=int(support))

        if not progress:
            break

    return G, rescue_records


def _graphml_safe_value(value):
    if value is None:
        return ""
    if isinstance(value, (str, int, float, bool)):
        return value
    if isinstance(value, (list, tuple, set)):
        return ",".join(str(x) for x in value)
    if isinstance(value, dict):
        return ";".join(f"{k}={v}" for k, v in sorted(value.items(), key=lambda x: str(x[0])))
    return str(value)


def make_graphml_safe_copy(G):
    H = nx.DiGraph()
    for k, v in G.graph.items():
        if k in {'node_default', 'edge_default'}:
            continue
        H.graph[k] = _graphml_safe_value(v)
    for node, data in G.nodes(data=True):
        safe_data = {str(k): _graphml_safe_value(v) for k, v in data.items()}
        H.add_node(str(node), **safe_data)
    for u, v, data in G.edges(data=True):
        safe_data = {str(k): _graphml_safe_value(val) for k, val in data.items()}
        H.add_edge(str(u), str(v), **safe_data)
    return H


def write_rescue_outputs(G, rescue_records, output_dir):
    graph_out = os.path.join(output_dir, "rescued_graph.graphml")
    G_graphml = make_graphml_safe_copy(G)
    nx.write_graphml(G_graphml, graph_out)


def parse_sam_and_map_reads(alignment_file, reference_fasta, G):
    node_reads = defaultdict(set)
    read_nodes = defaultdict(set)
    raw_read_profiles = {}

    window_positions = {}
    window_patterns = defaultdict(list)
    relevant_positions = set()
    for vid, d in G.nodes(data=True):
        w = int(d['window'])
        positions = list(d['positions_list'])
        window_positions[w] = positions
        relevant_positions.update(positions)
        window_patterns[w].append((vid, d['base_str']))

    if not relevant_positions:
        return node_reads, read_nodes, raw_read_profiles

    sorted_positions = sorted(relevant_positions)
    relevant_position_set = set(sorted_positions)

    fasta = pysam.FastaFile(reference_fasta)
    mode = alignment_mode(alignment_file)
    aln = pysam.AlignmentFile(alignment_file, mode, reference_filename=reference_fasta) if mode == 'rc' else pysam.AlignmentFile(alignment_file, mode)

    try:
        for read in aln.fetch(until_eof=True):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail or not read.query_sequence:
                continue

            r_name = read.query_name
            sequence = read.query_sequence.upper()
            ref_name = read.reference_name
            if ref_name is None:
                continue

            base_calls, insertion_calls, deletion_calls = {}, {}, {}
            qpos = 0
            rpos0 = int(read.reference_start)

            for op, length in read.cigartuples or ():
                if op in {0, 7, 8}:
                    start1 = rpos0 + 1
                    end1 = rpos0 + length
                    left = bisect_left(sorted_positions, start1)
                    right = bisect_right(sorted_positions, end1)
                    for pos in sorted_positions[left:right]:
                        qi = qpos + (pos - start1)
                        if 0 <= qi < len(sequence):
                            base = sequence[qi]
                            if base in {'A', 'C', 'G', 'T', 'N'}:
                                base_calls[pos] = base
                    qpos += length
                    rpos0 += length
                elif op == 1:
                    ins_seq = sequence[qpos:qpos + length].upper()
                    anchor_pos = rpos0
                    if anchor_pos in relevant_position_set and ins_seq:
                        insertion_calls[anchor_pos] = f"(I{ins_seq})"
                    qpos += length
                elif op == 2:
                    del_start1 = rpos0 + 1
                    try:
                        del_seq = fasta.fetch(ref_name, rpos0, rpos0 + length).upper()
                    except Exception:
                        del_seq = ''
                    if del_start1 in relevant_position_set and del_seq:
                        deletion_calls[del_start1] = f"(D{del_seq})"
                    rpos0 += length
                elif op == 3:
                    rpos0 += length
                elif op == 4:
                    qpos += length
                elif op in {5, 6}:
                    continue
                else:
                    qpos += length
                    rpos0 += length

            read_states = build_read_states(base_calls, insertion_calls, deletion_calls)
            if not read_states:
                continue

            raw_read_profiles[r_name] = read_states

            for wid, positions in window_positions.items():
                for vid, graph_pattern in window_patterns[wid]:
                    if read_matches_graph_pattern(read_states, positions, graph_pattern):
                        node_reads[vid].add(r_name)
                        read_nodes[r_name].add(vid)

    finally:
        aln.close()
        fasta.close()

    return node_reads, read_nodes, raw_read_profiles


def check_partial_read_bridge(s_reads, c_reads, last_pos, cand_pos, last_toks, cand_toks, raw_read_profiles):
    last_map = {p: t for p, t in zip(last_pos, last_toks) if t != '-'}
    cand_map = {p: t for p, t in zip(cand_pos, cand_toks) if t != '-'}

    bridge_reads = set()

    for r in c_reads:
        profile = raw_read_profiles.get(r, {})
        matches = 0
        conflict = False
        for p, t in last_map.items():
            if p in profile:
                if t in profile[p]:
                    matches += 1
                else:
                    if t.startswith('(') or any(val.startswith('(') for val in profile[p]):
                        continue
                    conflict = True
                    break
        if not conflict and matches >= 1:
            bridge_reads.add(r)

    for r in s_reads:
        profile = raw_read_profiles.get(r, {})
        matches = 0
        conflict = False
        for p, t in cand_map.items():
            if p in profile:
                if t in profile[p]:
                    matches += 1
                else:
                    if t.startswith('(') or any(val.startswith('(') for val in profile[p]):
                        continue
                    conflict = True
                    break
        if not conflict and matches >= 1:
            bridge_reads.add(r)

    return bridge_reads


def dynamic_mitosis_multiseed_threading(G, node_reads, raw_read_profiles, min_abundance=2):
    all_wids = sorted(list(set(d['window'] for n, d in G.nodes(data=True))))
    wid_to_vids = defaultdict(list)
    for n, d in G.nodes(data=True):
        wid_to_vids[d['window']].append(n)

    active_strains = []
    global_covered_reads = set()

    for wid in all_wids:
        candidates = wid_to_vids[wid]
        if not candidates:
            continue

        candidates = sorted(candidates, key=lambda x: len(node_reads.get(x, set())), reverse=True)

        for strain in active_strains:
            strain['claimed_this_window'] = False

        new_forks = []

        for cand in candidates:
            c_reads = node_reads.get(cand, set())
            if len(c_reads) == 0:
                continue

            cand_pos = G.nodes[cand].get('positions_list', [])
            cand_seq = G.nodes[cand].get('base_str', '')
            cand_toks = tokenize_pattern(cand_seq)
            c_wid = int(G.nodes[cand]['window'])

            best_strain = None
            best_score = -1
            best_overlap = 0
            best_has_edge = False
            best_is_soft_bridge = False

            for strain in active_strains:
                last_node = strain['path'][-1]
                s_wid = int(G.nodes[last_node]['window'])

                if c_wid <= s_wid or c_wid - s_wid > 6:
                    continue

                overlap = len(strain['identity_reads'] & c_reads)
                has_graph_edge = G.has_edge(last_node, cand)

                score = 0
                is_soft_bridge = False

                if overlap > 0 or has_graph_edge:
                    score = overlap * 2.0 + (10000 if has_graph_edge else 0) + (100 / (c_wid - s_wid))
                else:
                    last_pos = G.nodes[last_node].get('positions_list', [])
                    last_toks = tokenize_pattern(G.nodes[last_node].get('base_str', ''))

                    bridge_reads = check_partial_read_bridge(
                        strain['identity_reads'], c_reads,
                        last_pos, cand_pos, last_toks, cand_toks, raw_read_profiles
                    )

                    if len(bridge_reads) > 0:
                        score = len(bridge_reads) * 1.0 + (50 / (c_wid - s_wid))
                        is_soft_bridge = True

                if score > best_score and score > 0:
                    best_score = score
                    best_strain = strain
                    best_overlap = overlap
                    best_has_edge = has_graph_edge
                    best_is_soft_bridge = is_soft_bridge

            min_fork_reads = max(2, int(len(best_strain['identity_reads']) * 0.002)) if best_strain else min_abundance

            if best_strain:
                if not best_strain['claimed_this_window']:
                    best_strain['path'].append(cand)
                    best_strain['current_node'] = cand
                    best_strain['claimed_this_window'] = True
                    if best_is_soft_bridge:
                        best_strain['identity_reads'].update(c_reads)

                elif best_overlap >= min_fork_reads or best_has_edge or best_is_soft_bridge:
                    new_strain = {
                        'id': len(active_strains) + len(new_forks) + 1,
                        'path': best_strain['path'][:-1] + [cand],
                        'identity_reads': best_strain['identity_reads'].copy(),
                        'current_node': cand,
                        'claimed_this_window': True
                    }
                    if best_is_soft_bridge:
                        new_strain['identity_reads'].update(c_reads)
                    new_forks.append(new_strain)
            else:
                novel_reads = c_reads - global_covered_reads
                if len(novel_reads) >= min_abundance:
                    new_strain = {
                        'id': len(active_strains) + len(new_forks) + 1,
                        'path': [cand],
                        'identity_reads': set(novel_reads),
                        'current_node': cand,
                        'claimed_this_window': True
                    }
                    new_forks.append(new_strain)
                    global_covered_reads.update(novel_reads)

        for strain in active_strains:
            if not strain['claimed_this_window']:
                strain['current_node'] = None

        active_strains.extend(new_forks)

        for strain in active_strains:
            if not strain['current_node']:
                continue
            c_reads = node_reads.get(strain['current_node'], set())
            diverged_reads = set()
            for other in active_strains:
                if other['current_node'] and other['current_node'] != strain['current_node']:
                    diverged_reads.update(node_reads.get(other['current_node'], set()))
            potential_reads = strain['identity_reads'] - diverged_reads
            if len(potential_reads) >= min_abundance:
                strain['identity_reads'] = potential_reads
            same_path_competitor_history = set()
            for other in active_strains:
                if other['id'] != strain['id'] and other['current_node'] == strain['current_node']:
                    same_path_competitor_history.update(other['identity_reads'])
            safe_new_reads = c_reads - diverged_reads - same_path_competitor_history
            strain['identity_reads'].update(safe_new_reads)
            global_covered_reads.update(safe_new_reads)

        strains_by_node = defaultdict(list)
        for strain in active_strains:
            if strain['current_node']:
                strains_by_node[strain['current_node']].append(strain)

        strains_to_remove = set()
        for node, occupants in strains_by_node.items():
            if len(occupants) > 1:
                for i in range(len(occupants)):
                    for j in range(i + 1, len(occupants)):
                        s1 = occupants[i]
                        s2 = occupants[j]
                        if s1['id'] in strains_to_remove or s2['id'] in strains_to_remove:
                            continue

                        dict1 = {int(G.nodes[n]['window']): n for n in s1['path']}
                        dict2 = {int(G.nodes[n]['window']): n for n in s2['path']}

                        w_intersect = set(dict1.keys()) & set(dict2.keys())
                        overlap_len = len(w_intersect)

                        if overlap_len > 0:
                            diff_count = sum(1 for w in w_intersect if dict1[w] != dict2[w])
                            len1, len2 = len(dict1), len(dict2)
                            tail_len = min(len1, len2) - overlap_len
                            dynamic_diff_threshold = max(4, int(overlap_len * 0.002))
                            subset_tolerance = max(5, int(min(len1, len2) * 0.015))
                            if diff_count <= dynamic_diff_threshold and tail_len <= subset_tolerance:
                                if len(s1['identity_reads']) >= len(s2['identity_reads']):
                                    s1['identity_reads'].update(s2['identity_reads'])
                                    strains_to_remove.add(s2['id'])
                                else:
                                    s2['identity_reads'].update(s1['identity_reads'])
                                    strains_to_remove.add(s1['id'])

        active_strains = [s for s in active_strains if s['id'] not in strains_to_remove]

    if not active_strains:
        return []

    max_path_len = max(len(s['path']) for s in active_strains)
    max_reads = max(len(s['identity_reads']) for s in active_strains)

    dynamic_length_cutoff = max_path_len * 0.02
    privilege_abundance = max(min_abundance, max_reads * 0.001)
    relative_abundance_cutoff = max(min_abundance, max_reads * 0.001)

    valid_strains = []
    for s in active_strains:
        path = s['path']
        path_len = len(path)
        reads_cnt = len(s['identity_reads'])

        pass_length = (path_len >= dynamic_length_cutoff) or (reads_cnt >= privilege_abundance)
        pass_depth = (reads_cnt / path_len >= 0.01)
        pass_relative = (reads_cnt >= relative_abundance_cutoff)

        if pass_length and pass_depth and pass_relative:
            valid_strains.append(s)

    valid_strains = sorted(valid_strains, key=lambda x: len(x['identity_reads']), reverse=True)
    return [s['path'] for s in valid_strains]


def main():
    if os.path.exists(OUTPUT_DIR):
        for filename in os.listdir(OUTPUT_DIR):
            file_path = os.path.join(OUTPUT_DIR, filename)
            try:
                if os.path.isfile(file_path) or os.path.islink(file_path):
                    os.unlink(file_path)
                elif os.path.isdir(file_path):
                    shutil.rmtree(file_path)
            except Exception:
                pass
    else:
        os.makedirs(OUTPUT_DIR, exist_ok=True)

    G = load_and_clean_graph(GRAPHML_FILE)
    union_lib = load_stepB_plus_library(STEP_B_PLUS_FILE)

    validation_graph = make_validation_graph(G, union_lib)

    node_reads, read_nodes, raw_read_profiles = parse_sam_and_map_reads(
        ALIGNMENT_FILE, REFERENCE_FASTA, validation_graph
    )

    G_patched, rescue_records = patch_graph_with_stepB_plus(
        G, union_lib, node_reads, min_node_reads=MIN_RESCUE_READS, min_edge_reads=MIN_RESCUE_EDGE_READS
    )

    write_rescue_outputs(G_patched, rescue_records, OUTPUT_DIR)

    final_paths = dynamic_mitosis_multiseed_threading(
        G_patched, node_reads, raw_read_profiles, min_abundance=2
    )

    for i, path in enumerate(final_paths):
        strain_id = i + 1
        out_file = os.path.join(OUTPUT_DIR, f"strain_{strain_id}_path.txt")
        with open(out_file, 'w', encoding='utf-8') as fout:
            fout.write(f"# Strain {strain_id} node path\n")
            fout.write(f"# Node count: {len(path)}\n")
            fout.write("Window_ID\tBase_Str\tRead_Support\n")
            for node in path:
                read_support = len(node_reads.get(node, set()))
                if '|' in node:
                    parts = node.split('|')
                    if parts[0] in {'Rescue', 'UnionCandidate'} and len(parts) >= 3:
                        w = parts[1]
                        base = '|'.join(parts[2:])
                    else:
                        w, base = node.split('|', 1)
                    fout.write(f"{w}\t{base}\t{read_support}\n")
                else:
                    fout.write(f"{node}\t-\t{read_support}\n")

    print(f"[*] Haplotype path search completed: {len(final_paths)} paths reconstructed -> {OUTPUT_DIR}")


if __name__ == "__main__":
    main()