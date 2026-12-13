#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import re
import csv
import sys
from collections import defaultdict

import networkx as nx

try:
    from graphviz import Digraph
    HAS_GRAPHVIZ = True
except Exception:
    Digraph = None
    HAS_GRAPHVIZ = False

TOKEN_RE = re.compile(r'\((?:I|D)[A-Z]+\)|[ACGTN-]')


def split_pattern_tokens(s):
    if not s:
        return []
    return TOKEN_RE.findall(s.strip())


def parse_pattern_str(pattern_str):
    if not pattern_str or ':' not in pattern_str:
        return None, None, None

    try:
        base, cnt = pattern_str.rsplit(':', 1)
        cnt = int(cnt)
    except (ValueError, TypeError):
        return None, None, None

    tokens = split_pattern_tokens(base)
    if not tokens:
        return None, None, None

    base_str = ''.join(tokens)
    return tokens, cnt, base_str


def load_window_file(path):
    if not os.path.exists(path):
        raise FileNotFoundError(f"Window file not found: {path}")

    windows = {}

    with open(path, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.rstrip('\n')
            if not line.strip() or line.startswith('#'):
                continue

            parts = line.split('\t')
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
                positions = tuple(
                    int(x.strip()) for x in parts[6].split(',') if x.strip()
                )
            except ValueError:
                positions = tuple()

            patterns = [p.strip() for p in parts[8].split(';') if p.strip()]

            rescued = False
            rescue_level = '-'
            if len(parts) >= 10:
                rescued_text = parts[9].strip().upper()
                rescued = rescued_text in {'YES', 'Y', 'TRUE', '1', '是'}
            if len(parts) >= 11:
                rescue_level = parts[10].strip() or '-'

            windows[wid] = {
                'parts': parts,
                'positions': positions,
                'coverage': coverage,
                'patterns': patterns,
                'rescued': rescued,
                'rescue_level': rescue_level,
            }

    return windows


def validate_window_patterns(windows):
    issues = []

    for wid in sorted(windows):
        info = windows[wid]
        L = len(info['positions'])

        for p in info['patterns']:
            tokens, cnt, base_str = parse_pattern_str(p)
            if tokens is None:
                issues.append((wid, p, 'PATTERN_PARSE_FAILED'))
                continue
            if len(tokens) != L:
                issues.append((wid, p, f'TOKEN_COUNT_{len(tokens)}_NE_POSITION_COUNT_{L}'))

    return issues


def build_vertices(windows):
    vertices = {}

    for wid in sorted(windows):
        info = windows[wid]

        parsed_patterns = []
        total_count = 0
        for p in info['patterns']:
            tokens, cnt, base_str = parse_pattern_str(p)
            if tokens is None or len(tokens) != len(info['positions']):
                continue
            parsed_patterns.append((tokens, cnt, base_str))
            total_count += cnt

        for tokens, cnt, base_str in parsed_patterns:
            vid = f"{wid}|{base_str}"
            ratio = cnt / total_count if total_count > 0 else 0.0

            if vid in vertices:
                vertices[vid]['count'] += cnt
                continue

            vertices[vid] = {
                'window': wid,
                'tokens': tokens,
                'base_str': base_str,
                'positions': info['positions'],
                'count': cnt,
                'ratio': ratio,
                'coverage': info['coverage'],
                'rescued': info['rescued'],
                'rescue_level': info['rescue_level'],
            }

    by_window = defaultdict(list)
    for vid, v in vertices.items():
        by_window[v['window']].append(vid)

    for wid, vids in by_window.items():
        total = sum(vertices[vid]['count'] for vid in vids)
        for vid in vids:
            vertices[vid]['ratio'] = vertices[vid]['count'] / total if total > 0 else 0.0

    return vertices


def get_overlap_positions_in_order(source_positions, target_positions):
    target_set = set(target_positions)
    return [pos for pos in source_positions if pos in target_set]


def map_positions_to_indices(window_positions, overlap_positions):
    pos_to_idx = {pos: idx for idx, pos in enumerate(window_positions)}
    return [pos_to_idx[pos] for pos in overlap_positions if pos in pos_to_idx]


def tokens_compatible(token1, token2, allow_gap_base_match=False):
    if token1 == token2:
        return True

    if allow_gap_base_match:
        if token1 == '-' and token2 in {'A', 'C', 'G', 'T', 'N'}:
            return True
        if token2 == '-' and token1 in {'A', 'C', 'G', 'T', 'N'}:
            return True

    return False


def compare_two_patterns(tokens1, positions1, tokens2, positions2, allow_gap_base_match=False):
    overlap_positions = get_overlap_positions_in_order(positions1, positions2)
    if not overlap_positions:
        return False, 0, 'NO_OVERLAP'

    idxs1 = map_positions_to_indices(positions1, overlap_positions)
    idxs2 = map_positions_to_indices(positions2, overlap_positions)

    if len(idxs1) != len(idxs2):
        return False, len(overlap_positions), 'OVERLAP_INDEX_ERROR'

    for pos, i1, i2 in zip(overlap_positions, idxs1, idxs2):
        if i1 >= len(tokens1) or i2 >= len(tokens2):
            return False, len(overlap_positions), f'INDEX_OUT_OF_RANGE_AT_{pos}'

        t1 = tokens1[i1]
        t2 = tokens2[i2]
        if not tokens_compatible(t1, t2, allow_gap_base_match):
            return False, len(overlap_positions), f'MISMATCH_AT_{pos}:{t1}!={t2}'

    return True, len(overlap_positions), ''


def build_graph(window_file, out_prefix):
    out_dir = os.path.dirname(os.path.abspath(out_prefix))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    windows = load_window_file(window_file)
    if not windows:
        raise RuntimeError(f"No valid windows found in file: {window_file}")

    validation_issues = validate_window_patterns(windows)
    vertices = build_vertices(windows)

    sorted_vids = sorted(
        vertices,
        key=lambda vid: (
            vertices[vid]['window'],
            -vertices[vid]['count'],
            vertices[vid]['base_str'].count('-'),
            vertices[vid]['base_str'],
        )
    )

    G = nx.DiGraph()

    for vid in sorted_vids:
        v = vertices[vid]
        G.add_node(
            vid,
            window=int(v['window']),
            base_str=v['base_str'],
            positions=','.join(map(str, v['positions'])),
            count=int(v['count']),
            ratio=float(v['ratio']),
            coverage=int(v['coverage']),
            rescued=bool(v['rescued']),
            rescue_level=str(v['rescue_level']),
            gap_count=int(v['base_str'].count('-')),
        )

    nodes_by_window = defaultdict(list)
    for vid in sorted_vids:
        nodes_by_window[vertices[vid]['window']].append(vid)

    raw_edges = []
    unmatched_records = []

    sorted_wids = sorted(windows)
    existing_wids = set(sorted_wids)

    for w1 in sorted_wids:
        w2 = w1 + 1

        if w2 not in existing_wids:
            for vid1 in nodes_by_window.get(w1, []):
                v1 = vertices[vid1]
                unmatched_records.append({
                    'vertex_id': vid1,
                    'window': w1,
                    'base_str': v1['base_str'],
                    'count': v1['count'],
                    'next_window': w2,
                    'reason': 'NEXT_WINDOW_MISSING',
                })
            continue

        info1 = windows[w1]
        info2 = windows[w2]

        overlap_positions = get_overlap_positions_in_order(
            info1['positions'], info2['positions']
        )

        if not overlap_positions:
            for vid1 in nodes_by_window.get(w1, []):
                v1 = vertices[vid1]
                unmatched_records.append({
                    'vertex_id': vid1,
                    'window': w1,
                    'base_str': v1['base_str'],
                    'count': v1['count'],
                    'next_window': w2,
                    'reason': 'NO_OVERLAP_WITH_NEXT_WINDOW',
                })
            continue

        allow_gap_base_match = bool(info1['rescued'] or info2['rescued'])

        for vid1 in nodes_by_window.get(w1, []):
            v1 = vertices[vid1]
            matched = False
            mismatch_reasons = []

            for vid2 in nodes_by_window.get(w2, []):
                v2 = vertices[vid2]

                ok, overlap_count, reason = compare_two_patterns(
                    v1['tokens'],
                    v1['positions'],
                    v2['tokens'],
                    v2['positions'],
                    allow_gap_base_match=allow_gap_base_match,
                )

                if ok:
                    raw_edges.append({
                        'src_vid': vid1,
                        'src_window': w1,
                        'src_base': v1['base_str'],
                        'src_count': v1['count'],
                        'dst_vid': vid2,
                        'dst_window': w2,
                        'dst_base': v2['base_str'],
                        'dst_count': v2['count'],
                        'overlap_positions': ','.join(map(str, overlap_positions)),
                        'overlap_count': overlap_count,
                        'rescue_relaxed': allow_gap_base_match,
                    })
                    matched = True
                elif reason:
                    mismatch_reasons.append(reason)

            if not matched:
                reason = mismatch_reasons[0] if mismatch_reasons else 'NO_COMPATIBLE_PATTERN'
                unmatched_records.append({
                    'vertex_id': vid1,
                    'window': w1,
                    'base_str': v1['base_str'],
                    'count': v1['count'],
                    'next_window': w2,
                    'reason': reason,
                })

    raw_edges.sort(
        key=lambda e: (
            e['src_window'],
            e['dst_window'],
            -e['src_count'],
            -e['dst_count'],
            e['src_base'].count('-'),
            e['dst_base'].count('-'),
            e['src_vid'],
            e['dst_vid'],
        )
    )

    edges = []
    for e in raw_edges:
        if G.has_edge(e['src_vid'], e['dst_vid']):
            continue
        G.add_edge(
            e['src_vid'],
            e['dst_vid'],
            overlap_positions=e['overlap_positions'],
            overlap_count=int(e['overlap_count']),
            rescue_relaxed=bool(e['rescue_relaxed']),
        )
        edges.append(e)

    vertices_out = f"{out_prefix}_vertices.csv"
    with open(vertices_out, 'w', encoding='utf-8', newline='') as f:
        writer = csv.writer(f)
        writer.writerow([
            'vertex_id', 'window', 'base_str', 'positions',
            'count', 'ratio', 'coverage', 'rescued',
            'rescue_level', 'gap_count'
        ])
        for vid in sorted_vids:
            v = vertices[vid]
            writer.writerow([
                vid,
                v['window'],
                v['base_str'],
                ','.join(map(str, v['positions'])),
                v['count'],
                f"{v['ratio']:.12g}",
                v['coverage'],
                'YES' if v['rescued'] else 'NO',
                v['rescue_level'],
                v['base_str'].count('-'),
            ])

    edges_out = f"{out_prefix}_edges.csv"
    with open(edges_out, 'w', encoding='utf-8', newline='') as f:
        writer = csv.writer(f)
        writer.writerow([
            'src_vid', 'src_window', 'src_base', 'src_count',
            'dst_vid', 'dst_window', 'dst_base', 'dst_count',
            'overlap_positions', 'overlap_count', 'rescue_relaxed'
        ])
        for e in edges:
            writer.writerow([
                e['src_vid'], e['src_window'], e['src_base'], e['src_count'],
                e['dst_vid'], e['dst_window'], e['dst_base'], e['dst_count'],
                e['overlap_positions'], e['overlap_count'],
                'YES' if e['rescue_relaxed'] else 'NO',
            ])

    unmatched_out = f"{out_prefix}_unmatched_vertices.csv"
    with open(unmatched_out, 'w', encoding='utf-8', newline='') as f:
        writer = csv.writer(f)
        writer.writerow([
            'vertex_id', 'window', 'base_str', 'count',
            'next_window', 'reason'
        ])
        for r in unmatched_records:
            writer.writerow([
                r['vertex_id'], r['window'], r['base_str'], r['count'],
                r['next_window'], r['reason']
            ])

    validation_out = f"{out_prefix}_graph_validation_issues.csv"
    with open(validation_out, 'w', encoding='utf-8', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['window', 'pattern', 'issue'])
        for row in validation_issues:
            writer.writerow(row)

    graphml_out = f"{out_prefix}_graph.graphml"
    nx.write_graphml(G, graphml_out)

    dot_out = f"{out_prefix}_graph.dot"
    pdf_out = f"{out_prefix}_graph.pdf"

    if HAS_GRAPHVIZ:
        dot = Digraph(format='pdf')

        for vid in sorted_vids:
            v = vertices[vid]
            rescue_tag = f"\nRescue:{v['rescue_level']}" if v['rescued'] else ''
            label = (
                f"W{v['window']}|{v['base_str']}\n"
                f"Count:{v['count']} Ratio:{v['ratio']:.4f}"
                f"{rescue_tag}"
            )
            dot.node(vid, label=label)

        for e in edges:
            edge_label = f"overlap={e['overlap_count']}"
            if e['rescue_relaxed']:
                edge_label += " | Rescue-relaxed"
            dot.edge(e['src_vid'], e['dst_vid'], label=edge_label)

        with open(dot_out, 'w', encoding='utf-8') as f:
            f.write(dot.source)

        try:
            rendered = dot.render(filename=out_prefix + '_graph', format='pdf', cleanup=False)
            if rendered != pdf_out and os.path.exists(rendered):
                pdf_out = rendered
        except Exception as e:
            print(f"[!] DOT written, but PDF rendering failed: {e}")
    else:
        with open(dot_out, 'w', encoding='utf-8') as f:
            f.write('digraph G {\n')
            for vid in sorted_vids:
                safe_vid = vid.replace('"', '\\"')
                f.write(f'  "{safe_vid}";\n')
            for e in edges:
                u = e['src_vid'].replace('"', '\\"')
                v = e['dst_vid'].replace('"', '\\"')
                f.write(f'  "{u}" -> "{v}";\n')
            f.write('}\n')

    print(f"[*] Variant graph built: {len(vertices)} vertices, {len(edges)} edges.")
    return G


def print_usage():
    print(
        "Usage:\n"
        "  python build_variant_graph.py <filtered_windows.txt> <out_prefix>\n\n"
        "Example:\n"
        "  python build_variant_graph.py ReVITA_dynamic_filtered_window_analysis.txt ReVITA"
    )


if __name__ == '__main__':
    if len(sys.argv) != 3:
        print_usage()
        sys.exit(1)

    build_graph(sys.argv[1], sys.argv[2])
