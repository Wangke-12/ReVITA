import os, re, math, csv, sys
from collections import defaultdict, Counter

if len(sys.argv) != 5:
    print("Usage: python filter_window_patterns.py <fixed_windows.txt> <merged_variants.txt> <indel_threshold.txt> <out_prefix>")
    sys.exit(1)

WINDOW_FILE = sys.argv[1]
MERGED_VARIANTS_FILE = sys.argv[2]
INDEL_THRESHOLD_FILE = sys.argv[3]
OUT_PREFIX = sys.argv[4]

MIN_FREQ = 0.002
ERROR_RATE = 0.05
POISSON_Z = 2
LIFT_THRESH = 1.5
CO_MIN = 1
PAIR_SUPPORT_FRAC = 0.3
MERGE_DIST = 1
OVERLAP_FRAC = 0.3

TOKEN_RE = re.compile(r'\((?:I|D)[A-Z]+\)|[ACGTN-]')


def normalize_variant_mark(mark):
    mark = mark.strip()
    if not mark or mark in {'.', '-'}:
        return None
    if mark.startswith('(') and mark.endswith(')'):
        mark = mark[1:-1].strip()
    if mark.startswith('I>'):
        return 'I' + mark[2:].strip().upper()
    if mark.startswith('D>'):
        return 'D' + mark[2:].strip().upper()
    return mark.upper()


def load_merged_variants(merged_file):
    pos_variants = defaultdict(set)
    pos_ref = {}
    pos_deletion_first_base = {}

    with open(merged_file, 'r', encoding='utf-8') as f:
        header = None
        rows = []
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            parts = line.rstrip('\n').split('\t')
            if header is None and parts[0].strip().lower() == 'position':
                header = [x.strip() for x in parts]
                continue
            rows.append(parts)

    header_map = {name.lower(): i for i, name in enumerate(header)} if header else {}

    for parts in rows:
        if not parts:
            continue
        try:
            pos = int(parts[0].strip())
        except (ValueError, IndexError):
            continue

        if header_map and 'variants' in header_map:
            ref_idx = header_map.get('ref', 1)
            var_idx = header_map['variants']
            indel_idx = header_map.get('indels', -1)
            ref = parts[ref_idx].strip() if ref_idx < len(parts) else '.'
            variants_field = parts[var_idx].strip() if var_idx < len(parts) else '.'
            indels_field = parts[indel_idx].strip() if indel_idx >= 0 and indel_idx < len(parts) else '.'
            variant_items = [x.strip() for x in variants_field.split(',') if x.strip() and x.strip() != '.']
            indel_items = [x.strip() for x in indels_field.split(',') if x.strip() and x.strip() not in {'.', '-'}]
        else:
            if len(parts) < 4:
                continue
            ref = parts[1].strip() if len(parts) > 1 else '.'
            var1 = parts[2].strip() if len(parts) > 2 else '.'
            var2 = parts[3].strip() if len(parts) > 3 else '.'
            indels_field = parts[4].strip() if len(parts) > 4 else '.'
            variant_items = [x for x in (var1, var2) if x and x != '.']
            indel_items = [x.strip() for x in indels_field.split(',') if x.strip() and x.strip() not in {'.', '-'}]

        if ref and ref not in {'.', '-'}:
            ref = ref.upper()
            pos_variants[pos].add(ref)
            pos_ref[pos] = ref

        for var in variant_items:
            mark = normalize_variant_mark(var)
            if mark:
                pos_variants[pos].add(mark)

        for indel in indel_items:
            mark = normalize_variant_mark(indel)
            if not mark:
                continue
            pos_variants[pos].add(mark)
            if mark.startswith('D') and len(mark) > 1:
                pos_deletion_first_base[pos] = mark[1]

    return pos_variants, pos_ref, pos_deletion_first_base


def parse_pattern_uploaded(pattern_str):
    if not pattern_str or ':' not in pattern_str:
        return None, None
    try:
        pattern, count_str = pattern_str.rsplit(':', 1)
        count = int(count_str)
    except ValueError:
        return None, None

    bases = []
    i = 0
    while i < len(pattern):
        if pattern[i] == '(':
            j = pattern.find(')', i)
            if j == -1:
                return None, None
            bases.append(pattern[i:j+1])
            i = j + 1
        else:
            bases.append(pattern[i])
            i += 1
    return bases, count


def has_valid_variants_uploaded(bases, positions, pos_variants, pos_ref, pos_deletion_first_base):
    if not bases or not positions:
        return False
    if len(bases) != len(positions):
        return False

    for pos, base in zip(positions, bases):
        if isinstance(base, str) and base.startswith('(') and base.endswith(')'):
            indel_mark = base[1:-1]
            if pos not in pos_variants or indel_mark not in pos_variants[pos]:
                return False
            continue

        if pos not in pos_variants:
            return False

        if pos in pos_deletion_first_base:
            if base == pos_deletion_first_base[pos] or base == pos_ref.get(pos, ''):
                continue

        variant_set = pos_variants[pos]
        if all(v.startswith('I') for v in variant_set):
            if base in variant_set or base == pos_ref.get(pos, ''):
                continue
            else:
                return False

        if base not in variant_set:
            return False

    return True


def has_indel_pattern_uploaded(bases):
    for b in bases:
        if isinstance(b, str) and b.startswith('(') and b.endswith(')'):
            return True
    return False


def split_pattern_tokens(s):
    return TOKEN_RE.findall(s.strip()) if s else []


def parse_pattern_orig(p):
    if not p:
        return None, 0
    if ':' in p:
        base, cnt = p.rsplit(':', 1)
        try:
            cnt = int(cnt)
        except Exception:
            cnt = 0
    else:
        base, cnt = p, 0
    return split_pattern_tokens(base), cnt


def ordered_unique(items):
    seen = set()
    out = []
    for item in items:
        if item not in seen:
            seen.add(item)
            out.append(item)
    return out


def load_indel_threshold(path):
    try:
        with open(path, 'r') as f:
            txt = f.read().strip()
            return float(txt) if txt else 0.12
    except Exception:
        return 0.12


def load_window_file(path):
    windows = {}
    with open(path, 'r', encoding='utf-8') as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            parts = line.rstrip('\n').split('\t')
            if not parts:
                continue
            try:
                wid = int(parts[0])
            except (ValueError, IndexError):
                continue
            if len(parts) < 9:
                continue
            try:
                coverage = int(parts[3])
            except ValueError:
                coverage = 0
            try:
                variant_pos = tuple(int(x) for x in parts[6].split(',') if x.strip())
            except ValueError:
                variant_pos = tuple()
            patterns = [p.strip() for p in parts[8].split('; ') if p.strip()]
            windows[wid] = {'parts': parts, 'positions': variant_pos, 'coverage': coverage, 'patterns': patterns}
    return windows


def load_all_pattern_reads(filepath):
    window_pattern_reads = defaultdict(lambda: defaultdict(set))
    if not os.path.exists(filepath):
        print(f"Warning: Reads mapping file not found ({filepath}), skipping read-based rescue.")
        return window_pattern_reads

    with open(filepath, 'r', encoding='utf-8') as f:
        for line in f:
            if line.startswith('Window_ID') or line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            if len(parts) < 4:
                continue
            try:
                wid = int(parts[0])
                pattern = parts[1]
                reads = set(parts[3].split(','))
                window_pattern_reads[wid][pattern] = reads
            except ValueError:
                continue

    return window_pattern_reads


def stepB_rescue_by_read_linkage(stepA_candidates, stepB_strict_keep, prev_window_kept_reads, current_window_reads_map, forward_ratio_thr=0.6):
    if not prev_window_kept_reads or not current_window_reads_map:
        return stepB_strict_keep

    strict_kept_set = set(stepB_strict_keep)
    rescued_patterns = []

    for cand in stepA_candidates:
        if cand in strict_kept_set:
            continue

        cand_base = cand.split(':')[0]
        cand_reads = current_window_reads_map.get(cand_base, set())

        if not cand_reads:
            continue

        is_rescued = False
        for prev_reads in prev_window_kept_reads:
            if not prev_reads:
                continue

            overlap = len(cand_reads.intersection(prev_reads))
            retention_rate = overlap / len(prev_reads)

            if retention_rate >= forward_ratio_thr:
                is_rescued = True
                break

        if is_rescued:
            rescued_patterns.append(cand)

    return ordered_unique(stepB_strict_keep + rescued_patterns)


def poisson_threshold(coverage, error_rate=ERROR_RATE, z=POISSON_Z):
    lam = coverage * error_rate
    thresh = lam + z * math.sqrt(lam) if lam > 0 else 1
    return int(math.ceil(thresh))


def stepA_initial_filter_lowcount(window_info, indel_thr, pos_variants, pos_ref, pos_deletion_first_base):
    patterns = window_info['patterns']
    positions = window_info['positions']
    coverage = window_info['coverage'] or 0
    parsed_all = []

    for p in patterns:
        bases, cnt = parse_pattern_uploaded(p)
        if bases is None or cnt is None:
            continue
        if len(bases) != len(positions):
            continue
        if not has_valid_variants_uploaded(bases, list(positions), pos_variants, pos_ref, pos_deletion_first_base):
            continue
        parsed_all.append((p, bases, cnt))

    if not parsed_all:
        return [], [], []

    poisson_thr = poisson_threshold(coverage)
    abs_min = max(1, int(round(coverage * MIN_FREQ)))

    stepA_keep = []
    indel_cands = []

    for orig, bases, cnt in parsed_all:
        if has_indel_pattern_uploaded(bases):
            if cnt >= coverage * indel_thr:
                stepA_keep.append(orig if ':' in orig else f"{''.join(bases)}:{cnt}")
            else:
                indel_cands.append((orig, bases, cnt))
        else:
            min_req = min(abs_min, poisson_thr)
            if cnt >= min_req:
                stepA_keep.append(orig if ':' in orig else f"{''.join(bases)}:{cnt}")

    return stepA_keep, indel_cands, parsed_all


def stepB_cooccurrence_filter_lowcount(stepA_keep, parsed_all, positions):
    if not stepA_keep:
        return []

    parsed_patterns = []
    for p in stepA_keep:
        toks, cnt = parse_pattern_uploaded(p)
        if toks is None:
            toks, cnt = parse_pattern_orig(p)
        if toks is not None:
            parsed_patterns.append((toks, int(cnt), p))

    if not parsed_patterns:
        return []

    parsed_patterns.sort(key=lambda x: x[1], reverse=True)
    max_count = parsed_patterns[0][1]
    threshold_count = max_count * 0.1

    top_two_patterns = parsed_patterns[:2]
    final_keep = []
    for toks, cnt, pstr in parsed_patterns:
        if cnt >= threshold_count or (toks, cnt, pstr) in top_two_patterns:
            final_keep.append(f"{''.join(toks)}:{cnt}")

    return final_keep


def find_common_base_positions(patterns, positions):
    if not patterns or len(patterns) < 2:
        return {}

    parsed_patterns = []
    for p in patterns:
        toks, cnt = parse_pattern_uploaded(p)
        if toks is not None and len(toks) == len(positions):
            parsed_patterns.append(toks)

    if len(parsed_patterns) < 2:
        return {}

    common_positions = {}
    L = len(positions)
    for i in range(L):
        first_base = parsed_patterns[0][i]
        if all(parsed_patterns[j][i] == first_base for j in range(1, len(parsed_patterns))):
            common_positions[i] = first_base

    return common_positions


def find_diverse_patterns(stepB_patterns, all_parsed_patterns, common_positions, min_different_positions_ratio=0.2):
    if not common_positions or not all_parsed_patterns:
        return []

    stepB_bases = set()
    for p in stepB_patterns:
        toks, cnt = parse_pattern_uploaded(p)
        if toks is not None:
            stepB_bases.add(''.join(toks))

    min_different_positions = max(1, int(len(common_positions) * min_different_positions_ratio))
    candidate_patterns = []

    for orig, bases, cnt in all_parsed_patterns:
        base_str = ''.join(bases)
        if base_str in stepB_bases:
            continue

        different_count = sum(
            1 for pos_idx, common_base in common_positions.items()
            if pos_idx < len(bases) and bases[pos_idx] != common_base
        )

        if different_count >= min_different_positions:
            candidate_patterns.append({
                'pattern': f"{base_str}:{cnt}",
                'different_count': different_count,
                'count': cnt,
                'base_str': base_str
            })

    if not candidate_patterns:
        return []

    max_count_comb = max(candidate_patterns, key=lambda x: x['count'])
    max_diff_comb = max(candidate_patterns, key=lambda x: x['different_count'])
    selected_candidates = ordered_unique([max_count_comb['pattern'], max_diff_comb['pattern']])

    return selected_candidates


def stepB_plus_diversity(stepB_keep, parsed_all, positions):
    if not stepB_keep:
        return stepB_keep

    common_positions = find_common_base_positions(stepB_keep, positions)
    if not common_positions:
        return stepB_keep

    diverse_patterns = find_diverse_patterns(stepB_keep, parsed_all, common_positions)
    if diverse_patterns:
        stepB_keep.extend(diverse_patterns)

    return stepB_keep


def hamming(a, b):
    if len(a) != len(b):
        return max(len(a), len(b))
    return sum(1 for x, y in zip(a, b) if x != y)


def consensus_of_members(members):
    if not members:
        return [], 0
    L = len(members[0][0])
    tot = sum(cnt for _, cnt in members)
    consensus = []
    for i in range(L):
        c = Counter()
        for toks, cnt in members:
            c[toks[i]] += cnt
        tok, _ = c.most_common(1)[0]
        consensus.append(tok)
    return consensus, tot


def stepC_cluster_selective_patterns(b_top_keep, b_plus_keep, parsed_all, coverage):
    def get_base_patterns(pattern_list):
        base_set = set()
        for p in pattern_list:
            toks, cnt = parse_pattern_uploaded(p)
            if toks is not None:
                base_set.add(''.join(toks))
        return base_set

    b_top_bases = get_base_patterns(b_top_keep)
    b_plus_bases = get_base_patterns(b_plus_keep)
    supplemental_bases = b_plus_bases - b_top_bases

    supplemental_patterns = []
    for p in b_plus_keep:
        toks, cnt = parse_pattern_uploaded(p)
        if toks is not None:
            base_str = ''.join(toks)
            if base_str in supplemental_bases:
                supplemental_patterns.append({'pattern': p, 'tokens': toks, 'count': cnt, 'base_str': base_str})

    def calculate_similarity(tokens1, tokens2):
        if len(tokens1) != len(tokens2):
            return 0.0
        matches = sum(1 for t1, t2 in zip(tokens1, tokens2) if t1 == t2)
        return matches / len(tokens1)

    clusters = []
    for candidate in supplemental_patterns:
        best_cluster_idx = None
        best_similarity = 0.0
        for idx, cluster in enumerate(clusters):
            similarity = calculate_similarity(candidate['tokens'], cluster['center'])
            if similarity >= 0.8 and similarity > best_similarity:
                best_cluster_idx = idx
                best_similarity = similarity
        if best_cluster_idx is not None:
            cluster = clusters[best_cluster_idx]
            cluster['members'].append(candidate)
            cluster['total_count'] += candidate['count']
            L = len(candidate['tokens'])
            new_center = []
            for i in range(L):
                base_counter = Counter()
                for member in cluster['members']:
                    base_counter[member['tokens'][i]] += member['count']
                most_common_base, _ = base_counter.most_common(1)[0]
                new_center.append(most_common_base)
            cluster['center'] = new_center
            cluster['center_str'] = ''.join(new_center)
        else:
            clusters.append({
                'members': [candidate],
                'center': candidate['tokens'][:],
                'center_str': candidate['base_str'],
                'total_count': candidate['count']
            })

    clustered_patterns = []
    for cluster in clusters:
        if len(cluster['members']) > 1:
            consensus_pattern = f"{cluster['center_str']}:{cluster['total_count']}"
            clustered_patterns.append(consensus_pattern)
        else:
            single = cluster['members'][0]
            clustered_patterns.append(f"{single['base_str']}:{single['count']}")

    unique_patterns = {}
    for pattern in clustered_patterns:
        toks, cnt = parse_pattern_uploaded(pattern)
        if toks is not None:
            base_str = ''.join(toks)
            if base_str in unique_patterns:
                if cnt > unique_patterns[base_str]['count']:
                    unique_patterns[base_str] = {'pattern': pattern, 'count': cnt}
            else:
                unique_patterns[base_str] = {'pattern': pattern, 'count': cnt}

    for pattern in b_top_keep:
        toks, cnt = parse_pattern_uploaded(pattern)
        if toks is not None:
            base_str = ''.join(toks)
            if base_str in unique_patterns:
                if cnt > unique_patterns[base_str]['count']:
                    unique_patterns[base_str] = {'pattern': pattern, 'count': cnt}
            else:
                unique_patterns[base_str] = {'pattern': pattern, 'count': cnt}

    all_patterns = [item['pattern'] for item in unique_patterns.values()]

    max_count = 0
    parsed_patterns = []
    for p in all_patterns:
        toks, cnt = parse_pattern_uploaded(p)
        if toks is not None:
            parsed_patterns.append({'pattern': p, 'tokens': toks, 'count': cnt, 'base_str': ''.join(toks)})
            if cnt > max_count:
                max_count = cnt

    count_threshold = max_count * 0.1
    high_count_patterns = {}
    low_count_patterns = []
    for item in parsed_patterns:
        if item['count'] >= count_threshold:
            high_count_patterns[item['base_str']] = item
        else:
            low_count_patterns.append(item)

    for low in low_count_patterns:
        best_match = None
        for high_base, high_item in high_count_patterns.items():
            if hamming(low['tokens'], high_item['tokens']) == 1:
                best_match = high_item
                break
        if best_match is not None:
            new_count = best_match['count'] + low['count']
            new_pattern = f"{best_match['base_str']}:{new_count}"
            high_count_patterns[best_match['base_str']]['count'] = new_count
            high_count_patterns[best_match['base_str']]['pattern'] = new_pattern
        else:
            high_count_patterns[low['base_str']] = low
            high_count_patterns[low['base_str']]['pattern'] = f"{low['base_str']}:{low['count']}"

    final_patterns = [item['pattern'] for item in high_count_patterns.values()]
    return final_patterns, all_patterns


def run_pipeline_lowcount(window_file, merged_variants_file, indel_file, out_prefix):
    outdir = os.path.dirname(out_prefix)
    if outdir and not os.path.exists(outdir):
        os.makedirs(outdir)

    output_file = f"{out_prefix}_filtered_window_analysis.txt"
    stepA_output_file = f"{out_prefix}_stepA_initial_filter_results.txt"
    stepB_output_file = f"{out_prefix}_stepB_cooccurrence_filter_results.txt"
    stepBplus_output_file = f"{out_prefix}_stepB_plus_diversity_results.txt"
    stepC_output_file = f"{out_prefix}_stepC_clustering_results.txt"
    stepC_union_output_file = f"{out_prefix}_stepC_union_results.txt"

    header = (
        "Window number\tStart position\tEnd position\tCoverage reads count\t"
        "Total reads in the window\tCoverage variant count\tVariant site list\t"
        "Variant combination count\tCombination and count\tRescued\tRescue level\n"
    )
    for f in [stepA_output_file, stepB_output_file, stepBplus_output_file, stepC_output_file, stepC_union_output_file]:
        with open(f, "w", encoding='utf-8') as fh:
            fh.write(header)

    indel_thr = load_indel_threshold(indel_file)
    pos_variants, pos_ref, pos_deletion_first_base = load_merged_variants(merged_variants_file)
    windows = load_window_file(window_file)
    if not windows:
        raise RuntimeError(f"No valid windows found in window file: {window_file}")

    for info in windows.values():
        while len(info['parts']) < 11:
            info['parts'].append('-')

    all_reads_file = window_file.replace('fixed_windows.txt', 'all_pattern_reads.txt')
    window_pattern_reads = load_all_pattern_reads(all_reads_file)
    prev_window_kept_reads = []

    stats = []
    final_candidates = {}
    b_top_keep_dict = {}
    b_plus_keep_dict = {}
    c_union_dict = {}

    for wid in sorted(windows.keys()):
        info = windows[wid]
        positions = info['positions']
        coverage = info['coverage']
        orig_patterns = info['patterns']

        a_keep, indel_cands, parsed_all = stepA_initial_filter_lowcount(info, indel_thr, pos_variants, pos_ref, pos_deletion_first_base)
        parts_list = info["parts"].copy()
        parts_list[7] = str(len(a_keep))
        parts_list[8] = '; '.join(a_keep) if a_keep else ' '
        with open(stepA_output_file, "a", encoding='utf-8') as fa:
            fa.write("\t".join(parts_list) + "\n")

        b_strict_keep = stepB_cooccurrence_filter_lowcount(a_keep, parsed_all, positions)

        current_reads_map = window_pattern_reads.get(wid, {})
        b_keep = stepB_rescue_by_read_linkage(
            stepA_candidates=a_keep,
            stepB_strict_keep=b_strict_keep,
            prev_window_kept_reads=prev_window_kept_reads,
            current_window_reads_map=current_reads_map,
            forward_ratio_thr=0.6
        )

        current_kept_reads_list = []
        for p in b_keep:
            base_str = p.split(':')[0]
            r_set = current_reads_map.get(base_str, set())
            if r_set:
                current_kept_reads_list.append(r_set)
        prev_window_kept_reads = current_kept_reads_list

        parts_list = info["parts"].copy()
        parts_list[7] = str(len(b_keep))
        parts_list[8] = '; '.join(b_keep) if b_keep else ' '
        with open(stepB_output_file, "a", encoding='utf-8') as fb:
            fb.write("\t".join(parts_list) + "\n")

        b_top_keep = b_keep.copy()
        b_top_keep_dict[wid] = b_top_keep

        b_plus_keep = stepB_plus_diversity(b_top_keep.copy(), parsed_all, positions)
        b_plus_keep_dict[wid] = b_plus_keep

        b_union_keep = ordered_unique(b_keep + b_plus_keep)
        parts_list = info["parts"].copy()
        parts_list[7] = str(len(b_union_keep))
        parts_list[8] = '; '.join(b_union_keep) if b_union_keep else ' '
        with open(stepBplus_output_file, "a", encoding='utf-8') as fbp:
            fbp.write("\t".join(parts_list) + "\n")

        c_keep, c_union_patterns = stepC_cluster_selective_patterns(b_top_keep, b_plus_keep, parsed_all, coverage)
        final_candidates[wid] = c_keep
        c_union_dict[wid] = c_union_patterns

        parts_list = info["parts"].copy()
        parts_list[7] = str(len(c_keep))
        parts_list[8] = '; '.join(c_keep) if c_keep else ' '
        with open(stepC_output_file, "a", encoding='utf-8') as fc:
            fc.write("\t".join(parts_list) + "\n")

        parts_list = info["parts"].copy()
        parts_list[7] = str(len(c_union_patterns))
        parts_list[8] = '; '.join(c_union_patterns) if c_union_patterns else ' '
        with open(stepC_union_output_file, "a", encoding='utf-8') as fcu:
            fcu.write("\t".join(parts_list) + "\n")

        stats.append((wid, len(orig_patterns), len(a_keep), len(b_keep), len(b_plus_keep), len(c_keep)))

    with open(output_file, 'w', encoding='utf-8') as outf:
        outf.write(header)
        for wid, info in windows.items():
            parts = info['parts']
            pats = final_candidates.get(wid, [])
            parts[7] = str(len(pats))
            parts[8] = '; '.join(pats) if pats else ' '
            outf.write('\t'.join(parts) + '\n')

    rpt = os.path.splitext(output_file)[0] + "_step_stats.csv"
    with open(rpt, 'w', encoding='utf-8', newline='') as cf:
        w = csv.writer(cf)
        w.writerow(['window', 'raw_patterns', 'A_keep', 'B_keep', 'B_plus_diversity', 'C_keep_after_supplement'])
        for row in stats:
            w.writerow(row)

    print(f"[*] Initial window pattern filtering completed ({len(windows)} windows) -> {output_file}")


if __name__ == "__main__":
    run_pipeline_lowcount(WINDOW_FILE, MERGED_VARIANTS_FILE, INDEL_THRESHOLD_FILE, OUT_PREFIX)