import os, re, math, csv, sys, datetime
from collections import defaultdict, Counter
import numpy as np

if len(sys.argv) != 6:
    print("Usage: python filter_window_patterns_dynamic.py <fixed_windows.txt> <merged_variants.txt> <indel_threshold.txt> <first_filter_output.txt> <out_prefix>")
    sys.exit(1)

WINDOW_FILE = sys.argv[1]
MERGED_VARIANTS_FILE = sys.argv[2]
INDEL_THRESHOLD_FILE = sys.argv[3]
FIRST_CODE_OUTPUT_FILE = sys.argv[4]
OUT_PREFIX = sys.argv[5]

MIN_FREQ = 0.002
ERROR_RATE = 0.05
POISSON_Z = 2
MERGE_DIST = 1
OVERLAP_FRAC = 0.3

window_CV_list = []
window_CV_list_stepC = []
TOKEN_RE = re.compile(r'\([ID][A-Z]+\)|[ACGTN-]')


def normalize_indel_mark(indel):
    x = indel.strip().upper()
    if not x or x in {'.', '-'}:
        return None
    if x.startswith('I>') or x.startswith('D>'):
        return x[0] + x[2:]
    if x.startswith('I') or x.startswith('D'):
        return x
    return x


def split_multi_values(text):
    if not text:
        return []
    text = text.strip()
    if not text or text in {'.', '-'}:
        return []
    return [x.strip() for x in text.split(',') if x.strip() and x.strip() not in {'.', '-'}]


def load_merged_variants(merged_file):
    pos_variants = defaultdict(set)
    pos_ref = {}
    pos_deletion_first_base = {}

    with open(merged_file, 'r', encoding='utf-8') as f:
        header = None
        for raw in f:
            line = raw.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split('\t')

            if header is None and parts and parts[0].strip().lower() == 'position':
                header = [x.strip() for x in parts]
                continue

            try:
                pos = int(parts[0])
            except (ValueError, IndexError):
                continue

            ref = parts[1].strip().upper() if len(parts) > 1 else '.'
            if ref and ref not in {'.', '-'}:
                pos_ref[pos] = ref
                pos_variants[pos].add(ref)

            if header and 'Variants' in header:
                idx_var = header.index('Variants')
                idx_indel = header.index('Indels') if 'Indels' in header else None
                variants_text = parts[idx_var] if idx_var < len(parts) else '.'
                indels_text = parts[idx_indel] if idx_indel is not None and idx_indel < len(parts) else '.'
                for var in split_multi_values(variants_text):
                    pos_variants[pos].add(var.upper())
                for indel in split_multi_values(indels_text):
                    mark = normalize_indel_mark(indel)
                    if mark:
                        pos_variants[pos].add(mark)
                        if mark.startswith('D') and len(mark) > 1:
                            pos_deletion_first_base[pos] = mark[1]
            else:
                var1 = parts[2].strip() if len(parts) > 2 else '.'
                var2 = parts[3].strip() if len(parts) > 3 else '.'
                indels_text = parts[4].strip() if len(parts) > 4 else '.'
                for var in split_multi_values(var1) + split_multi_values(var2):
                    pos_variants[pos].add(var.upper())
                for indel in split_multi_values(indels_text):
                    mark = normalize_indel_mark(indel)
                    if mark:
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
    if not bases or not positions or len(bases) != len(positions):
        return False

    for pos, base in zip(positions, bases):
        if pos not in pos_variants:
            return False
        allowed = pos_variants[pos]

        if base == '-':
            continue

        if isinstance(base, str) and base.startswith('(') and base.endswith(')'):
            mark = base[1:-1].upper()
            if mark not in allowed:
                return False
            continue

        if str(base).upper() not in allowed:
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
            except (ValueError, IndexError):
                coverage = 0
            try:
                variant_pos = tuple(int(x) for x in parts[6].split(',') if x.strip())
            except (ValueError, IndexError):
                variant_pos = tuple()
            patterns = [p.strip() for p in parts[8].split('; ') if p.strip()]
            windows[wid] = {
                'parts': parts,
                'positions': variant_pos,
                'coverage': coverage,
                'patterns': patterns
            }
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


def ordered_unique(items):
    seen = set()
    out = []
    for item in items:
        if item not in seen:
            seen.add(item)
            out.append(item)
    return out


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


def read_first_code_output_and_calc_n(first_code_output_file):
    window_pattern_counts = []
    try:
        with open(first_code_output_file, 'r', encoding='utf-8') as f:
            for line in f:
                if not line.strip() or line.startswith('#'):
                    continue
                parts = line.strip().split('\t')
                if len(parts) < 8:
                    continue
                try:
                    pattern_count = int(parts[7])
                    window_pattern_counts.append(pattern_count)
                except (ValueError, IndexError):
                    continue
    except Exception:
        return 10

    if not window_pattern_counts:
        return 10

    count_counter = Counter(window_pattern_counts)
    most_common_count, _ = count_counter.most_common(1)[0]
    return most_common_count


def stepB_dynamic_abundance_filtering(stepA_keep, parsed_all, positions, first_code_output_file, window_id=None):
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

    counts = [cnt for toks, cnt, _ in parsed_patterns]
    mean_count = np.mean(counts) if counts else 0.0
    std_count = np.std(counts) if counts else 0.0
    CV = std_count / mean_count if mean_count > 0 else 0.0

    global window_CV_list
    if window_id is None:
        window_id = tuple(positions)
    window_CV_list.append((window_id, CV))

    n = read_first_code_output_and_calc_n(first_code_output_file)
    n = max(1, n)

    theta0 = 0.03
    z = 1.96
    k1 = 0.15
    k2 = 0.05
    theta = theta0 + k1 * (z / math.sqrt(n)) - k2 * CV
    theta = max(0.05, min(0.25, theta))

    parsed_patterns.sort(key=lambda x: x[1], reverse=True)
    max_count = parsed_patterns[0][1]
    threshold_count = max_count * theta

    top_two_patterns = parsed_patterns[:2]
    final_keep = []
    for toks, cnt, orig in parsed_patterns:
        keep = False
        if (toks, cnt, orig) in top_two_patterns:
            keep = True
        elif cnt >= threshold_count:
            keep = True

        if keep:
            final_keep.append(f"{''.join(toks)}:{cnt}")

    return final_keep


def output_window_CV_table(window_CV_list, output_dir, prefix_name):
    cv_output_file = os.path.join(output_dir, f"{prefix_name}_dynamic_window_CV_values.txt")
    with open(cv_output_file, 'w', encoding='utf-8') as f:
        f.write("Window_ID\tCV\n")
        for window_id, cv_value in window_CV_list:
            f.write(f"{window_id}\t{cv_value:.6f}\n")
    return cv_output_file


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

    max_count = max(c['count'] for c in candidate_patterns)
    max_count_combs = [c for c in candidate_patterns if c['count'] == max_count]

    max_diff = max(c['different_count'] for c in candidate_patterns)
    max_diff_combs = [c for c in candidate_patterns if c['different_count'] == max_diff]

    selected_candidates = list(dict.fromkeys(c['pattern'] for c in (max_count_combs + max_diff_combs)))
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


def stepC_cluster_and_consensus(patterns):
    parsed = []
    for p in patterns:
        toks, cnt = parse_pattern_uploaded(p)
        if toks is None:
            toks, cnt = parse_pattern_orig(p)
        if toks is None:
            continue
        parsed.append((toks, int(cnt)))
    parsed.sort(key=lambda x: x[1], reverse=True)

    clusters = []
    for toks, cnt in parsed:
        best_idx = None
        best_dist = None
        for idx, cl in enumerate(clusters):
            dist = hamming(toks, cl['consensus'])
            if dist <= MERGE_DIST:
                if best_idx is None or dist < best_dist or (dist == best_dist and cl['total'] > clusters[best_idx]['total']):
                    best_idx, best_dist = idx, dist
        if best_idx is not None:
            clusters[best_idx]['members'].append((toks, cnt))
            clusters[best_idx]['total'] += cnt
            cons, tot = consensus_of_members(clusters[best_idx]['members'])
            clusters[best_idx]['consensus'] = cons
            clusters[best_idx]['total'] = tot
        else:
            clusters.append({'members': [(toks, cnt)], 'consensus': toks[:], 'total': cnt})
    results = []
    for cl in clusters:
        cons_str = ''.join(cl['consensus'])
        results.append((cons_str, cl['total']))
    return [f"{s}:{c}" for s, c in results]


def output_window_CV_table_stepC(window_CV_list_stepC, output_dir, prefix_name):
    cv_output_file = os.path.join(output_dir, f"{prefix_name}_dynamic_window_CV_values_stepC.txt")
    with open(cv_output_file, 'w', encoding='utf-8') as f:
        f.write("Window_ID\tCV\n")
        for window_id, cv_value in window_CV_list_stepC:
            f.write(f"{window_id}\t{cv_value:.6f}\n")
    return cv_output_file


def stepC_cluster_selective_patterns(b_top_keep, b_plus_keep, parsed_all, coverage, first_code_output_file, window_id=None):
    global window_CV_list_stepC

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
        return sum(1 for t1, t2 in zip(tokens1, tokens2) if t1 == t2) / len(tokens1)

    num_candidates = len(supplemental_patterns)
    if num_candidates == 0:
        clustered_patterns = []
    else:
        similarities = np.zeros((num_candidates, num_candidates))
        for i in range(num_candidates):
            for j in range(i + 1, num_candidates):
                sim = calculate_similarity(supplemental_patterns[i]['tokens'], supplemental_patterns[j]['tokens'])
                similarities[i, j] = sim
                similarities[j, i] = sim

        weights = np.array([p['count'] for p in supplemental_patterns], dtype=float)
        weighted_similarities = similarities * (weights[:, None] + weights[None, :]) / (2 * weights.max())
        similarity_values = weighted_similarities[np.triu_indices(num_candidates, k=1)]
        dynamic_threshold = np.median(similarity_values) + 0.5 * np.std(similarity_values) if len(similarity_values) > 0 else 0.8

        clusters = []
        for candidate in supplemental_patterns:
            best_cluster_idx = None
            best_similarity = 0.0
            for idx, cluster in enumerate(clusters):
                similarity = calculate_similarity(candidate['tokens'], cluster['center'])
                if similarity >= dynamic_threshold and similarity > best_similarity:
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
    for pattern in clustered_patterns + b_top_keep:
        if not isinstance(pattern, str):
            pattern = str(pattern)
        toks, cnt = parse_pattern_uploaded(pattern)
        if toks is not None and cnt is not None:
            base_str = ''.join(toks)
            if base_str in unique_patterns:
                if cnt > unique_patterns[base_str]['count']:
                    unique_patterns[base_str] = {'pattern': pattern, 'count': cnt}
            else:
                unique_patterns[base_str] = {'pattern': pattern, 'count': cnt}

    all_patterns = [item['pattern'] for item in unique_patterns.values()]

    parsed_patterns = []
    for p in all_patterns:
        toks, cnt = parse_pattern_uploaded(p)
        if toks is not None and cnt is not None:
            parsed_patterns.append({
                'tokens': toks,
                'count': cnt,
                'base_str': ''.join(toks),
                'pattern': p
            })

    if not parsed_patterns:
        return [], all_patterns, 0.0

    snv_count = len(parsed_patterns[0]['tokens']) if parsed_patterns else 0

    if snv_count <= 4:
        final_patterns = [item['pattern'] for item in parsed_patterns]
        count_values = [item['count'] for item in parsed_patterns]
        mean_count = np.mean(count_values)
        std_count = np.std(count_values)
        cv = std_count / mean_count if mean_count > 0 else 0.0
        if window_id is None:
            window_id = "unknown"
        window_CV_list_stepC.append((window_id, cv))
        return final_patterns, all_patterns, cv

    count_values = [item['count'] for item in parsed_patterns]
    mean_count = np.mean(count_values)
    std_count = np.std(count_values)
    cv = std_count / mean_count if mean_count > 0 else 0.0

    if window_id is None:
        window_id = "unknown"
    window_CV_list_stepC.append((window_id, cv))

    n = read_first_code_output_and_calc_n(first_code_output_file)
    if n <= 5:
        cv_coefficient = 0.12
    else:
        cv_coefficient = 0.05

    dynamic_merge_thr = min(0.2, cv_coefficient * cv)

    max_count = max(count_values)
    count_threshold = max_count * dynamic_merge_thr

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

    return final_patterns, all_patterns, cv


def ensure_output_parts(parts):
    out = list(parts)
    while len(out) < 11:
        out.append('-' if len(out) == 10 else 'NO')
    return out[:11]


def run_pipeline_lowcount(window_file, merged_variants_file, indel_file, first_code_output_file, out_prefix):
    output_file = f"{out_prefix}_dynamic_filtered_window_analysis.txt"
    outdir = os.path.dirname(out_prefix) or "."
    os.makedirs(outdir, exist_ok=True)
    prefix_name = os.path.basename(out_prefix)

    stepA_output_file = os.path.join(outdir, f"{prefix_name}_dynamic_stepA_initial_filter_results.txt")
    stepB_output_file = os.path.join(outdir, f"{prefix_name}_dynamic_stepB_abundance_filtering.txt")
    stepBplus_output_file = os.path.join(outdir, f"{prefix_name}_dynamic_stepB_plus_diversity_results.txt")
    stepC_output_file = os.path.join(outdir, f"{prefix_name}_dynamic_stepC_clustering_results.txt")
    stepC_union_output_file = os.path.join(outdir, f"{prefix_name}_dynamic_stepC_union_results.txt")
    stepC_cv_output_file = os.path.join(outdir, f"{prefix_name}_dynamic_stepC_CV_results.txt")

    with open(stepC_cv_output_file, "w", encoding='utf-8') as fcv:
        fcv.write("Window_ID\tCV\n")

    header = ("Window number\tStart position\tEnd position\tCoverage reads count\t"
              "Total reads in the window\tCoverage variant count\tVariant site list\t"
              "Variant combination count\tCombination and count\tRescued\tRescue level\n")

    for f in [stepA_output_file, stepB_output_file, stepBplus_output_file, stepC_output_file, stepC_union_output_file]:
        with open(f, "w", encoding='utf-8') as fh:
            fh.write(header)

    indel_thr = load_indel_threshold(indel_file)
    pos_variants, pos_ref, pos_deletion_first_base = load_merged_variants(merged_variants_file)
    windows = load_window_file(window_file)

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
        parts_list = ensure_output_parts(info["parts"])
        parts_list[7] = str(len(a_keep))
        parts_list[8] = '; '.join(a_keep) if a_keep else ' '
        with open(stepA_output_file, "a", encoding='utf-8') as fa:
            fa.write("\t".join(parts_list) + "\n")

        b_strict_keep = stepB_dynamic_abundance_filtering(a_keep, parsed_all, positions, first_code_output_file, window_id=wid)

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

        parts_list = ensure_output_parts(info["parts"])
        parts_list[7] = str(len(b_keep))
        parts_list[8] = '; '.join(b_keep) if b_keep else ' '
        with open(stepB_output_file, "a", encoding='utf-8') as fb:
            fb.write("\t".join(parts_list) + "\n")

        b_top_keep = b_keep.copy()
        b_top_keep_dict[wid] = b_top_keep

        b_plus_keep = stepB_plus_diversity(b_top_keep.copy(), parsed_all, positions)
        b_plus_keep_dict[wid] = b_plus_keep

        b_union_keep = list(dict.fromkeys(b_keep + b_plus_keep))
        parts_list = ensure_output_parts(info["parts"])
        parts_list[7] = str(len(b_union_keep))
        parts_list[8] = '; '.join(b_union_keep) if b_union_keep else ' '
        with open(stepBplus_output_file, "a", encoding='utf-8') as fbp:
            fbp.write("\t".join(parts_list) + "\n")

        c_keep, c_union_patterns, cv_value = stepC_cluster_selective_patterns(b_top_keep, b_plus_keep, parsed_all, coverage, first_code_output_file, window_id=wid)
        final_candidates[wid] = c_keep
        c_union_dict[wid] = c_union_patterns

        parts_list = ensure_output_parts(info["parts"])
        parts_list[7] = str(len(c_keep))
        parts_list[8] = '; '.join(c_keep) if c_keep else ' '
        with open(stepC_output_file, "a", encoding='utf-8') as fc:
            fc.write("\t".join(parts_list) + "\n")

        parts_list = ensure_output_parts(info["parts"])
        parts_list[7] = str(len(c_union_patterns))
        parts_list[8] = '; '.join(c_union_patterns) if c_union_patterns else ' '
        with open(stepC_union_output_file, "a", encoding='utf-8') as fcu:
            fcu.write("\t".join(parts_list) + "\n")

        with open(stepC_cv_output_file, "a", encoding='utf-8') as fcv:
            fcv.write(f"{wid}\t{cv_value:.6f}\n")

        stats.append((wid, len(orig_patterns), len(a_keep), len(b_keep), len(b_plus_keep), len(c_keep)))

    with open(output_file, 'w', encoding='utf-8') as outf:
        outf.write(header)
        for wid, info in windows.items():
            parts = ensure_output_parts(info['parts'])
            pats = final_candidates.get(wid, [])
            parts[7] = str(len(pats))
            parts[8] = '; '.join(pats) if pats else ' '
            outf.write('\t'.join(parts) + '\n')

    rpt = f"{out_prefix}_dynamic_step_stats.csv"
    with open(rpt, 'w', encoding='utf-8', newline='') as cf:
        w = csv.writer(cf)
        w.writerow(['window', 'raw_patterns', 'A_keep', 'B_keep', 'B_plus_diversity', 'C_keep_after_supplement'])
        for row in stats:
            w.writerow(row)

    output_window_CV_table(window_CV_list, outdir, prefix_name)
    output_window_CV_table_stepC(window_CV_list_stepC, outdir, prefix_name)

    print(f"[*] Dynamic window pattern filtering completed ({len(windows)} windows) -> {output_file}")


if __name__ == "__main__":
    outdir = os.path.dirname(OUT_PREFIX) or "."
    os.makedirs(outdir, exist_ok=True)
    prefix_name = os.path.basename(OUT_PREFIX)
    log_path = os.path.join(outdir, f"{prefix_name}_dynamic_filter_log_{datetime.datetime.now().strftime('%Y%m%d_%H%M%S')}.txt")

    class Tee:
        def __init__(self, *files):
            self.files = files

        def write(self, obj):
            for f in self.files:
                f.write(obj)
                f.flush()

        def flush(self):
            for f in self.files:
                f.flush()

    log_file = open(log_path, "w", encoding="utf-8")
    original_stdout = sys.stdout
    sys.stdout = Tee(sys.stdout, log_file)

    for label, path in [
        ("fixed_windows", WINDOW_FILE),
        ("merged_variants", MERGED_VARIANTS_FILE),
        ("indel_threshold", INDEL_THRESHOLD_FILE),
        ("first_filter_output", FIRST_CODE_OUTPUT_FILE)
    ]:
        if not os.path.isfile(path):
            print(f"[{label}] File not found: {path}")

    try:
        run_pipeline_lowcount(WINDOW_FILE, MERGED_VARIANTS_FILE, INDEL_THRESHOLD_FILE, FIRST_CODE_OUTPUT_FILE, OUT_PREFIX)
    except Exception:
        import traceback
        print("Error occurred during execution:")
        traceback.print_exc()
        raise
    finally:
        sys.stdout.flush()
        sys.stdout = original_stdout
        log_file.close()