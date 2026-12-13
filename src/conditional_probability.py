import os
import sys
import concurrent.futures
import multiprocessing as mp
import numpy as np
import pysam

mp.set_start_method("fork")

file_in = sys.argv[1]
file_snv = sys.argv[2]
cond_pro = float(sys.argv[3])
smallest_snv = int(sys.argv[4])
gap = int(sys.argv[5])
fre_most_base = float(sys.argv[6])
thread = int(sys.argv[7])
only_snv = sys.argv[8]
file_acgt = sys.argv[9]

file_snv_detail = file_snv.replace("_snv.txt", "_snv_detail.txt")


def load_snv_file(file_snv):
    snv_sites = []
    with open(file_snv, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith("Zero") or line.startswith("A small"):
                continue
            for item in line.split():
                try:
                    snv_sites.append(int(item))
                except ValueError:
                    continue
    return snv_sites


def load_snv_detail(file_snv_detail):
    detail_info = {}
    ref_not_dominant_sites = set()

    if not os.path.exists(file_snv_detail):
        raise FileNotFoundError(f"SNV detail file not found: {file_snv_detail}")

    with open(file_snv_detail, 'r') as f:
        lines = f.readlines()

    if not lines:
        raise ValueError(f"SNV detail file is empty: {file_snv_detail}")

    header = lines[0].strip().split('\t')
    required_columns = ['Position', 'Ref', 'Variants']

    for col in required_columns:
        if col not in header:
            raise ValueError(f"Required column '{col}' not found in {file_snv_detail}")

    pos_idx = header.index('Position')
    ref_idx = header.index('Ref')
    variants_idx = header.index('Variants')
    ref_not_dom_idx = header.index('Ref_Not_Dominant') if 'Ref_Not_Dominant' in header else None

    for line in lines[1:]:
        line = line.strip()
        if not line or line.startswith("No SNV") or line.startswith("A small"):
            continue

        parts = line.split('\t')
        if len(parts) <= max(pos_idx, ref_idx, variants_idx):
            continue

        try:
            pos = int(parts[pos_idx])
        except ValueError:
            continue

        ref_base = parts[ref_idx].upper()
        variants_text = parts[variants_idx].strip()

        if variants_text in ['', '.']:
            variants = []
        else:
            variants = [base.strip().upper() for base in variants_text.split(',') if base.strip()]

        detail_info[pos] = {'ref': ref_base, 'variants': variants}

        if ref_not_dom_idx is not None and len(parts) > ref_not_dom_idx:
            if parts[ref_not_dom_idx].strip() == '1':
                ref_not_dominant_sites.add(pos)

    return detail_info, ref_not_dominant_sites, lines[0]


snv_sites_list = load_snv_file(file_snv)
detail_info, ref_not_dominant_sites, detail_header = load_snv_detail(file_snv_detail)

if len(snv_sites_list) == 0:
    print("No SNV sites detected.\nexit")
    exit()

missing_detail = [pos for pos in snv_sites_list if pos not in detail_info]
if missing_detail:
    raise ValueError(f"{len(missing_detail)} SNV sites are missing from detail file. Example: {missing_detail[:10]}")

snv_sites = np.array([pos - 1 for pos in snv_sites_list])
ref_bases = np.array([detail_info[pos]['ref'] for pos in snv_sites_list])
variant_bases = [detail_info[pos]['variants'] for pos in snv_sites_list]

bamfile = pysam.AlignmentFile(file_in)
ref_name = bamfile.references[0]
ref_length = bamfile.get_reference_length(ref_name)

depth_file = file_acgt.replace(".txt", "_depth.txt")
try:
    with open(depth_file, 'r') as f:
        for line in f:
            if line.startswith("Sequencing_depth:"):
                depth = int(line.split(":")[1].strip())
                v_min = round(float(depth) * 0.002)
                break
        else:
            v_min = 10
except FileNotFoundError:
    v_min = 10

v_min = max(v_min, 1)
num_read_1 = v_min
num_read_2 = max(v_min * 0.5, 1)


def error_rate(qual):
    return 10 ** (-qual / 10)


def call_seq_mat(para):
    aligned_pairs, aligned_seq, seq_name, map_qual, ref_length, snv_sites = para
    align_index = np.array(aligned_pairs)

    if len(align_index) == 0:
        return seq_name, 0, np.array(['-'] * len(snv_sites)), 0

    align_seq = np.array(list(aligned_seq))
    read_seq = np.array(['-'] * ref_length)
    read_seq[list(align_index[:, 1])] = align_seq[list(align_index[:, 0])]
    map_acc = 1 - error_rate(map_qual)
    snv_seq = read_seq[snv_sites]
    flag = 1 if not (snv_seq == '-').all() else 0

    return seq_name, map_acc, snv_seq, flag


query_list = [
    (r.get_aligned_pairs(matches_only=True), r.query_sequence, r.query_name, r.mapping_quality, ref_length, snv_sites)
    for r in bamfile.fetch() if r.query_sequence is not None
]

with concurrent.futures.ProcessPoolExecutor(thread) as executor:
    res = list(executor.map(call_seq_mat, query_list))

bamfile.close()

Map_acc = {}
Reads_all = []
seq_mat = []

for r in res:
    if r[-1]:
        Reads_all.append(r[0])
        seq_mat.append(r[2])
        Map_acc[r[0]] = r[1]

seq_mat = np.array(seq_mat)
num_snv = len(snv_sites)
num_reads = len(Reads_all)

if num_reads == 0:
    print("No reads cover candidate SNV sites.\nexit")
    exit()


def count_acgt(column):
    return [np.count_nonzero(column == base) for base in ['A', 'C', 'G', 'T']]


query_list = [seq_mat[:, i] for i in range(num_snv)]

with concurrent.futures.ProcessPoolExecutor(thread) as executor:
    res = list(executor.map(count_acgt, query_list))

Coun = np.array(res)

site_total = np.sum(Coun, axis=1)
major_frequency = np.zeros(num_snv, dtype=float)

valid_depth = site_total > 0
major_frequency[valid_depth] = np.max(Coun[valid_depth], axis=1) / site_total[valid_depth]

to_be_verified_sites = np.array([i for i in range(num_snv)])
to_be_verified_sites = to_be_verified_sites[major_frequency >= fre_most_base]

seq_variant_flag = np.zeros((num_reads, num_snv), dtype=bool)
seq_ref_flag = np.zeros((num_reads, num_snv), dtype=bool)

for site_id in range(num_snv):
    ref_base = ref_bases[site_id]
    variants = variant_bases[site_id]

    seq_ref_flag[:, site_id] = seq_mat[:, site_id] == ref_base

    if len(variants) > 0:
        flag = np.zeros(num_reads, dtype=bool)
        for base in variants:
            flag = np.logical_or(flag, seq_mat[:, site_id] == base)
        seq_variant_flag[:, site_id] = flag

substitution_rate = {}

for site_id in to_be_verified_sites:
    num_variant = np.count_nonzero(seq_variant_flag[:, site_id])
    num_ref = np.count_nonzero(seq_ref_flag[:, site_id])
    denominator = num_variant + num_ref

    if denominator > 0:
        substitution_rate[site_id] = num_variant / denominator
    else:
        substitution_rate[site_id] = 0


def cond_pro_1_order(c_site, g_site, svf=seq_variant_flag, srf=seq_ref_flag, v_min=num_read_1):
    current_variant_flag = svf[:, c_site]
    current_ref_flag = srf[:, c_site]
    given_flag = svf[:, g_site]

    num_variant = np.count_nonzero(current_variant_flag[given_flag])
    num_ref = np.count_nonzero(current_ref_flag[given_flag])
    denominator = num_variant + num_ref

    if denominator > v_min:
        return num_variant / (denominator + 1e-16)

    return 0


def cond_pro_extend(c_site, g_site, current_given_flag, svf=seq_variant_flag, srf=seq_ref_flag):
    current_variant_flag = svf[:, c_site]
    current_ref_flag = srf[:, c_site]

    given_flag = np.logical_and(svf[:, g_site], current_given_flag)

    num_variant = np.count_nonzero(current_variant_flag[given_flag])
    num_ref = np.count_nonzero(current_ref_flag[given_flag])
    denominator = num_variant + num_ref
    pro = num_variant / (denominator + 1e-16)

    return pro, given_flag, denominator


def verify_snv_site(site_id, to_be_verified_sites=to_be_verified_sites, hd=gap, v_min_2=num_read_2):
    current_pro = substitution_rate.get(site_id, 0)

    if current_pro >= cond_pro:
        return current_pro

    temp_flag = to_be_verified_sites != site_id
    given_sites = to_be_verified_sites[temp_flag]

    if len(given_sites) == 0:
        return current_pro

    con_pro_values = [cond_pro_1_order(site_id, given_site) for given_site in given_sites]
    con_pro_values = np.array(con_pro_values)
    index_sort = np.argsort(-con_pro_values)

    current_given_flag = np.ones(num_reads, dtype=bool)

    for k in index_sort:
        given_site = given_sites[k]

        if abs(snv_sites[given_site] - snv_sites[site_id]) < hd:
            continue

        new_pro, new_given_flag, new_v = cond_pro_extend(site_id, given_site, current_given_flag)

        if new_pro > current_pro and new_v >= v_min_2:
            current_pro = new_pro
            current_given_flag = new_given_flag

            if current_pro >= cond_pro:
                break
        else:
            break

    return current_pro


query_list = [i for i in to_be_verified_sites]

with concurrent.futures.ProcessPoolExecutor(thread) as executor:
    snv_max_pro = list(executor.map(verify_snv_site, query_list))

snv_max_pro = np.array(snv_max_pro)

fake_snv_sites = to_be_verified_sites[snv_max_pro < cond_pro]
fake_snv_set = set(fake_snv_sites.tolist())
final_snv = [i for i in range(num_snv) if i not in fake_snv_set]

final_positions = [snv_sites_list[i] for i in final_snv]
final_position_set = set(final_positions)
final_ref_not_dominant = sorted(ref_not_dominant_sites.intersection(final_position_set))

with open(file_snv, 'w') as f:
    for pos in final_positions:
        f.write(str(pos) + '\t')

    if final_ref_not_dominant:
        f.write("\n#Ref_Not_Dominant:" + ",".join(map(str, final_ref_not_dominant)))

    if len(final_snv) < smallest_snv:
        print("No enough SNV sites.\nexit")
        f.write("\nA small number of SNV sites indicates one haplotype\nexit")

        with open(file_snv_detail, 'w') as f_detail:
            f_detail.write("No enough SNV sites.\nexit")

        exit()

with open(file_snv_detail, 'r') as f:
    detail_lines = f.readlines()

filtered_details = []

if detail_lines and detail_lines[0].startswith("Position"):
    filtered_details.append(detail_lines[0])

for line in detail_lines[1:]:
    if line.startswith("No SNV") or line.startswith("A small"):
        continue

    parts = line.strip().split('\t')
    if len(parts) < 1:
        continue

    try:
        pos = int(parts[0])
    except ValueError:
        continue

    if pos in final_position_set:
        filtered_details.append(line)

with open(file_snv_detail, 'w') as f_detail:
    if len(filtered_details) > 1:
        f_detail.writelines(filtered_details)
    else:
        f_detail.write("No SNV sites remaining after conditional probability filtering.\n")

print(f"[*] Conditional probability filtering completed: {num_snv} candidates -> {len(final_snv)} final SNVs.")

if only_snv != '0':
    exit()
