import sys
import concurrent.futures
import multiprocessing as mp
import numpy as np
import pandas as pd
from Bio import SeqIO
from scipy import stats

mp.set_start_method("fork")

error = float(sys.argv[1])
threshold = float(sys.argv[2])
file_acgt = sys.argv[3]
file_snv = sys.argv[4]
file_snv_detail = sys.argv[5]
thread = int(sys.argv[6])
s_pos = int(sys.argv[7])
e_pos = int(sys.argv[8])
file_ref = sys.argv[9]

ref_seq = str(SeqIO.read(file_ref, "fasta").seq)
df = pd.read_csv(file_acgt, sep='\t')
attributes = ['pos', 'reads_all', 'deletions', 'A', 'C', 'G', 'T']
mat = df[attributes].values
flag = np.logical_and(mat[:, 0] >= s_pos, mat[:, 0] <= e_pos)
mat = mat[flag, :]
pos_length = len(mat)
query_list = list(range(pos_length))


def first_binomial(i, mat=mat, error=error):
    x_value = max(mat[i, 2:])
    n_value = int(mat[i, 1])
    if n_value < 1:
        return 1.0
    return stats.binomtest(int(x_value), n=n_value, p=1 - error, alternative='less').pvalue


with concurrent.futures.ProcessPoolExecutor(thread) as executor:
    p_values = list(executor.map(first_binomial, query_list))

normal_sites = [i for i in range(pos_length) if p_values[i] >= threshold]

total = []
weight_second = []
weight_third = []
third_total_indices = []

for site in normal_sites:
    acgt_total = np.sum(mat[site, 3:])
    if acgt_total == 0:
        continue
    temp = mat[site, 3:] / acgt_total
    temp = temp[np.argsort(-temp)]
    current_index = len(total)
    total.append(mat[site, 1])
    weight_second.append(temp[1])
    if temp[2] > 0:
        weight_third.append(temp[2])
        third_total_indices.append(current_index)

if len(total) > 0 and np.sum(total) > 0:
    tol = np.array(total) / np.sum(total)
    beta_second = np.sum(np.array(weight_second) * tol)
    if len(weight_third) > 0:
        tol_subset = np.array([tol[i] for i in third_total_indices])
        beta_third = np.sum(np.array(weight_third) * tol_subset)
    else:
        beta_third = beta_second / 10
else:
    beta_second = error / 3
    beta_third = beta_second / 10


def second_binomial(i, mat=mat, beta_second=beta_second, beta_third=beta_third, threshold=threshold, ref_seq=ref_seq):
    pos = int(mat[i, 0])
    ref_base = ref_seq[pos - 1].upper()
    bases = ['A', 'C', 'G', 'T']
    counts = mat[i, 3:].astype(int)
    base_counts = dict(zip(bases, counts))
    sorted_indices = np.argsort(-counts)
    sorted_bases = [bases[idx] for idx in sorted_indices]
    n_value = int(np.sum(counts))
    total_reads = int(mat[i, 1])

    if n_value < 1:
        return False, ref_base, [], [], [], [], total_reads, False

    ref_count = base_counts.get(ref_base, 0)
    ref_not_dominant = sorted_bases[0] != ref_base

    variants = []
    variant_counts = []
    variant_freqs = []
    variant_pvalues = []

    if ref_not_dominant:
        higher_than_ref = [
            (base, base_counts[base])
            for base in sorted_bases
            if base != ref_base and base_counts[base] > ref_count and base_counts[base] > 0
        ]

        if len(higher_than_ref) == 0:
            return False, ref_base, [], [], [], [], total_reads, True

        first_candidate_count = higher_than_ref[0][1]

        for rank, (candidate_base, candidate_count) in enumerate(higher_than_ref):
            if rank == 0:
                p_candidate = stats.binomtest(candidate_count, n=n_value, p=beta_second, alternative='greater').pvalue
                significant = p_candidate < threshold / 2
            else:
                p_candidate = stats.binomtest(candidate_count, n=n_value, p=beta_third, alternative='greater').pvalue
                ratio_to_first = candidate_count / first_candidate_count if first_candidate_count > 0 else 0
                ratio_to_total = candidate_count / n_value if n_value > 0 else 0
                abundance_condition = (
                    (ratio_to_first > 0.07 and ratio_to_total > 0.050)
                    or (ratio_to_first > 0.25 and ratio_to_total > 0.025)
                    or (ratio_to_first > 0.30 and ratio_to_total > 0.020)
                )
                significant = p_candidate < threshold / 20 and abundance_condition

            if significant:
                variants.append(candidate_base)
                variant_counts.append(candidate_count)
                variant_freqs.append(candidate_count / total_reads if total_reads > 0 else 0)
                variant_pvalues.append(p_candidate)

        is_snv = len(variants) > 0
        return is_snv, ref_base, variants, variant_counts, variant_freqs, variant_pvalues, total_reads, True

    second_base = sorted_bases[1]
    second_count = base_counts[second_base]

    if second_count <= 0:
        return False, ref_base, [], [], [], [], total_reads, False

    p_second = stats.binomtest(second_count, n=n_value, p=beta_second, alternative='greater').pvalue

    if p_second >= threshold / 2:
        return False, ref_base, [], [], [], [], total_reads, False

    variants.append(second_base)
    variant_counts.append(second_count)
    variant_freqs.append(second_count / total_reads if total_reads > 0 else 0)
    variant_pvalues.append(p_second)

    third_base = sorted_bases[2]
    third_count = base_counts[third_base]

    if third_count > 0:
        p_third = stats.binomtest(third_count, n=n_value, p=beta_third, alternative='greater').pvalue
        ratio_three_to_two = third_count / second_count if second_count > 0 else 0
        ratio_three_to_total = third_count / n_value if n_value > 0 else 0
        abundance_condition = (
            (ratio_three_to_two > 0.07 and ratio_three_to_total > 0.050)
            or (ratio_three_to_two > 0.25 and ratio_three_to_total > 0.025)
            or (ratio_three_to_two > 0.30 and ratio_three_to_total > 0.020)
        )

        if p_third < threshold / 20 and abundance_condition:
            variants.append(third_base)
            variant_counts.append(third_count)
            variant_freqs.append(third_count / total_reads if total_reads > 0 else 0)
            variant_pvalues.append(p_third)

    return True, ref_base, variants, variant_counts, variant_freqs, variant_pvalues, total_reads, False


with concurrent.futures.ProcessPoolExecutor(thread) as executor:
    snv_results = list(executor.map(second_binomial, query_list))

SNV_final = []
ref_not_dominant_sites = set()

with open(file_snv, 'w') as f_simple, open(file_snv_detail, 'w') as f_detail:
    f_detail.write("Position\tRef\tVariants\tVariant_Counts\tVariant_Frequencies\tVariant_Pvalues\tRef_Not_Dominant\n")

    for i, result in enumerate(snv_results):
        is_snv, ref_base, variants, variant_counts, variant_freqs, variant_pvalues, total_reads, ref_not_dominant = result
        if not is_snv:
            continue

        pos = int(mat[i, 0])
        SNV_final.append(pos)

        if ref_not_dominant:
            ref_not_dominant_sites.add(pos)

        f_simple.write(f"{pos}\t")

        variants_str = ",".join(variants)
        counts_str = ",".join(str(x) for x in variant_counts)
        freqs_str = ",".join(f"{x:.6f}" for x in variant_freqs)
        pvalues_str = ",".join(f"{x:.4e}" for x in variant_pvalues)
        ref_not_dominant_str = "1" if ref_not_dominant else "0"

        f_detail.write(f"{pos}\t{ref_base}\t{variants_str}\t{counts_str}\t{freqs_str}\t{pvalues_str}\t{ref_not_dominant_str}\n")

    if ref_not_dominant_sites:
        f_simple.write("\n#Ref_Not_Dominant:" + ",".join(map(str, sorted(ref_not_dominant_sites))))

if not SNV_final:
    print("No SNV sites detected.\nexit")
    with open(file_snv, 'w') as f_simple:
        f_simple.write("\nZero SNV sites indicate one haplotype\nexit")
    with open(file_snv_detail, 'w') as f_detail:
        f_detail.write("No SNV sites detected.\nexit")
    exit()

print(
    f"[*] Two-stage binomial SNV detection completed: "
    f"{len(SNV_final)} SNV sites ({len(ref_not_dominant_sites)} ref-not-dominant) -> "
    f"{file_snv}, {file_snv_detail}"
)