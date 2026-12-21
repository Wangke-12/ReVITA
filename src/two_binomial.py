#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import sys
import concurrent.futures
import multiprocessing as mp

import numpy as np
import pandas as pd
from Bio import SeqIO
from scipy import stats


try:
    mp.set_start_method("fork")
except RuntimeError:
    # The multiprocessing context may already have been initialized.
    pass


if len(sys.argv) != 10:
    raise SystemExit(
        "Usage: python two_binomial.py "
        "<error_rate> <significance_threshold> <acgt_file> "
        "<snv_output> <snv_detail_output> <threads> "
        "<start_position> <end_position> <reference_fasta>"
    )

error = float(sys.argv[1])
threshold = float(sys.argv[2])
file_acgt = sys.argv[3]
file_snv = sys.argv[4]
file_snv_detail = sys.argv[5]
thread = max(1, int(sys.argv[6]))
s_pos = int(sys.argv[7])
e_pos = int(sys.argv[8])
file_ref = sys.argv[9]

ref_seq = str(SeqIO.read(file_ref, "fasta").seq).upper()

df = pd.read_csv(file_acgt, sep="\t", usecols=[
    "pos", "reads_all", "deletions", "A", "C", "G", "T"
])

mat = df[["pos", "reads_all", "deletions", "A", "C", "G", "T"]].to_numpy()
del df

position_mask = (mat[:, 0] >= s_pos) & (mat[:, 0] <= e_pos)
mat = mat[position_mask]
pos_length = len(mat)

if pos_length > 0:
    n_values = mat[:, 1].astype(np.int64)
    x_values = np.max(mat[:, 2:], axis=1).astype(np.int64)

    p_values = np.ones(pos_length, dtype=float)
    valid_depth = n_values >= 1

    if np.any(valid_depth):
        p_values[valid_depth] = stats.binom.cdf(x_values[valid_depth],n_values[valid_depth],1 - error)

    normal_sites = np.flatnonzero(p_values >= threshold)
else:
    n_values = np.empty(0, dtype=np.int64)
    p_values = np.empty(0, dtype=float)
    normal_sites = np.empty(0, dtype=np.int64)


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

if total and np.sum(total) > 0:
    tol = np.asarray(total, dtype=float) / np.sum(total)
    beta_second = np.sum(np.asarray(weight_second) * tol)

    if weight_third:
        tol_subset = tol[third_total_indices]
        beta_third = np.sum(np.asarray(weight_third) * tol_subset)
    else:
        beta_third = beta_second / 10
else:
    beta_second = error / 3
    beta_third = beta_second / 10

def second_binomial(i):
    pos = int(mat[i, 0])
    ref_base = ref_seq[pos - 1]

    bases = ("A", "C", "G", "T")
    counts = mat[i, 3:].astype(int)
    base_counts = dict(zip(bases, counts))

    sorted_indices = np.argsort(-counts)
    sorted_bases = [bases[idx] for idx in sorted_indices]

    n_value = int(np.sum(counts))
    total_reads = int(mat[i, 1])

    if n_value < 1:
        return False, ref_base, [], [], False

    ref_count = base_counts.get(ref_base, 0)
    ref_not_dominant = sorted_bases[0] != ref_base

    variants = []
    variant_freqs = []

    if ref_not_dominant:
        higher_than_ref = [
            (base, base_counts[base])
            for base in sorted_bases
            if base != ref_base and base_counts[base] > ref_count and base_counts[base] > 0
        ]

        if not higher_than_ref:
            return False, ref_base, [], [], True

        first_candidate_count = higher_than_ref[0][1]

        for rank, (candidate_base, candidate_count) in enumerate(higher_than_ref):
            if rank == 0:
                p_candidate = stats.binomtest(candidate_count,n=n_value,p=beta_second,alternative="greater").pvalue
                significant = p_candidate < threshold / 2
            else:
                p_candidate = stats.binomtest(candidate_count,n=n_value,p=beta_third,alternative="greater").pvalue

                ratio_to_first = (candidate_count / first_candidate_count if first_candidate_count > 0 else 0)
                ratio_to_total = (candidate_count / n_value if n_value > 0 else 0)

                abundance_condition = (
                    (ratio_to_first > 0.07 and ratio_to_total > 0.050)
                    or (ratio_to_first > 0.25 and ratio_to_total > 0.025)
                    or (ratio_to_first > 0.30 and ratio_to_total > 0.020)
                )
                significant = (
                    p_candidate < threshold / 20
                    and abundance_condition
                )

            if significant:
                variants.append(candidate_base)
                variant_freqs.append(candidate_count / total_reads if total_reads > 0 else 0)

        return bool(variants), ref_base, variants, variant_freqs, True

    second_base = sorted_bases[1]
    second_count = base_counts[second_base]

    if second_count <= 0:
        return False, ref_base, [], [], False

    p_second = stats.binomtest( second_count,n=n_value, p=beta_second,alternative="greater").pvalue

    if p_second >= threshold / 2:
        return False, ref_base, [], [], False

    variants.append(second_base)
    variant_freqs.append(second_count / total_reads if total_reads > 0 else 0)

    third_base = sorted_bases[2]
    third_count = base_counts[third_base]

    if third_count > 0:
        p_third = stats.binomtest(third_count,n=n_value,p=beta_third,alternative="greater").pvalue

        ratio_three_to_two = (third_count / second_count if second_count > 0 else 0)
        ratio_three_to_total = (third_count / n_value if n_value > 0 else 0)

        abundance_condition = (
            (ratio_three_to_two > 0.07 and ratio_three_to_total > 0.050)
            or (ratio_three_to_two > 0.25 and ratio_three_to_total > 0.025)
            or (ratio_three_to_two > 0.30 and ratio_three_to_total > 0.020)
        )

        if p_third < threshold / 20 and abundance_condition:
            variants.append(third_base)
            variant_freqs.append(third_count / total_reads if total_reads > 0 else 0)

    return True, ref_base, variants, variant_freqs, False

snv_count = 0
ref_not_dominant_count = 0

detail_header = ("Position\tRef\tVariants\tVariant_Frequencies\tRef_Not_Dominant\n")

with open(file_snv, "w", encoding="utf-8") as f_simple, \
        open(file_snv_detail, "w", encoding="utf-8") as f_detail:

    f_detail.write(detail_header)

    if pos_length > 0:
        chunksize = max(1, (pos_length + thread * 8 - 1) // (thread * 8))

        with concurrent.futures.ProcessPoolExecutor(max_workers=thread) as executor:
            results = executor.map(second_binomial,range(pos_length),chunksize=chunksize)

            for i, result in enumerate(results):
                is_snv, ref_base, variants, variant_freqs, ref_not_dominant = result

                if not is_snv:
                    continue

                pos = int(mat[i, 0])
                snv_count += 1

                if ref_not_dominant:
                    ref_not_dominant_count += 1

                f_simple.write(f"{pos}\t")

                variants_str = ",".join(variants)
                freqs_str = ",".join(f"{x:.6f}" for x in variant_freqs)
                ref_not_dominant_str = "1" if ref_not_dominant else "0"

                f_detail.write(f"{pos}\t{ref_base}\t{variants_str}\t"f"{freqs_str}\t{ref_not_dominant_str}\n")

    f_simple.write("\n")

if snv_count == 0:
    print("No SNV sites detected.\nexit")

    with open(file_snv, "w", encoding="utf-8") as f_simple:
        f_simple.write("Zero SNV sites indicate one haplotype\nexit\n")

    with open(file_snv_detail, "w", encoding="utf-8") as f_detail:
        f_detail.write("No SNV sites detected.\nexit\n")

    raise SystemExit(0)

print(
    f"[*] Two-stage binomial SNV detection completed: "
    f"{snv_count} SNV sites "
    f"({ref_not_dominant_count} ref-not-dominant) -> "
    f"{file_snv}, {file_snv_detail}"
)
