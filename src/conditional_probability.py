#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import sys
import multiprocessing as mp
import concurrent.futures

import numpy as np
import pysam


if len(sys.argv) != 10:
    raise SystemExit(
        "Usage: python conditional_probability.py "
        "<input.bam> <snv.txt> <conditional_probability> "
        "<minimum_snv> <gap> <dominant_frequency> "
        "<threads> <only_snv> <acgt.txt>"
    )

file_in = sys.argv[1]
file_snv = sys.argv[2]
cond_pro = float(sys.argv[3])
smallest_snv = int(sys.argv[4])
gap = int(sys.argv[5])
fre_most_base = float(sys.argv[6])
thread = max(1, int(sys.argv[7]))
only_snv = sys.argv[8]
file_acgt = sys.argv[9]

file_snv_detail = file_snv.replace("_snv.txt", "_snv_detail.txt")
if file_snv_detail == file_snv:
    raise ValueError(
        "The SNV input filename must end with '_snv.txt' so its detail "
        "file can be located."
    )


def load_snv_file(path):
    sites = []
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if (
                not line
                or line.startswith("#")
                or line.startswith("Zero")
                or line.startswith("A small")
            ):
                continue

            for item in line.split():
                try:
                    sites.append(int(item))
                except ValueError:
                    continue
    return sites


def load_snv_detail(path):
    detail_info = {}
    ref_not_dominant_sites = set()

    if not os.path.exists(path):
        raise FileNotFoundError(f"SNV detail file not found: {path}")

    with open(path, "r", encoding="utf-8") as handle:
        header_line = handle.readline()

        if not header_line:
            raise ValueError(f"SNV detail file is empty: {path}")

        header = header_line.rstrip("\r\n").split("\t")
        required_columns = ("Position", "Ref", "Variants")

        for column in required_columns:
            if column not in header:
                raise ValueError(f"Required column '{column}' not found in {path}")

        pos_idx = header.index("Position")
        ref_idx = header.index("Ref")
        variants_idx = header.index("Variants")
        ref_not_dom_idx = header.index("Ref_Not_Dominant") if "Ref_Not_Dominant" in header else None

        max_required_idx = max(pos_idx, ref_idx, variants_idx)

        for line in handle:
            line = line.strip()
            if not line or line.startswith("No SNV") or line.startswith("A small"):
                continue

            parts = line.split("\t")
            if len(parts) <= max_required_idx:
                continue

            try:
                pos = int(parts[pos_idx])
            except ValueError:
                continue

            ref_base = parts[ref_idx].strip().upper()
            variants_text = parts[variants_idx].strip()

            if variants_text in ("", "."):
                variants = []
            else:
                variants = [base.strip().upper() for base in variants_text.split(",") if base.strip()]

            detail_info[pos] = {"ref": ref_base, "variants": variants}

            if ref_not_dom_idx is not None and len(parts) > ref_not_dom_idx and parts[ref_not_dom_idx].strip() == "1":
                ref_not_dominant_sites.add(pos)

    return detail_info, ref_not_dominant_sites


snv_sites_list = load_snv_file(file_snv)
detail_info, ref_not_dominant_sites = load_snv_detail(file_snv_detail)

if not snv_sites_list:
    print("[!] No candidate SNV sites; conditional-probability filtering skipped.")
    raise SystemExit(0)

missing_detail = [pos for pos in snv_sites_list if pos not in detail_info]
if missing_detail:
    raise ValueError(f"{len(missing_detail)} SNV sites are missing from the detail file. Examples: {missing_detail[:10]}")

snv_sites = np.asarray([pos - 1 for pos in snv_sites_list], dtype=np.int64)
ref_bases = np.asarray([detail_info[pos]["ref"] for pos in snv_sites_list], dtype="U1")
variant_bases = [detail_info[pos]["variants"] for pos in snv_sites_list]

if np.any(snv_sites < 0):
    raise ValueError("SNV positions must be 1-based positive coordinates.")

if file_acgt.endswith(".txt"):
    depth_file = file_acgt[:-4] + "_depth.txt"
else:
    depth_file = file_acgt + "_depth.txt"

try:
    depth = None
    with open(depth_file, "r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("Sequencing_depth:"):
                depth = int(line.split(":", 1)[1].strip())
                break

    if depth is None:
        v_min = 10
    else:
        v_min = round(float(depth) * 0.002)
except (FileNotFoundError, ValueError):
    v_min = 10

v_min = max(v_min, 1)
num_read_1 = v_min
num_read_2 = max(v_min * 0.5, 1)

num_snv = len(snv_sites)

has_duplicate_positions = len(np.unique(snv_sites)) != num_snv

duplicate_position_to_indices = None
if has_duplicate_positions:
    duplicate_position_to_indices = {}
    for snv_index, ref_position in enumerate(snv_sites.tolist()):
        duplicate_position_to_indices.setdefault(int(ref_position), []).append(snv_index)

read_rows = []

with pysam.AlignmentFile(file_in) as bamfile:
    if bamfile.nreferences < 1:
        raise ValueError(f"No reference sequences found in alignment: {file_in}")

    first_reference_length = bamfile.get_reference_length(bamfile.references[0])
    if np.any(snv_sites >= first_reference_length):
        raise ValueError(f"At least one candidate SNV position exceeds the length of the first BAM reference ({first_reference_length} bp).")

    ref_to_snv = None
    if not has_duplicate_positions:
        ref_to_snv = np.full(first_reference_length, -1, dtype=np.int32)
        ref_to_snv[snv_sites] = np.arange(num_snv, dtype=np.int32)

    for read in bamfile.fetch():
        query_sequence = read.query_sequence
        if query_sequence is None:
            continue

        aligned_pairs = read.get_aligned_pairs(matches_only=True)
        if not aligned_pairs:
            continue

        align_index = np.asarray(aligned_pairs, dtype=np.int32)
        query_positions = align_index[:, 0]
        ref_positions = align_index[:, 1]

        valid_ref_positions = (ref_positions >= 0) & (ref_positions < first_reference_length)
        if not np.any(valid_ref_positions):
            continue

        query_codes = np.frombuffer(query_sequence.encode("ascii"), dtype=np.uint8)
        row = np.zeros(num_snv, dtype=np.uint8)

        if has_duplicate_positions:
            for query_pos, ref_pos in zip(query_positions[valid_ref_positions], ref_positions[valid_ref_positions]):
                target_indices = duplicate_position_to_indices.get(int(ref_pos))
                if target_indices:
                    row[target_indices] = query_codes[query_pos]
        else:
            candidate_indices = ref_to_snv[ref_positions[valid_ref_positions]]
            has_candidate = candidate_indices >= 0
            if not np.any(has_candidate):
                continue

            row[candidate_indices[has_candidate]] = query_codes[query_positions[valid_ref_positions][has_candidate]]

        if np.any(row):
            read_rows.append(row)

if not read_rows:
    print("[!] No reads cover candidate SNV sites; filtering cannot proceed.")
    raise SystemExit(0)

seq_mat = np.vstack(read_rows).astype(np.uint8, copy=False)
del read_rows

num_reads = seq_mat.shape[0]

base_codes = np.fromiter((ord(base) for base in "ACGT"), dtype=np.uint8, count=4)

Coun = np.empty((num_snv, 4), dtype=np.int64)
for base_index, base_code in enumerate(base_codes):
    Coun[:, base_index] = np.count_nonzero(seq_mat == base_code, axis=0)

site_total = np.sum(Coun, axis=1)
major_frequency = np.zeros(num_snv, dtype=float)

valid_depth = site_total > 0
major_frequency[valid_depth] = (
    np.max(Coun[valid_depth], axis=1) / site_total[valid_depth]
)

to_be_verified_sites = np.flatnonzero(major_frequency >= fre_most_base)

ref_codes = np.fromiter((ord(base) for base in ref_bases), dtype=np.uint8, count=num_snv)
seq_ref_flag = (seq_mat == ref_codes[np.newaxis, :])

seq_variant_flag = np.zeros((num_reads, num_snv), dtype=bool)

for site_id, variants in enumerate(variant_bases):
    if not variants:
        continue

    variant_codes = np.fromiter((ord(base) for base in variants), dtype=np.uint8, count=len(variants))
    seq_variant_flag[:, site_id] = np.isin(seq_mat[:, site_id], variant_codes)

del seq_mat
del Coun

num_variant_all = np.count_nonzero(seq_variant_flag, axis=0)
num_ref_all = np.count_nonzero(seq_ref_flag, axis=0)
denominator_all = num_variant_all + num_ref_all

substitution_rate = np.zeros(num_snv, dtype=float)
valid_denominator = denominator_all > 0
substitution_rate[valid_denominator] = num_variant_all[valid_denominator] / denominator_all[valid_denominator]

def verify_snv_site(site_id):
    current_pro = float(substitution_rate[site_id])

    if current_pro >= cond_pro:
        return current_pro

    given_sites = to_be_verified_sites[to_be_verified_sites != site_id]

    if len(given_sites) == 0:
        return current_pro

    current_variant_flag = seq_variant_flag[:, site_id]
    current_ref_flag = seq_ref_flag[:, site_id]

    con_pro_values = np.zeros(len(given_sites), dtype=float)
    block_size = 128

    for block_start in range(0, len(given_sites), block_size):
        block_end = min(block_start + block_size, len(given_sites))
        block_sites = given_sites[block_start:block_end]

        given_matrix = seq_variant_flag[:, block_sites]

        num_variant = np.count_nonzero(given_matrix & current_variant_flag[:, np.newaxis], axis=0)
        num_ref = np.count_nonzero(given_matrix & current_ref_flag[:, np.newaxis], axis=0)
        denominator = num_variant + num_ref

        block_probs = np.zeros(len(block_sites), dtype=float)
        supported = denominator > num_read_1
        block_probs[supported] = num_variant[supported] / (denominator[supported] + 1e-16)

        con_pro_values[block_start:block_end] = block_probs

    index_sort = np.argsort(-con_pro_values)

    current_given_flag = np.ones(num_reads, dtype=bool)

    for sorted_index in index_sort:
        given_site = given_sites[sorted_index]

        if abs(snv_sites[given_site] - snv_sites[site_id]) < gap:
            continue

        given_flag = seq_variant_flag[:, given_site] & current_given_flag

        num_variant = np.count_nonzero(current_variant_flag[given_flag])
        num_ref = np.count_nonzero(current_ref_flag[given_flag])
        new_v = num_variant + num_ref
        new_pro = num_variant / (new_v + 1e-16)

        if new_pro > current_pro and new_v >= num_read_2:
            current_pro = new_pro
            current_given_flag = given_flag

            if current_pro >= cond_pro:
                break
        else:
            break

    return current_pro

if len(to_be_verified_sites) == 0:
    snv_max_pro = np.empty(0, dtype=float)
elif thread == 1 or len(to_be_verified_sites) < 32:
    snv_max_pro = np.asarray([verify_snv_site(int(site_id)) for site_id in to_be_verified_sites], dtype=float)
else:
    chunksize = max(1, (len(to_be_verified_sites) + thread * 8 - 1) // (thread * 8))

    try:
        mp_context = mp.get_context("fork")
    except ValueError:
        mp_context = mp.get_context()

    with concurrent.futures.ProcessPoolExecutor(max_workers=thread, mp_context=mp_context) as executor:
        snv_max_pro = np.asarray(list(executor.map(verify_snv_site, to_be_verified_sites.tolist(), chunksize=chunksize)), dtype=float)

fake_snv_sites = to_be_verified_sites[snv_max_pro < cond_pro]
fake_snv_set = set(fake_snv_sites.tolist())

final_snv = [index for index in range(num_snv) if index not in fake_snv_set]

final_positions = [snv_sites_list[index] for index in final_snv]
final_position_set = set(final_positions)

final_ref_not_dominant = sorted(ref_not_dominant_sites.intersection(final_position_set))

with open(file_snv, "w", encoding="utf-8") as handle:
    for pos in final_positions:
        handle.write(f"{pos}\t")

    if final_ref_not_dominant:
        handle.write("\n#Ref_Not_Dominant:" + ",".join(map(str, final_ref_not_dominant)))

    if len(final_snv) < smallest_snv:
        handle.write("\nA small number of SNV sites indicates one haplotype\nexit")

        with open(file_snv_detail, "w", encoding="utf-8") as detail_handle:
            detail_handle.write("No enough SNV sites.\nexit")

        print(f"[!] Conditional-probability filtering retained {len(final_snv)} SNVs; minimum required is {smallest_snv}.")
        raise SystemExit(0)

temporary_detail = file_snv_detail + ".tmp"
written_detail_rows = 0

with open(file_snv_detail, "r", encoding="utf-8") as source, open(temporary_detail, "w", encoding="utf-8") as target:

    header_line = source.readline()
    if header_line.startswith("Position"):
        target.write(header_line)

    for line in source:
        if not line.strip() or line.startswith("No SNV") or line.startswith("A small"):
            continue

        parts = line.rstrip("\r\n").split("\t")
        if not parts:
            continue

        try:
            pos = int(parts[0])
        except ValueError:
            continue

        if pos in final_position_set:
            target.write(line)
            written_detail_rows += 1

if written_detail_rows == 0:
    with open(temporary_detail, "w", encoding="utf-8") as target:
        target.write("No SNV sites remaining after conditional probability filtering.\n")

os.replace(temporary_detail, file_snv_detail)

print(f"[*] Conditional-probability filtering completed: {num_snv} candidates -> {len(final_snv)} final SNVs.")
