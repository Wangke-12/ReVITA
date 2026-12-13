#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import sys
import pysam

if len(sys.argv) != 5:
    print("Usage: python extract_and_filter_snv_reads.py <sam_or_bam_file> <reference.fasta> <variant_positions.txt> <out_prefix>")
    sys.exit(1)

file_in = sys.argv[1]
file_ref = sys.argv[2]
file_variant = sys.argv[3]
out_prefix = sys.argv[4]


def load_reference(reference_file):
    ref_sequences = {}
    ref_name = None
    seq_parts = []

    with open(reference_file, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue

            if line.startswith('>'):
                if ref_name is not None:
                    ref_sequences[ref_name] = ''.join(seq_parts).upper()
                ref_name = line[1:].split()[0]
                seq_parts = []
            else:
                seq_parts.append(line)

    if ref_name is not None:
        ref_sequences[ref_name] = ''.join(seq_parts).upper()

    if not ref_sequences:
        print("Error: no reference sequence found.")
        sys.exit(1)

    return ref_sequences


def load_variant_positions(variant_file):
    variant_positions = set()

    with open(variant_file, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#') or line.startswith('='):
                continue

            for item in line.replace(',', ' ').split():
                try:
                    pos = int(item)
                    if pos > 0:
                        variant_positions.add(pos - 1)
                except ValueError:
                    continue

    return variant_positions


def add_state(profile, pos, state):
    if pos not in profile:
        profile[pos] = []
    if state not in profile[pos]:
        profile[pos].append(state)


def extract_indels(read, ref_seq):
    indels = {}

    if read.cigartuples is None or read.query_sequence is None:
        return indels

    read_seq = read.query_sequence.upper()
    ref_pos = read.reference_start
    query_pos = 0

    for op, length in read.cigartuples:
        if op in (0, 7, 8):
            ref_pos += length
            query_pos += length

        elif op == 1:
            ins_seq = read_seq[query_pos:query_pos + length]
            ins_anchor = ref_pos - 1

            if ins_anchor >= 0:
                if ins_anchor not in indels:
                    indels[ins_anchor] = []

                state = f"I>{ins_seq}"
                if state not in indels[ins_anchor]:
                    indels[ins_anchor].append(state)

            query_pos += length

        elif op == 2:
            del_start = ref_pos
            del_end = ref_pos + length

            if 0 <= del_start < len(ref_seq):
                del_seq = ref_seq[del_start:min(del_end, len(ref_seq))].upper()
            else:
                del_seq = "N" * length

            if del_start not in indels:
                indels[del_start] = []

            state = f"D>{del_seq}"
            if state not in indels[del_start]:
                indels[del_start].append(state)

            ref_pos += length

        elif op == 3:
            ref_pos += length

        elif op == 4:
            query_pos += length

        elif op in (5, 6):
            pass

    return indels


def process_read(read, variant_positions, ref_seq):
    if read.is_unmapped or read.is_secondary or read.is_supplementary or not read.query_sequence:
        return None

    read_seq = read.query_sequence.upper()
    profile = {}

    for query_pos, reference_pos in read.get_aligned_pairs(matches_only=False):
        if reference_pos is None or reference_pos not in variant_positions:
            continue

        if query_pos is not None:
            if query_pos >= len(read_seq):
                continue
            add_state(profile, reference_pos, read_seq[query_pos])
        else:
            add_state(profile, reference_pos, '-')

    read_indels = extract_indels(read, ref_seq)

    for indel_pos, states in read_indels.items():
        if indel_pos not in variant_positions:
            continue

        for state in states:
            if state.startswith("D>") and indel_pos in profile:
                profile[indel_pos] = [x for x in profile[indel_pos] if x != '-']
                if not profile[indel_pos]:
                    del profile[indel_pos]

            add_state(profile, indel_pos, state)

    if not profile:
        return None

    return profile


def process_reads(alignment_file, ref_sequences, variant_positions, out_prefix):
    if alignment_file.lower().endswith('.bam'):
        alignment = pysam.AlignmentFile(alignment_file, "rb")
    else:
        alignment = pysam.AlignmentFile(alignment_file, "r")

    if len(alignment.references) == 0:
        print("Error: no reference found in SAM/BAM header.")
        alignment.close()
        sys.exit(1)

    total_reads = 0
    total_bases = 0
    kept_reads = 0
    extracted_reads = {}
    total_reference_length = sum(alignment.lengths)

    for read in alignment.fetch(until_eof=True):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or not read.query_sequence:
            continue

        reference_name = alignment.get_reference_name(read.reference_id)

        if reference_name in ref_sequences:
            ref_seq = ref_sequences[reference_name]
        elif len(ref_sequences) == 1:
            ref_seq = next(iter(ref_sequences.values()))
        else:
            continue

        total_reads += 1
        total_bases += len(read.query_sequence)

        profile = process_read(read, variant_positions, ref_seq)

        if profile is not None:
            extracted_reads[read.query_name] = profile
            kept_reads += 1

    alignment.close()

    avg_read_length = int(total_bases / total_reads) if total_reads > 0 else 0
    sequencing_depth = round(total_bases / total_reference_length, 2) if total_reference_length > 0 else 0.0

    out_stats = f"{out_prefix}_read_stats.txt"
    with open(out_stats, 'w', encoding='utf-8') as f:
        f.write(f"Total_reads: {total_reads}\n")
        f.write(f"Total_bases: {total_bases}\n")
        f.write(f"Average_read_length: {avg_read_length}\n")
        f.write(f"Reference_length: {total_reference_length}\n")
        f.write(f"Sequencing_depth: {sequencing_depth}\n")
        f.write(f"Reads_covering_variant_sites: {kept_reads}\n")

    out_extracted = f"{out_prefix}_extracted_raw_variant_reads.txt"
    with open(out_extracted, 'w', encoding='utf-8') as f:
        f.write("Read_Name\tCovered_Variants(1-based_Pos:State)\n")

        for read_name, profile in extracted_reads.items():
            result_items = []

            for pos in sorted(profile.keys()):
                pos_1based = pos + 1
                state_string = '|'.join(profile[pos])
                result_items.append(f"{pos_1based}:{state_string}")

            f.write(f"{read_name}\t{', '.join(result_items)}\n")

    print(f"[*] Extracted {kept_reads}/{total_reads} variant-bearing reads (avg_len={avg_read_length}, depth={sequencing_depth}).")


ref_sequences = load_reference(file_ref)
variant_positions = load_variant_positions(file_variant)
process_reads(file_in, ref_sequences, variant_positions, out_prefix)