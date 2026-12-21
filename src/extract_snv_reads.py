#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import sys
from bisect import bisect_left

import pysam


if len(sys.argv) != 5:
    raise SystemExit("Usage: python extract_snv_reads.py <sam_or_bam_file> <reference.fasta> <variant_positions.txt> <out_prefix>")

file_in = sys.argv[1]
file_ref = sys.argv[2]
file_variant = sys.argv[3]
out_prefix = sys.argv[4]


def load_reference(reference_file):
    ref_sequences = {}
    ref_name = None
    seq_parts = []

    with open(reference_file, "r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if ref_name is not None:
                    ref_sequences[ref_name] = "".join(seq_parts).upper()
                ref_name = line[1:].split()[0]
                seq_parts = []
            else:
                seq_parts.append(line)

    if ref_name is not None:
        ref_sequences[ref_name] = "".join(seq_parts).upper()
    if not ref_sequences:
        raise ValueError("No reference sequence found.")

    return ref_sequences


def load_variant_positions(variant_file):
    variant_positions = set()
    with open(variant_file, "r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith(("#", "=")):
                continue
            for item in line.replace(",", " ").split():
                try:
                    pos = int(item)
                    if pos > 0:
                        variant_positions.add(pos - 1)
                except ValueError:
                    continue
    return variant_positions


def add_state(profile, pos, state):
    states = profile.setdefault(pos, [])
    if state not in states:
        states.append(state)


def add_gap_states(profile, sorted_positions, start, end):
    left = bisect_left(sorted_positions, start)
    right = bisect_left(sorted_positions, end, left)
    for pos in sorted_positions[left:right]:
        add_state(profile, pos, "-")


def process_read(read, variant_positions, sorted_positions, ref_seq):
    if read.is_unmapped or read.is_secondary or read.is_supplementary or not read.query_sequence or not read.cigartuples:
        return None

    read_seq = read.query_sequence.upper()
    profile = {}
    read_indels = {}
    ref_pos = read.reference_start
    query_pos = 0

    for op, length in read.cigartuples:
        if op in (0, 7, 8):
            left = bisect_left(sorted_positions, ref_pos)
            right = bisect_left(sorted_positions, ref_pos + length, left)
            for pos in sorted_positions[left:right]:
                qpos = query_pos + pos - ref_pos
                if qpos < len(read_seq):
                    add_state(profile, pos, read_seq[qpos])
            ref_pos += length
            query_pos += length
        elif op == 1:
            ins_seq = read_seq[query_pos:query_pos + length]
            ins_anchor = ref_pos - 1
            if ins_anchor >= 0:
                add_state(read_indels, ins_anchor, f"I>{ins_seq}")
            query_pos += length
        elif op == 2:
            del_start = ref_pos
            del_end = ref_pos + length
            add_gap_states(profile, sorted_positions, del_start, del_end)
            if 0 <= del_start < len(ref_seq):
                del_seq = ref_seq[del_start:min(del_end, len(ref_seq))].upper()
            else:
                del_seq = "N" * length
            add_state(read_indels, del_start, f"D>{del_seq}")
            ref_pos = del_end
        elif op == 3:
            add_gap_states(profile, sorted_positions, ref_pos, ref_pos + length)
            ref_pos += length
        elif op == 4:
            query_pos += length

    for indel_pos, states in read_indels.items():
        if indel_pos not in variant_positions:
            continue
        for state in states:
            if state.startswith("D>") and indel_pos in profile:
                profile[indel_pos] = [value for value in profile[indel_pos] if value != "-"]
                if not profile[indel_pos]:
                    del profile[indel_pos]
            add_state(profile, indel_pos, state)

    return profile or None


def format_profile(profile):
    return ", ".join(f"{pos + 1}:{'|'.join(profile[pos])}" for pos in sorted(profile))


def process_reads(alignment_file, ref_sequences, variant_positions, out_prefix):
    mode = "rb" if alignment_file.lower().endswith(".bam") else "r"
    extracted_reads = {}
    total_reads = 0
    total_bases = 0
    kept_reads = 0
    sorted_positions = sorted(variant_positions)

    with pysam.AlignmentFile(alignment_file, mode) as alignment:
        if not alignment.references:
            raise ValueError("No reference found in SAM/BAM header.")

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
            profile = process_read(read, variant_positions, sorted_positions, ref_seq)

            if profile is not None:
                extracted_reads[read.query_name] = format_profile(profile)
                kept_reads += 1

    avg_read_length = int(total_bases / total_reads) if total_reads > 0 else 0

    output_dir = os.path.dirname(os.path.abspath(out_prefix))
    os.makedirs(output_dir, exist_ok=True)

    with open(f"{out_prefix}_read_stats.txt", "w", encoding="utf-8") as handle:
        handle.write(f"Average_read_length: {avg_read_length}\n")
        handle.write(f"Reference_length: {total_reference_length}\n")

    with open(f"{out_prefix}_extracted_raw_variant_reads.txt", "w", encoding="utf-8") as handle:
        handle.write("Read_Name\tCovered_Variants(1-based_Pos:State)\n")
        for read_name, profile_text in extracted_reads.items():
            handle.write(f"{read_name}\t{profile_text}\n")

    print(f"[*] Extracted {kept_reads}/{total_reads} variant-bearing reads (avg_len={avg_read_length}).")


ref_sequences = load_reference(file_ref)
variant_positions = load_variant_positions(file_variant)
process_reads(file_in, ref_sequences, variant_positions, out_prefix)
