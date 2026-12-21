#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import math
import os
import sys


if len(sys.argv) < 3 or len(sys.argv) > 6:
    raise SystemExit("Usage: python filter_indels.py <input_indels.txt> <output_file> [frequency_threshold] [min_count] [max_indels]")

input_file = sys.argv[1]
output_file = sys.argv[2]
frequency_threshold = None
if len(sys.argv) > 3:
    try:
        frequency_threshold = float(sys.argv[3])
    except ValueError:
        frequency_threshold = None
min_count = int(sys.argv[4]) if len(sys.argv) > 4 else 5
max_indels = int(sys.argv[5]) if len(sys.argv) > 5 else 16

output_suffix = "_filtered_indels.txt"
if output_file.endswith(output_suffix):
    output_prefix = output_file[:-len(output_suffix)]
else:
    output_prefix = os.path.splitext(output_file)[0]
snv_file = output_prefix + "_snv.txt"
snv_indels_file = output_prefix + "_snv_indels.txt"


def parse_indel_token(token):
    left, separator, right = token.partition("(")
    if not separator or not right.endswith(")") or len(left) < 2:
        return None
    try:
        count = int(right[:-1])
    except ValueError:
        return None
    return left[1:], count


def load_frequency_threshold(indel_file, value):
    if value is not None:
        return value
    if indel_file.endswith("_indels.txt"):
        threshold_file = indel_file[:-len("_indels.txt")] + "_indel_threshold.txt"
        if os.path.isfile(threshold_file):
            try:
                with open(threshold_file, "r", encoding="utf-8") as handle:
                    value = float(handle.read().strip())
                if math.isfinite(value):
                    return value
            except (OSError, ValueError):
                pass
    return 0.12


def filter_real_indels(indel_file, output_file, frequency_threshold=None, min_count=5, max_indels=16):
    if not os.path.isfile(indel_file):
        raise FileNotFoundError(f"Input indel file does not exist: {indel_file}")

    frequency_threshold = load_frequency_threshold(indel_file, frequency_threshold)
    filtered_indels = []
    current_deletion = None

    def flush_deletion():
        nonlocal current_deletion
        if current_deletion is not None:
            seq, count, start, total_reads, _ = current_deletion
            frequency = count / total_reads if total_reads > 0 else 0
            filtered_indels.append((start, "Deletion", seq, count, frequency, total_reads))
            current_deletion = None

    with open(indel_file, "r", encoding="utf-8") as handle:
        next(handle, None)
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6:
                continue
            try:
                pos = int(fields[0])
                total_reads = int(fields[5])
            except ValueError:
                continue

            deletions = fields[1].split() if fields[1] else ()
            insertions = fields[2].split() if fields[2] else ()
            selected_deletion = None

            for item in deletions:
                parsed = parse_indel_token(item)
                if parsed is None:
                    continue
                seq, count = parsed
                frequency = count / total_reads if total_reads > 0 else 0
                if frequency >= frequency_threshold and count >= min_count:
                    selected_deletion = (seq, count)
                    break

            if selected_deletion is None:
                flush_deletion()
            else:
                seq, count = selected_deletion
                if current_deletion is None or seq != current_deletion[0] or count != current_deletion[1] or pos != current_deletion[4] + 1:
                    flush_deletion()
                    current_deletion = (seq, count, pos, total_reads, pos)
                else:
                    current_deletion = (current_deletion[0], current_deletion[1], current_deletion[2], current_deletion[3], pos)

            for item in insertions:
                parsed = parse_indel_token(item)
                if parsed is None:
                    continue
                seq, count = parsed
                frequency = count / total_reads if total_reads > 0 else 0
                if frequency >= frequency_threshold and count >= min_count:
                    flush_deletion()
                    filtered_indels.append((pos, "Insertion", seq, count, frequency, total_reads))
                    break

    flush_deletion()

    if len(filtered_indels) > max_indels:
        filtered_indels.sort(key=lambda x: (-x[4], x[0]))
        filtered_indels = filtered_indels[:max_indels]

    filtered_indels.sort(key=lambda x: x[0])
    final_filtered_indels = [item for item in filtered_indels if not (item[4] < 0.3 and item[3] < 170)]
    filtered_positions = {item[0] for item in final_filtered_indels}

    output_dir = os.path.dirname(os.path.abspath(output_file))
    os.makedirs(output_dir, exist_ok=True)
    with open(output_file, "w", encoding="utf-8") as handle:
        handle.write("Position\tType\tSequence\tCount\tFrequency\tTotalReads\n")
        for pos, var_type, seq, count, frequency, total_reads in final_filtered_indels:
            handle.write(f"{pos}\t{var_type}\t{seq}\t{count}\t{frequency:.4f}\t{total_reads}\n")

    return filtered_positions


def load_snv_positions(snv_file):
    snv_positions = set()
    with open(snv_file, "r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith(("Zero", "A small", "No SNV")):
                continue
            for item in line.split():
                try:
                    snv_positions.add(int(item))
                except ValueError:
                    continue
    return snv_positions


def merge_files(indel_positions, snv_file, output_file):
    if not os.path.isfile(snv_file):
        raise FileNotFoundError(f"SNV position file does not exist: {snv_file}")
    snv_positions = load_snv_positions(snv_file)
    merged_positions = sorted(indel_positions | snv_positions)
    output_dir = os.path.dirname(os.path.abspath(output_file))
    os.makedirs(output_dir, exist_ok=True)
    with open(output_file, "w", encoding="utf-8") as handle:
        handle.write(" ".join(map(str, merged_positions)) + "\n")
    print(f"[*] Indel filtering & merging completed: {len(snv_positions)} SNV sites, {len(indel_positions)} indel sites -> {len(merged_positions)} merged variant sites.")


filtered_positions = filter_real_indels(input_file, output_file, frequency_threshold, min_count, max_indels)
merge_files(filtered_positions, snv_file, snv_indels_file)
