#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import sys
from itertools import chain


if len(sys.argv) != 4:
    raise SystemExit("Usage: python merge_snv_indel.py <snv_detail.txt> <filtered_indels.txt> <output_file>")

snv_detail_file = sys.argv[1]
filtered_indel_file = sys.argv[2]
output_file = sys.argv[3]


def load_snv_details(path):
    if not os.path.isfile(path):
        raise FileNotFoundError(f"SNV detail file does not exist: {path}")

    snv_data = {}
    with open(path, "r", encoding="utf-8-sig") as handle:
        header_line = handle.readline()
        if not header_line:
            raise ValueError(f"SNV detail file is empty: {path}")

        header = header_line.rstrip("\r\n").split("\t")
        required = ("Position", "Ref", "Variants")
        missing = [column for column in required if column not in header]
        if missing:
            raise ValueError(f"Required columns missing from {path}: {', '.join(missing)}")

        pos_idx = header.index("Position")
        ref_idx = header.index("Ref")
        variants_idx = header.index("Variants")
        max_idx = max(pos_idx, ref_idx, variants_idx)

        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith(("No SNV", "A small")):
                continue

            parts = line.split("\t")
            if len(parts) <= max_idx:
                continue
            try:
                pos = int(parts[pos_idx])
            except ValueError:
                continue

            ref = parts[ref_idx].strip().upper()
            variants = parts[variants_idx].strip().upper() or "."
            snv_data[pos] = (ref, variants)

    return snv_data


def load_indel_details(path):
    if not os.path.isfile(path):
        raise FileNotFoundError(f"Filtered indel file does not exist: {path}")

    indel_data = {}
    with open(path, "r", encoding="utf-8-sig") as handle:
        first_line = handle.readline()
        if not first_line:
            return indel_data

        header = first_line.rstrip("\r\n").split("\t")
        if all(column in header for column in ("Position", "Type", "Sequence")):
            pos_idx = header.index("Position")
            type_idx = header.index("Type")
            seq_idx = header.index("Sequence")
            data_lines = handle
        else:
            pos_idx, type_idx, seq_idx = 0, 1, 2
            data_lines = chain((first_line,), handle)

        max_idx = max(pos_idx, type_idx, seq_idx)
        for line in data_lines:
            line = line.rstrip("\r\n")
            if not line:
                continue

            parts = line.split("\t")
            if len(parts) <= max_idx:
                continue
            try:
                pos = int(parts[pos_idx])
            except ValueError:
                continue

            var_type = parts[type_idx].strip().lower()
            sequence = parts[seq_idx].strip().upper()
            if not sequence:
                continue

            if var_type.startswith("d"):
                indel = "D" + sequence
            elif var_type.startswith("i"):
                indel = "I" + sequence
            else:
                indel = var_type[:1].upper() + sequence

            values = indel_data.setdefault(pos, [])
            if indel not in values:
                values.append(indel)

    return indel_data


def merge_snv_indel_details(snv_path, indel_path, output_path):
    snv_data = load_snv_details(snv_path)
    indel_data = load_indel_details(indel_path)
    all_positions = sorted(snv_data.keys() | indel_data.keys())

    output_dir = os.path.dirname(os.path.abspath(output_path))
    os.makedirs(output_dir, exist_ok=True)

    with open(output_path, "w", encoding="utf-8") as handle:
        handle.write("Position\tRef\tVariants\tIndels\n")
        for pos in all_positions:
            if pos in snv_data:
                ref, variants = snv_data[pos]
            else:
                ref, variants = "-", "."

            indels = ",".join(indel_data[pos]) if pos in indel_data else "."
            handle.write(f"{pos}\t{ref}\t{variants}\t{indels}\n")

    shared_count = len(snv_data.keys() & indel_data.keys())
    print(f"[*] SNV + Indel detail merge completed: {len(snv_data)} SNV sites, {len(indel_data)} indel sites ({shared_count} shared) -> {len(all_positions)} total sites.")


merge_snv_indel_details(snv_detail_file, filtered_indel_file, output_file)
