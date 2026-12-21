#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import sys
import glob
from collections import defaultdict


if len(sys.argv) != 5:
    raise SystemExit("Usage: python generate_final_fasta.py <pathway_dir> <reference_fasta> <global_window_file> <out_dir>")

PATHWAY_DIR = sys.argv[1]
REFERENCE = sys.argv[2]
WINDOW_FILE = sys.argv[3]
OUT_DIR = sys.argv[4]

SIMILARITY_THRESHOLD = 0.92
OVERLAP_RATIO_THRESHOLD = 0.80
FULL_SEQ_SIM_THRESHOLD = 0.985
ABSOLUTE_MIN_PATH_RATIO = 0.20
SUSPICIOUS_PATH_RATIO = 0.60
CHIMERA_RATIO_THRESHOLD = 0.80
DEFAULT_READ_SUPPORT = 1
FASTA_LINE_WIDTH = 80


def tokenize_pattern(pattern):
    tokens = []
    index = 0
    while index < len(pattern):
        if pattern[index] == "(":
            end = pattern.find(")", index)
            if end > index:
                tokens.append(pattern[index:end + 1])
                index = end + 1
            else:
                tokens.append(pattern[index])
                index += 1
        else:
            tokens.append(pattern[index])
            index += 1
    return tokens


def load_fasta(fasta_file):
    if not os.path.isfile(fasta_file):
        raise FileNotFoundError(f"Reference FASTA file not found: {fasta_file}")

    ref_name = ""
    sequence_parts = []
    with open(fasta_file, "r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if not ref_name:
                    ref_name = line[1:].split()[0]
            else:
                sequence_parts.append(line.upper())

    reference_sequence = "".join(sequence_parts)
    if not reference_sequence:
        raise ValueError(f"Reference FASTA contains no sequence: {fasta_file}")
    return ref_name, reference_sequence


def load_window_positions(window_file):
    if not os.path.isfile(window_file):
        raise FileNotFoundError(f"Window file not found: {window_file}")

    window_positions = {}
    with open(window_file, "r", encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if not parts or not parts[0].strip().isdigit() or len(parts) <= 6:
                continue
            try:
                window_id = int(parts[0].strip())
                positions = [int(value.strip()) for value in parts[6].split(",") if value.strip()]
            except ValueError:
                continue
            if positions:
                window_positions[window_id] = positions

    if not window_positions:
        raise ValueError(f"No valid window positions found: {window_file}")
    return window_positions


def load_pathway_files(pathway_dir):
    if not os.path.isdir(pathway_dir):
        raise NotADirectoryError(f"Pathway directory not found: {pathway_dir}")

    strains = {}
    path_files = sorted(glob.glob(os.path.join(pathway_dir, "strain_*_path.txt")))
    if not path_files:
        return strains

    for path_file in path_files:
        strain_name = os.path.basename(path_file)[:-len("_path.txt")]
        path_data = []

        with open(path_file, "r", encoding="utf-8") as handle:
            for line in handle:
                line = line.strip()
                if not line or line.startswith("#") or line.startswith("Window_ID"):
                    continue
                parts = line.split()
                if len(parts) < 2:
                    continue
                try:
                    window_id = int(parts[0])
                except ValueError:
                    continue

                pattern = parts[1]
                read_support = DEFAULT_READ_SUPPORT
                if len(parts) >= 3:
                    try:
                        read_support = int(float(parts[2]))
                    except (ValueError, TypeError, OverflowError):
                        read_support = DEFAULT_READ_SUPPORT
                if read_support < 1:
                    read_support = DEFAULT_READ_SUPPORT

                path_data.append((window_id, pattern, read_support))

        strains[strain_name] = path_data

    return strains


def reconstruct_sequences(strains, window_positions, reference_sequence):
    strain_sequences = {}

    for strain_name, path in strains.items():
        state_support = defaultdict(lambda: defaultdict(int))
        state_occurrence = defaultdict(lambda: defaultdict(int))

        for window_id, pattern, *support_values in path:
            if pattern == "-":
                continue

            positions = window_positions.get(window_id, ())
            if not positions:
                continue

            tokens = tokenize_pattern(pattern)
            read_support = support_values[0] if support_values else DEFAULT_READ_SUPPORT

            for position, token in zip(positions, tokens):
                if position < 1 or position > len(reference_sequence):
                    continue

                token = token.strip().upper()
                if token == "-" or not token:
                    continue

                valid = (
                    token in {"A", "C", "G", "T", "N"}
                    or (token.startswith("(I") and token.endswith(")") and len(token) > 3)
                    or (token.startswith("(D") and token.endswith(")") and len(token) > 3)
                )
                if not valid:
                    continue

                state_support[position][token] += read_support
                state_occurrence[position][token] += 1

        chosen_states = {}
        for position, support_by_state in state_support.items():
            chosen_states[position] = min(
                support_by_state,
                key=lambda token: (
                    -support_by_state[token],
                    -state_occurrence[position][token],
                    token
                )
            )

        sequence_parts = []
        position = 1
        reference_length = len(reference_sequence)

        while position <= reference_length:
            token = chosen_states.get(position)

            if token and token.startswith("(D") and token.endswith(")"):
                deletion_length = len(token[2:-1])
                if deletion_length > 0:
                    position += deletion_length
                    continue

            if token in {"A", "C", "G", "T", "N"}:
                sequence_parts.append(token)
            else:
                sequence_parts.append(reference_sequence[position - 1])

            if token and token.startswith("(I") and token.endswith(")"):
                insertion_sequence = token[2:-1]
                if insertion_sequence:
                    sequence_parts.append(insertion_sequence)

            position += 1

        strain_sequences[strain_name] = "".join(sequence_parts)

    return strain_sequences


def calculate_full_similarity(sequence1, sequence2):
    if not sequence1 or not sequence2:
        return 0.0
    matches = sum(a == b for a, b in zip(sequence1, sequence2))
    return matches / max(len(sequence1), len(sequence2))


def get_strain_id(strain_name):
    try:
        return int(strain_name.split("_")[1])
    except (IndexError, ValueError):
        return 999999


def filter_similar_strains(strains, strain_sequences):
    if not strains or not strain_sequences:
        return {}

    sorted_strains = sorted(strain_sequences, key=get_strain_id)
    max_path_length = max((len(path) for path in strains.values()), default=0)
    absolute_min_cutoff = max_path_length * ABSOLUTE_MIN_PATH_RATIO
    suspicious_cutoff = max_path_length * SUSPICIOUS_PATH_RATIO

    filtered_sequences = {}
    accepted_records = []
    accepted_patterns_by_window = defaultdict(set)

    for strain_name in sorted_strains:
        current_sequence = strain_sequences[strain_name]
        current_path = strains[strain_name]
        current_path_map = {item[0]: item[1] for item in current_path}
        current_path_length = len(current_path)

        if current_path_length < absolute_min_cutoff:
            continue

        is_duplicate = False

        for accepted_name, accepted_path_map, accepted_sequence in accepted_records:
            overlap_windows = current_path_map.keys() & accepted_path_map.keys()
            if overlap_windows:
                matching_windows = sum(
                    current_path_map[window_id] == accepted_path_map[window_id]
                    for window_id in overlap_windows
                )
                overlap_similarity = matching_windows / len(overlap_windows)
                overlap_ratio = len(overlap_windows) / max(1, len(current_path_map))

                if overlap_ratio >= OVERLAP_RATIO_THRESHOLD and overlap_similarity >= SIMILARITY_THRESHOLD:
                    is_duplicate = True
                    break

            if calculate_full_similarity(current_sequence, accepted_sequence) >= FULL_SEQ_SIM_THRESHOLD:
                is_duplicate = True
                break

        if is_duplicate:
            continue

        if current_path_length < suspicious_cutoff and accepted_records:
            exact_match_count = sum(
                pattern in accepted_patterns_by_window.get(window_id, ())
                for window_id, pattern in current_path_map.items()
            )
            chimera_ratio = exact_match_count / max(1, len(current_path_map))
            if chimera_ratio >= CHIMERA_RATIO_THRESHOLD:
                continue

        filtered_sequences[strain_name] = current_sequence
        accepted_records.append((strain_name, current_path_map, current_sequence))
        for window_id, pattern in current_path_map.items():
            accepted_patterns_by_window[window_id].add(pattern)

    return filtered_sequences


def write_fasta(strain_sequences, output_file):
    with open(output_file, "w", encoding="utf-8") as handle:
        for strain_name in sorted(strain_sequences, key=get_strain_id):
            sequence = strain_sequences[strain_name]
            handle.write(f">{strain_name}_assembled\n")
            for start in range(0, len(sequence), FASTA_LINE_WIDTH):
                handle.write(sequence[start:start + FASTA_LINE_WIDTH] + "\n")


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    _, reference_sequence = load_fasta(REFERENCE)
    window_positions = load_window_positions(WINDOW_FILE)
    strains = load_pathway_files(PATHWAY_DIR)
    if not strains:
        raise RuntimeError(f"No strain path files found in: {PATHWAY_DIR}")

    raw_sequences = reconstruct_sequences(strains, window_positions, reference_sequence)
    final_sequences = filter_similar_strains(strains, raw_sequences)

    output_file = os.path.join(OUT_DIR, "ReVITA_assembled_strains.fasta")
    write_fasta(final_sequences, output_file)

    print(f"[*] FASTA reconstruction completed: {len(final_sequences)}/{len(raw_sequences)} strains retained -> {output_file}")


if __name__ == "__main__":
    main()
