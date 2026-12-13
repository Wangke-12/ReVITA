#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import sys
import glob
from collections import defaultdict

if len(sys.argv) < 5:
    print("Usage: python generate_final_fasta.py <pathway_dir> <reference_fasta> <global_window_file> <out_dir>")
    print("Example: python generate_final_fasta.py final_haplotypes reference.fasta ReVITA_global_filtered_windows.txt final_haplotypes")
    sys.exit(1)

PATHWAY_DIR = sys.argv[1]
REFERENCE   = sys.argv[2]
WINDOW_FILE = sys.argv[3]
OUT_DIR     = sys.argv[4]

SIMILARITY_THRESHOLD = 0.92
OVERLAP_RATIO_THRESHOLD = 0.80
FULL_SEQ_SIM_THRESHOLD = 0.985
ABSOLUTE_MIN_PATH_RATIO = 0.20
SUSPICIOUS_PATH_RATIO = 0.60
CHIMERA_RATIO_THRESHOLD = 0.80


def tokenize_pattern(pat):
    tokens = []
    i = 0
    while i < len(pat):
        if pat[i] == '(':
            end = pat.find(')', i)
            if end > i:
                tokens.append(pat[i:end + 1])
                i = end + 1
            else:
                tokens.append(pat[i])
                i += 1
        else:
            tokens.append(pat[i])
            i += 1
    return tokens


def load_fasta(fasta_file):
    if not os.path.exists(fasta_file):
        print(f"Error: reference FASTA file not found: {fasta_file}")
        sys.exit(1)

    ref_seq = ""
    ref_name = ""
    with open(fasta_file, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if not ref_name:
                    ref_name = line[1:].split()[0]
            else:
                ref_seq += line
    return ref_name, ref_seq


def load_window_positions(window_file):
    win_pos = {}
    if not os.path.exists(window_file):
        print(f"Error: window file not found: {window_file}")
        sys.exit(1)

    with open(window_file, 'r', encoding='utf-8') as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            if not parts[0].isdigit():
                continue
            try:
                wid = int(parts[0])
                pos_str = parts[6]
                win_pos[wid] = [int(x) for x in pos_str.split(',')]
            except (ValueError, IndexError):
                continue
    return win_pos


def load_pathway_files(pathway_dir):
    strains = {}
    pattern = os.path.join(pathway_dir, "strain_*_path.txt")
    files = glob.glob(pattern)

    if not files:
        print(f"Warning: no strain_*_path.txt files found in {pathway_dir}.")
        return strains

    for file in sorted(files):
        base_name = os.path.basename(file)
        strain_name = base_name.replace('_path.txt', '')

        path_data = []
        with open(file, 'r', encoding='utf-8') as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith('#') or line.startswith('Window_ID'):
                    continue

                parts = line.split()
                if len(parts) < 2:
                    continue

                try:
                    wid = int(parts[0])
                except ValueError:
                    continue

                pat = parts[1]

                reads_count = 1
                if len(parts) >= 3:
                    try:
                        reads_count = int(float(parts[2]))
                    except (ValueError, TypeError):
                        reads_count = 1

                if reads_count < 1:
                    reads_count = 1

                path_data.append((wid, pat, reads_count))

        strains[strain_name] = path_data

    return strains


def reconstruct_sequences(strains, win_pos, ref_seq):
    strain_seqs = {}

    for strain, path in strains.items():
        state_support = defaultdict(lambda: defaultdict(int))
        state_occurrence = defaultdict(lambda: defaultdict(int))

        for item in path:
            wid = item[0]
            pat = item[1]
            reads_count = item[2] if len(item) >= 3 else 1

            if pat == '-':
                continue

            positions = win_pos.get(wid, [])
            tokens = tokenize_pattern(pat)

            if not positions:
                continue

            for pos, token in zip(positions, tokens):
                if pos < 1 or pos > len(ref_seq):
                    continue

                token = token.strip().upper()

                if token == '-' or not token:
                    continue

                valid = (
                    token in {'A', 'C', 'G', 'T', 'N'}
                    or (token.startswith('(I') and token.endswith(')') and len(token) > 3)
                    or (token.startswith('(D') and token.endswith(')') and len(token) > 3)
                )

                if not valid:
                    continue

                state_support[pos][token] += reads_count
                state_occurrence[pos][token] += 1

        chosen_states = {}
        for pos in sorted(state_support):
            candidates = list(state_support[pos].keys())
            candidates.sort(
                key=lambda token: (
                    -state_support[pos][token],
                    -state_occurrence[pos][token],
                    token
                )
            )
            chosen_states[pos] = candidates[0]

        pieces = []
        pos = 1
        ref_len = len(ref_seq)

        while pos <= ref_len:
            token = chosen_states.get(pos)

            if token and token.startswith('(D') and token.endswith(')'):
                del_seq = token[2:-1].upper()
                del_len = len(del_seq)

                if del_len <= 0:
                    pieces.append(ref_seq[pos - 1].upper())
                    pos += 1
                    continue

                pos += del_len
                continue

            if token in {'A', 'C', 'G', 'T', 'N'}:
                base = token
            else:
                base = ref_seq[pos - 1].upper()

            pieces.append(base)

            if token and token.startswith('(I') and token.endswith(')'):
                ins_seq = token[2:-1].upper()
                if ins_seq:
                    pieces.append(ins_seq)

            pos += 1

        strain_seqs[strain] = "".join(pieces)

    return strain_seqs


def calculate_full_similarity(seq1, seq2):
    if not seq1 or not seq2:
        return 0.0
    min_len = min(len(seq1), len(seq2))
    matches = sum(1 for i in range(min_len) if seq1[i] == seq2[i])
    return matches / max(len(seq1), len(seq2))


def filter_similar_strains(strains, strain_seqs):
    def get_strain_id(name):
        try:
            return int(name.split('_')[1])
        except Exception:
            return 999999

    if not strains:
        return {}

    sorted_strains = sorted(strain_seqs.keys(), key=get_strain_id)

    max_path_len = max(len(path) for path in strains.values())
    absolute_min_cutoff = max_path_len * ABSOLUTE_MIN_PATH_RATIO
    suspicious_cutoff = max_path_len * SUSPICIOUS_PATH_RATIO

    filtered_seqs = {}
    filtered_strains = {}

    for strain_name in sorted_strains:
        current_seq = strain_seqs[strain_name]
        current_path = strains[strain_name]
        current_len = len(current_path)

        if current_len < absolute_min_cutoff:
            continue

        dict_curr = {item[0]: item[1] for item in current_path}
        is_duplicate = False

        ordered_filtered = sorted(
            filtered_strains.items(),
            key=lambda x: get_strain_id(x[0])
        )

        for accepted_name, accepted_path in ordered_filtered:
            dict_acc = {item[0]: item[1] for item in accepted_path}
            accepted_seq = filtered_seqs[accepted_name]

            intersect_wids = set(dict_curr.keys()) & set(dict_acc.keys())

            if intersect_wids:
                match_wids = sum(
                    1 for w in intersect_wids
                    if dict_curr[w] == dict_acc[w]
                )
                overlap_sim = match_wids / len(intersect_wids)
                coverage_ratio = len(intersect_wids) / max(1, len(dict_curr))

                if (
                    coverage_ratio >= OVERLAP_RATIO_THRESHOLD
                    and overlap_sim >= SIMILARITY_THRESHOLD
                ):
                    is_duplicate = True
                    break

            full_sim = calculate_full_similarity(current_seq, accepted_seq)
            if full_sim >= FULL_SEQ_SIM_THRESHOLD:
                is_duplicate = True
                break

        if is_duplicate:
            continue

        if current_len < suspicious_cutoff and filtered_strains:
            exact_match_count = 0

            for w in sorted(dict_curr.keys()):
                pat = dict_curr[w]

                for accepted_name, accepted_path in ordered_filtered:
                    dict_acc = {item[0]: item[1] for item in accepted_path}

                    if w in dict_acc and dict_acc[w] == pat:
                        exact_match_count += 1
                        break

            chimera_ratio = exact_match_count / max(1, len(dict_curr))

            if chimera_ratio >= CHIMERA_RATIO_THRESHOLD:
                continue

        filtered_seqs[strain_name] = current_seq
        filtered_strains[strain_name] = current_path

    return filtered_seqs


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    ref_name, ref_seq = load_fasta(REFERENCE)
    win_pos = load_window_positions(WINDOW_FILE)

    strains = load_pathway_files(PATHWAY_DIR)
    if not strains:
        return

    raw_strain_seqs = reconstruct_sequences(strains, win_pos, ref_seq)
    final_strain_seqs = filter_similar_strains(strains, raw_strain_seqs)

    out_fasta = os.path.join(OUT_DIR, "ReVITA_assembled_strains.fasta")
    with open(out_fasta, 'w', encoding='utf-8') as fout:
        def get_strain_id(name):
            try:
                return int(name.split('_')[1])
            except Exception:
                return 999

        for strain in sorted(final_strain_seqs.keys(), key=get_strain_id):
            seq = final_strain_seqs[strain]
            fout.write(f">{strain}_assembled\n")
            for i in range(0, len(seq), 80):
                fout.write(seq[i:i + 80] + "\n")

    print(f"[*] Haplotype reconstruction completed: {len(final_strain_seqs)}/{len(raw_strain_seqs)} strains retained -> {out_fasta}")


if __name__ == "__main__":
    main()