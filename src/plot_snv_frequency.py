#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import csv
import math
import sys
import numpy as np
from scipy.signal import find_peaks

if len(sys.argv) != 3:
    raise SystemExit("Usage: python plot_snv_frequency.py <snv_detail.txt> <output_prefix>")

snv_detail_file = sys.argv[1]
output_prefix = sys.argv[2]


def create_overlapping_bins():
    step = 0.01
    overlap = 0.005
    bin_width = 0.01
    num_bins = int((1.0 - step) / (step - overlap)) + 1
    bins = []
    for i in range(num_bins):
        start = i * (step - overlap)
        end = min(start + bin_width, 1.0)
        bins.append((start, end))
        if end >= 1.0:
            break
    return bins


def find_optimal_threshold(counts, bins):
    peaks, _ = find_peaks(counts, height=5, prominence=5)
    if len(peaks) > 0:
        peak_midpoints = np.asarray([(bins[p][0] + bins[p][1]) / 2 for p in peaks])
        low_freq_peaks = peaks[peak_midpoints < 0.5]
        if len(low_freq_peaks) > 0:
            first_low_peak = int(low_freq_peaks[0])
            return (bins[first_low_peak][0] + bins[first_low_peak][1]) / 2
    low_freq_boundary = int(len(bins) * 0.5)
    low_freq_counts = counts[:low_freq_boundary]
    if len(low_freq_counts) > 0:
        max_idx = int(np.argmax(low_freq_counts))
        return (bins[max_idx][0] + bins[max_idx][1]) / 2
    return 0.12


def load_major_variant_frequencies(path):
    frequencies = []
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        data_lines = (line for line in handle if not line.lstrip().startswith("#"))
        reader = csv.DictReader(data_lines, delimiter="\t")
        if not reader.fieldnames or "Variant_Frequencies" not in reader.fieldnames:
            raise ValueError(f"'Variant_Frequencies' column not found in {path}")
        for row in reader:
            value = row.get("Variant_Frequencies")
            if value is None:
                continue
            value = value.strip()
            if value in ("", "."):
                continue
            try:
                frequency = float(value.split(",", 1)[0].strip())
            except (ValueError, IndexError):
                continue
            if math.isfinite(frequency) and 0 <= frequency <= 1:
                frequencies.append(frequency)
    return np.asarray(frequencies, dtype=float)


def calculate_indel_threshold(snv_detail_file, output_prefix):
    try:
        variant_frequencies = load_major_variant_frequencies(snv_detail_file)
    except (OSError, ValueError, csv.Error) as exc:
        print(f"[!] Cannot read valid SNV frequencies ({exc}); using the pipeline default threshold 0.12.")
        variant_frequencies = np.asarray([], dtype=float)
    if len(variant_frequencies) == 0:
        indel_threshold = 0.12
        print("[!] No valid SNV variant frequencies; using the pipeline default threshold 0.12.")
    else:
        bins = create_overlapping_bins()
        sorted_frequencies = np.sort(variant_frequencies)
        counts = np.zeros(len(bins), dtype=np.int64)
        for i, (start, end) in enumerate(bins):
            left = np.searchsorted(sorted_frequencies, start, side="left")
            side = "right" if i == len(bins) - 1 else "left"
            right = np.searchsorted(sorted_frequencies, end, side=side)
            counts[i] = right - left
        threshold = find_optimal_threshold(counts, bins)
        indel_threshold = threshold if threshold * 1.7 >= 0.3 else threshold * 1.7
    threshold_file = f"{output_prefix}_indel_threshold.txt"
    with open(threshold_file, "w", encoding="utf-8") as handle:
        handle.write(f"{indel_threshold:.3f}")
    print(f"[*] Step 4 completed: {len(variant_frequencies)} valid SNVs; indel threshold={indel_threshold:.3f}")
    return indel_threshold


if __name__ == "__main__":
    calculate_indel_threshold(snv_detail_file, output_prefix)
