import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import sys
import os
from matplotlib.ticker import MaxNLocator
from scipy.signal import find_peaks

if len(sys.argv) != 3:
    print("Usage: python plot_snv_frequency.py <snv_detail.txt> <output_prefix>")
    sys.exit(1)

snv_detail_file = sys.argv[1]
output_prefix = sys.argv[2]


def create_overlapping_bins():
    step = 0.01
    overlap = 0.005
    bin_width = step

    num_bins = int((1.0 - step) / (step - overlap)) + 1

    bins = []
    for i in range(num_bins):
        start = i * (step - overlap)
        end = start + bin_width
        if end > 1.0:
            end = 1.0

        bins.append((start, end))

        if end >= 1.0:
            break

    return bins


def find_optimal_threshold(counts, bins):
    peaks, properties = find_peaks(counts, height=5, prominence=5)

    if len(peaks) > 0:
        peak_midpoints = np.array([
            (bins[p][0] + bins[p][1]) / 2
            for p in peaks
        ])

        low_freq_peaks = peaks[peak_midpoints < 0.5]

        if len(low_freq_peaks) > 0:
            first_low_peak = low_freq_peaks[0]
            return (bins[first_low_peak][0] + bins[first_low_peak][1]) / 2

    low_freq_boundary = int(len(bins) * 0.5)
    low_freq_counts = counts[:low_freq_boundary]

    if len(low_freq_counts) > 0:
        max_idx = np.argmax(low_freq_counts)
        return (bins[max_idx][0] + bins[max_idx][1]) / 2

    return 0.12


def extract_major_variant_frequency(value):
    if pd.isna(value):
        return np.nan

    value = str(value).strip()

    if value == '' or value == '.':
        return np.nan

    try:
        first_value = value.split(',')[0].strip()
        return float(first_value)
    except (ValueError, IndexError):
        return np.nan


def plot_snv_frequency(snv_detail_file, output_prefix):
    try:
        df = pd.read_csv(snv_detail_file, sep='\t', comment='#')
    except Exception as e:
        print(f"Error reading SNV detail file: {e}")
        return

    if 'Variant_Frequencies' not in df.columns:
        print("Error: 'Variant_Frequencies' column not found")
        return

    df['Major_Variant_Frequency'] = df['Variant_Frequencies'].apply(
        extract_major_variant_frequency
    )

    variant_frequencies = df['Major_Variant_Frequency'].dropna().values

    if len(variant_frequencies) == 0:
        print("Error: no valid variant frequencies found")
        return

    variant_frequencies = variant_frequencies[
        (variant_frequencies >= 0) &
        (variant_frequencies <= 1)
    ]

    if len(variant_frequencies) == 0:
        print("Error: no valid variant frequencies in range [0, 1]")
        return

    bins = create_overlapping_bins()
    counts = np.zeros(len(bins))
    bin_midpoints = []

    for i, (start, end) in enumerate(bins):
        midpoint = (start + end) / 2
        bin_midpoints.append(midpoint)

        if i == len(bins) - 1:
            counts[i] = np.sum(
                (variant_frequencies >= start) &
                (variant_frequencies <= end)
            )
        else:
            counts[i] = np.sum(
                (variant_frequencies >= start) &
                (variant_frequencies < end)
            )

    threshold = find_optimal_threshold(counts, bins)

    if threshold * 1.7 >= 0.3:
        indel_threshold = threshold
    else:
        indel_threshold = threshold * 1.7

    threshold_file = f"{output_prefix}_indel_threshold.txt"

    with open(threshold_file, 'w') as f:
        f.write(f"{indel_threshold:.3f}")

    plt.figure(figsize=(12, 6))
    ax = plt.gca()

    ax.plot(
        bin_midpoints,
        counts,
        'b-',
        linewidth=2,
        marker='o',
        markersize=5,
        label='SNV Count',
        zorder=3
    )

    ax.scatter(
        bin_midpoints,
        counts,
        color='blue',
        s=30,
        zorder=4
    )

    peaks, _ = find_peaks(
        counts,
        height=5,
        prominence=5
    )

    if len(peaks) > 0:
        ax.plot(
            np.array(bin_midpoints)[peaks],
            np.array(counts)[peaks],
            'rx',
            markersize=10,
            label='Detected Peaks',
            zorder=5
        )

    peak_idx = np.argmin(
        np.abs(np.array(bin_midpoints) - threshold)
    )

    ax.plot(
        bin_midpoints[peak_idx],
        counts[peak_idx],
        'go',
        markersize=10,
        label=f'Selected Minimum Abundance ({threshold:.3f})',
        zorder=6
    )

    ax.set_title(
        'SNV Major Variant Frequency Distribution',
        fontsize=14,
        pad=20
    )

    ax.set_xlabel(
        'Major Variant Frequency',
        fontsize=12
    )

    ax.set_ylabel(
        'SNV Count',
        fontsize=12
    )

    ax.set_xticks(
        np.arange(0, 1.05, 0.05)
    )

    ax.set_xticklabels(
        [f"{x:.2f}" for x in np.arange(0, 1.05, 0.05)],
        rotation=45
    )

    ax.set_xlim(0, 1.0)

    ax.axvline(
        x=indel_threshold,
        color='g',
        linestyle='--',
        label=f'Indel Threshold ({indel_threshold:.3f})'
    )

    ax.legend()
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.grid(True, linestyle='--', alpha=0.6)

    plt.tight_layout()

    output_file = f"{output_prefix}_snv_frequency.png"

    plt.savefig(
        output_file,
        dpi=300,
        bbox_inches='tight'
    )

    plt.close()

    print(
        f"[*] SNV frequency analysis completed "
        f"(threshold={threshold:.3f}, indel_threshold={indel_threshold:.3f}) -> "
        f"{threshold_file}, {output_file}"
    )


if __name__ == "__main__":
    plot_snv_frequency(
        snv_detail_file,
        output_prefix
    )