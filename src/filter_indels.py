import sys
import os

if len(sys.argv) < 3:
    print(
        "Usage: python filter_indels.py "
        "<input_indels.txt> "
        "<output_file> "
        "[frequency_threshold] "
        "[min_count] "
        "[max_indels]"
    )
    print(
        "Example: python filter_indels.py "
        "ReVITA_indels.txt "
        "ReVITA_filtered_indels.txt "
        "0.12 5 16"
    )
    sys.exit(1)

input_file = sys.argv[1]
output_file = sys.argv[2]

if len(sys.argv) > 3:
    try:
        threshold = float(sys.argv[3])
    except ValueError:
        threshold = None
else:
    threshold = None

min_count = int(sys.argv[4]) if len(sys.argv) > 4 else 5
max_indels = int(sys.argv[5]) if len(sys.argv) > 5 else 16


def filter_real_indels(indel_file, output_file, frequency_threshold=None, min_count=5, max_indels=16):
    if not os.path.exists(indel_file):
        print(f"Error: Input file {indel_file} does not exist!")
        sys.exit(1)

    if frequency_threshold is None:
        threshold_file = indel_file.replace("_indels.txt", "_indel_threshold.txt")

        if os.path.exists(threshold_file):
            with open(threshold_file, 'r') as f:
                frequency_threshold = float(f.read().strip())
        else:
            frequency_threshold = 0.12

    filtered_indels = []
    filtered_positions = set()

    current_del_seq = None
    current_del_count = None
    current_del_start = None
    current_del_total_reads = None
    prev_pos = None

    with open(indel_file, 'r') as f:
        next(f)

        for line in f:
            fields = line.strip().split('\t')

            if len(fields) < 6:
                continue

            pos = int(fields[0])
            deletions = fields[1].split() if fields[1] != '' else []
            insertions = fields[2].split() if fields[2] != '' else []
            total_reads = int(fields[5])

            if deletions:
                found_valid_deletion = False

                for del_item in deletions:
                    if '(' not in del_item or ')' not in del_item:
                        continue

                    seq = del_item.split('(')[0][1:]
                    count = int(del_item.split('(')[1].split(')')[0])
                    frequency = count / total_reads if total_reads > 0 else 0

                    if frequency >= frequency_threshold and count >= min_count:
                        found_valid_deletion = True

                        if (current_del_seq is None or
                                seq != current_del_seq or
                                count != current_del_count or
                                (prev_pos is not None and pos != prev_pos + 1)):

                            if current_del_start is not None:
                                filtered_indels.append((
                                    current_del_start,
                                    'Deletion',
                                    current_del_seq,
                                    current_del_count,
                                    current_del_count / current_del_total_reads,
                                    current_del_total_reads
                                ))

                            current_del_seq = seq
                            current_del_count = count
                            current_del_start = pos
                            current_del_total_reads = total_reads

                        prev_pos = pos
                        break

                if not found_valid_deletion:
                    if current_del_start is not None:
                        filtered_indels.append((
                            current_del_start,
                            'Deletion',
                            current_del_seq,
                            current_del_count,
                            current_del_count / current_del_total_reads,
                            current_del_total_reads
                        ))

                    current_del_seq = None
                    current_del_count = None
                    current_del_start = None
                    current_del_total_reads = None
                    prev_pos = None

            else:
                if current_del_start is not None:
                    filtered_indels.append((
                        current_del_start,
                        'Deletion',
                        current_del_seq,
                        current_del_count,
                        current_del_count / current_del_total_reads,
                        current_del_total_reads
                    ))

                current_del_seq = None
                current_del_count = None
                current_del_start = None
                current_del_total_reads = None
                prev_pos = None

            for ins_item in insertions:
                if '(' not in ins_item or ')' not in ins_item:
                    continue

                seq = ins_item.split('(')[0][1:]
                count = int(ins_item.split('(')[1].split(')')[0])
                frequency = count / total_reads if total_reads > 0 else 0

                if frequency >= frequency_threshold and count >= min_count:
                    if current_del_start is not None:
                        filtered_indels.append((
                            current_del_start,
                            'Deletion',
                            current_del_seq,
                            current_del_count,
                            current_del_count / current_del_total_reads,
                            current_del_total_reads
                        ))

                        current_del_seq = None
                        current_del_count = None
                        current_del_start = None
                        current_del_total_reads = None

                    filtered_indels.append((
                        pos,
                        'Insertion',
                        seq,
                        count,
                        frequency,
                        total_reads
                    ))

                    prev_pos = None
                    break

        if current_del_start is not None:
            filtered_indels.append((
                current_del_start,
                'Deletion',
                current_del_seq,
                current_del_count,
                current_del_count / current_del_total_reads,
                current_del_total_reads
            ))

    if len(filtered_indels) > max_indels:
        filtered_indels.sort(key=lambda x: (-x[4], x[0]))
        filtered_indels = filtered_indels[:max_indels]

    filtered_indels.sort(key=lambda x: x[0])

    final_filtered_indels = []
    for indel in filtered_indels:
        pos, var_type, seq, count, freq, total_reads = indel
        if not (freq < 0.3 and count < 170):
            final_filtered_indels.append(indel)
            filtered_positions.add(pos)

    with open(output_file, 'w') as out:
        out.write("Position\tType\tSequence\tCount\tFrequency\tTotalReads\n")
        for item in final_filtered_indels:
            pos, var_type, seq, count, freq, total_reads = item
            out.write(
                f"{pos}\t"
                f"{var_type}\t"
                f"{seq}\t"
                f"{count}\t"
                f"{freq:.4f}\t"
                f"{total_reads}\n"
            )

    final_indels_file = output_file.replace(
        "_filtered_indels.txt",
        "_final_indels.txt"
    )

    with open(final_indels_file, 'w') as final_out:
        final_out.write(
            ' '.join(map(str, sorted(filtered_positions))) + '\n'
        )

    return final_indels_file


def load_snv_positions(snv_file):
    snv_positions = set()

    with open(snv_file, 'r') as f:
        for line in f:
            line = line.strip()

            if not line or line.startswith('#'):
                continue

            if (line.startswith("Zero") or
                    line.startswith("A small") or
                    line.startswith("No SNV")):
                continue

            for item in line.split():
                try:
                    snv_positions.add(int(item))
                except ValueError:
                    continue

    return snv_positions


def merge_files(final_indels_file, snv_file, output_file):
    if not os.path.exists(final_indels_file):
        print(f"Error: File {final_indels_file} does not exist!")
        sys.exit(1)

    if not os.path.exists(snv_file):
        print(f"Error: File {snv_file} does not exist!")
        sys.exit(1)

    final_positions = set()
    with open(final_indels_file, 'r') as final_in:
        content = final_in.read().strip()
        if content:
            for item in content.split():
                try:
                    final_positions.add(int(item))
                except ValueError:
                    continue

    snv_positions = load_snv_positions(snv_file)
    merged_positions = sorted(final_positions.union(snv_positions))

    with open(output_file, 'w') as out:
        out.write(' '.join(map(str, merged_positions)) + '\n')

    print(
        f"[*] Indel filtering & merging completed: "
        f"{len(snv_positions)} SNV sites, {len(final_positions)} indel sites -> "
        f"{len(merged_positions)} merged variant sites."
    )


if __name__ == "__main__":
    final_indels_file = filter_real_indels(
        input_file,
        output_file,
        threshold,
        min_count,
        max_indels
    )

    snv_file = output_file.replace(
        "_filtered_indels.txt",
        "_snv.txt"
    )

    snv_indels_file = output_file.replace(
        "_filtered_indels.txt",
        "_snv_indels.txt"
    )

    merge_files(
        final_indels_file,
        snv_file,
        snv_indels_file
    )