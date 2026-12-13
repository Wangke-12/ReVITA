import sys
import os

if len(sys.argv) != 4:
    print(
        "Usage: python merge_snv_indel.py "
        "<snv_detail.txt> "
        "<filtered_indels.txt> "
        "<output_file>"
    )
    print(
        "Example: python merge_snv_indel.py "
        "ReVITA_snv_detail.txt "
        "ReVITA_filtered_indels.txt "
        "ReVITA_snv_indel_detail.txt"
    )
    sys.exit(1)

snv_detail_file = sys.argv[1]
filtered_indel_file = sys.argv[2]
output_file = sys.argv[3]


def load_snv_details(snv_detail_file):
    if not os.path.exists(snv_detail_file):
        print(f"Error: SNV detail file does not exist: {snv_detail_file}")
        sys.exit(1)

    snv_data = {}

    with open(snv_detail_file, 'r') as f:
        lines = f.readlines()

    if not lines:
        print(f"Error: SNV detail file is empty: {snv_detail_file}")
        sys.exit(1)

    header = lines[0].strip().split('\t')
    required_columns = ['Position', 'Ref', 'Variants']

    for column in required_columns:
        if column not in header:
            print(f"Error: Required column '{column}' not found in {snv_detail_file}")
            sys.exit(1)

    pos_idx = header.index('Position')
    ref_idx = header.index('Ref')
    variants_idx = header.index('Variants')

    for line in lines[1:]:
        line = line.strip()

        if not line:
            continue

        if line.startswith("No SNV") or line.startswith("A small"):
            continue

        parts = line.split('\t')

        if len(parts) <= max(pos_idx, ref_idx, variants_idx):
            continue

        try:
            pos = int(parts[pos_idx])
        except ValueError:
            continue

        ref = parts[ref_idx].strip().upper()
        variants = parts[variants_idx].strip().upper()

        if variants == '':
            variants = '.'

        snv_data[pos] = (ref, variants)

    return snv_data


def load_indel_details(filtered_indel_file):
    if not os.path.exists(filtered_indel_file):
        print(f"Error: Filtered indel file does not exist: {filtered_indel_file}")
        sys.exit(1)

    indel_data = {}

    with open(filtered_indel_file, 'r') as f:
        lines = f.readlines()

    if not lines:
        return indel_data

    header = lines[0].strip().split('\t')

    if 'Position' in header and 'Type' in header and 'Sequence' in header:
        pos_idx = header.index('Position')
        type_idx = header.index('Type')
        seq_idx = header.index('Sequence')
        data_lines = lines[1:]
    else:
        pos_idx = 0
        type_idx = 1
        seq_idx = 2
        data_lines = lines

    for line in data_lines:
        line = line.strip()

        if not line:
            continue

        parts = line.split('\t')

        if len(parts) <= max(pos_idx, type_idx, seq_idx):
            continue

        try:
            pos = int(parts[pos_idx])
        except ValueError:
            continue

        var_type = parts[type_idx].strip()
        sequence = parts[seq_idx].strip().upper()

        if not sequence:
            continue

        if var_type.lower().startswith('d'):
            indel_string = 'D' + sequence
        elif var_type.lower().startswith('i'):
            indel_string = 'I' + sequence
        else:
            indel_string = var_type[:1].upper() + sequence

        if pos not in indel_data:
            indel_data[pos] = []

        if indel_string not in indel_data[pos]:
            indel_data[pos].append(indel_string)

    return indel_data


def merge_snv_indel_details(snv_detail_file, filtered_indel_file, output_file):
    snv_data = load_snv_details(snv_detail_file)
    indel_data = load_indel_details(filtered_indel_file)

    all_positions = sorted(
        set(snv_data.keys()).union(
            set(indel_data.keys())
        )
    )

    with open(output_file, 'w') as f_out:
        f_out.write("Position\tRef\tVariants\tIndels\n")

        for pos in all_positions:
            has_snv = pos in snv_data
            has_indel = pos in indel_data

            if has_snv and has_indel:
                ref, variants = snv_data[pos]
                indels = ','.join(indel_data[pos])
                f_out.write(f"{pos}\t{ref}\t{variants}\t{indels}\n")
            elif has_snv:
                ref, variants = snv_data[pos]
                f_out.write(f"{pos}\t{ref}\t{variants}\t.\n")
            elif has_indel:
                indels = ','.join(indel_data[pos])
                f_out.write(f"{pos}\t-\t.\t{indels}\n")

    both_count = len(set(snv_data.keys()).intersection(set(indel_data.keys())))

    print(
        f"[*] SNV + Indel detail merge completed: "
        f"{len(snv_data)} SNV sites, {len(indel_data)} indel sites "
        f"({both_count} shared) -> {len(all_positions)} total sites -> {output_file}"
    )


if __name__ == "__main__":
    merge_snv_indel_details(
        snv_detail_file,
        filtered_indel_file,
        output_file
    )