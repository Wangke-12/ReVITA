import sys
import pysam
import numpy as np


def load_reference_fasta(file_ref):
    with open(file_ref, 'r') as f:
        ref_seq = ''
        for line in f:
            if not line.startswith('>'):
                ref_seq += line.strip()
    return ref_seq


def get_deleted_sequence(ref_seq, pos, del_len):
    start = pos - 1
    end = start + del_len
    if end <= len(ref_seq):
        return ref_seq[start:end]
    return "N" * del_len


def main():
    file_in = sys.argv[1]
    file_out = sys.argv[2]
    file_ref = sys.argv[3]

    ref_seq = load_reference_fasta(file_ref)

    bamfile = pysam.AlignmentFile(file_in)
    ref_name = bamfile.references[0]
    length = bamfile.lengths[0]

    a, c, g, t = bamfile.count_coverage(ref_name, quality_threshold=0)

    reads_all = []
    pos_all = []
    indels_info = {}

    for column in bamfile.pileup(ref_name, 0, length, min_base_quality=0, max_depth=5000000):
        pos = column.pos + 1
        reads_all.append(column.n)
        pos_all.append(column.pos)

        if pos not in indels_info:
            indels_info[pos] = {
                "deletions": {},
                "insertions": {}
            }

        for read in column.pileups:
            if read.is_del == 1:
                for op, op_len in read.alignment.cigartuples:
                    if op == 2:
                        del_start = read.alignment.reference_start + 1
                        ref_positions = []
                        current_pos = del_start
                        for cop, cop_len in read.alignment.cigartuples:
                            if cop == 0 or cop == 7 or cop == 8:
                                ref_positions.extend(range(current_pos, current_pos + cop_len))
                                current_pos += cop_len
                            elif cop == 1:
                                current_pos += 0
                            elif cop == 2:
                                if pos in range(current_pos, current_pos + cop_len):
                                    del_seq = get_deleted_sequence(ref_seq, current_pos, cop_len)
                                    del_key = f"{cop_len}:{del_seq}"
                                    indels_info[pos]["deletions"][del_key] = indels_info[pos]["deletions"].get(del_key, 0) + 1
                                current_pos += cop_len
                        break

            elif read.indel > 0 and read.query_position is not None:
                ins_seq = read.alignment.query_sequence[
                    read.query_position + 1:read.query_position + 1 + read.indel
                ]
                if ins_seq not in indels_info[pos]["insertions"]:
                    indels_info[pos]["insertions"][ins_seq] = 0
                indels_info[pos]["insertions"][ins_seq] += 1

    reads_all = np.array(reads_all)
    pos_all = np.array(pos_all)

    with open(file_out, 'w') as f:
        f.write("chrom\tpos\treads_all\tdeletions\tA\tC\tG\tT\n")
        for i in range(len(pos_all)):
            index = pos_all[i]
            depth = reads_all[i]
            pos = index + 1
            if depth > 0:
                deletion = depth - a[index] - c[index] - g[index] - t[index]
                f.write(f"{ref_name}\t{pos}\t{depth}\t{deletion}\t{a[index]}\t{c[index]}\t{g[index]}\t{t[index]}\n")

    indel_file = file_out.replace("_acgt.txt", "_indels_detailed.txt")
    with open(indel_file, 'w') as f_indel:
        f_indel.write("Position\tType\tLength\tSequence\tCount\tRefBase\tTotalReads\n")
        for pos in sorted(indels_info.keys()):
            ref_base = ref_seq[pos - 1] if (pos - 1) < len(ref_seq) else 'N'
            pos_index = pos - 1
            total_reads = reads_all[pos_index] if pos_index < len(reads_all) else 0

            for del_info, count in indels_info[pos]["deletions"].items():
                del_len, del_seq = del_info.split(':', 1)
                f_indel.write(f"{pos}\tDeletion\t{del_len}\t{del_seq}\t{count}\t{ref_base}\t{total_reads}\n")

            for ins_seq, count in indels_info[pos]["insertions"].items():
                ins_len = len(ins_seq)
                f_indel.write(f"{pos}\tInsertion\t{ins_len}\t{ins_seq}\t{count}\t{ref_base}\t{total_reads}\n")

    indel_file = file_out.replace("_acgt.txt", "_indels.txt")
    with open(indel_file, 'w') as f_indel:
        f_indel.write(
            "Position\tDeletions(Count)\tInsertions(Count)\tTotal_Deletions\tTotal_Insertions\tTotal_Reads\n"
        )
        for pos in sorted(indels_info.keys()):
            total_deletions = sum(indels_info[pos]["deletions"].values())
            total_insertions = sum(indels_info[pos]["insertions"].values())

            pos_index = pos - 1
            if pos_index < len(reads_all):
                total_reads = reads_all[pos_index]
            else:
                total_reads = 0

            del_items = []
            for del_info, count in sorted(indels_info[pos]["deletions"].items(),
                                          key=lambda x: (-int(x[0].split(':')[0]), x[0].split(':')[1])):
                del_len, del_seq = del_info.split(':', 1)
                del_items.append(f"D{del_seq}({count})")

            ins_items = []
            for ins_seq, count in sorted(indels_info[pos]["insertions"].items(),
                                         key=lambda x: (-len(x[0]), x[0])):
                ins_items.append(f"I{ins_seq}({count})")

            f_indel.write(
                f"{pos}\t{' '.join(del_items)}\t{' '.join(ins_items)}\t{total_deletions}\t{total_insertions}\t{total_reads}\n"
            )

    depth_file = file_out.replace(".txt", "_depth.txt")
    with open(depth_file, 'w') as depth_f:
        total_bases = sum(reads_all)
        depth = total_bases / length
        depth_rounded = round(depth)
        depth_f.write(f"Total_bases: {total_bases}\n")
        depth_f.write(f"Sequencing_depth: {depth_rounded}\n")


if __name__ == "__main__":
    main()