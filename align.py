from Bio import SeqIO
from Bio.Align import PairwiseAligner


def read_sequences(file):
    records = list(SeqIO.parse(file, "fasta"))
    if len(records) < 2:
        raise ValueError("FASTA must contain at least 2 sequences")
    return records[0].id, str(records[0].seq), records[1].id, str(records[1].seq)


def global_alignment(seq1, seq2):
    aligner = PairwiseAligner()
    aligner.mode = 'global'
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -2
    aligner.extend_gap_score = -1
    alignments = aligner.align(seq1, seq2)
    return alignments[0]


def local_alignment(seq1, seq2):
    aligner = PairwiseAligner()
    aligner.mode = 'local'
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -2
    aligner.extend_gap_score = -1
    alignments = aligner.align(seq1, seq2)
    return alignments[0]


def save_results(filename, id1, id2, global_align, local_align):
    with open(filename, "w") as f:
        f.write(f"Sequence 1: {id1}\n")
        f.write(f"Sequence 2: {id2}\n\n")

        f.write("=== GLOBAL ALIGNMENT ===\n")
        f.write(str(global_align))
        f.write(f"\nScore: {global_align.score}\n\n")

        f.write("=== LOCAL ALIGNMENT ===\n")
        f.write(str(local_align))
        f.write(f"\nScore: {local_align.score}\n")


if __name__ == "__main__":
    fasta_file = "sequences.fasta"

    id1, seq1, id2, seq2 = read_sequences(fasta_file)

    global_align = global_alignment(seq1, seq2)
    local_align = local_alignment(seq1, seq2)

    print(f"Sequence 1: {id1}")
    print(f"Sequence 2: {id2}\n")

    print("GLOBAL ALIGNMENT:\n")
    print(global_align)
    print("Score:", global_align.score)

    print("\nLOCAL ALIGNMENT:\n")
    print(local_align)
    print("Score:", local_align.score)

    save_results("results.txt", id1, id2, global_align, local_align)

    print("\nResults saved to results.txt")
