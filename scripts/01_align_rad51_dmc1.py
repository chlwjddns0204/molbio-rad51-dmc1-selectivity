"""RAD51 vs DMC1 pairwise alignment (local, BLOSUM62) - NCBI blastp 사전 검증용."""
from Bio import Align
from Bio.Align import substitution_matrices

def read_fasta(path):
    lines = open(path).read().splitlines()
    return "".join(l.strip() for l in lines[1:] if l.strip())

rad51 = read_fasta("data/RAD51_Q06609.fasta")
dmc1  = read_fasta("data/DMC1_Q14565.fasta")

aligner = Align.PairwiseAligner()
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aligner.open_gap_score = -11
aligner.extend_gap_score = -1
aligner.mode = "local"

aln = aligner.align(rad51, dmc1)[0]
a, b = aln[0], aln[1]
ident = sum(1 for x, y in zip(a, b) if x == y and x != "-")
sim   = sum(1 for x, y in zip(a, b) if x != "-" and y != "-"
            and aligner.substitution_matrix[x, y] > 0)
algn_len = len(a)

print(f"Alignment length      : {algn_len}")
print(f"Identities            : {ident} ({100*ident/algn_len:.1f}%)")
print(f"Positives (similar)   : {sim} ({100*sim/algn_len:.1f}%)")
print(f"Query cover (RAD51)   : {100*sum(1 for x in a if x!='-')/len(rad51):.1f}%")
print(f"Score                 : {aln.score}")

# PhePP 결합 루프 주변 구간 출력
s = aln.aligned
print("\n--- PhePP-binding loop region ---")
print("RAD51 170-190:", rad51[169:190])
print("DMC1  170-190:", dmc1[169:190])
print("RAD51 178-181:", rad51[177:181], " / DMC1 177-180:", dmc1[176:180])
