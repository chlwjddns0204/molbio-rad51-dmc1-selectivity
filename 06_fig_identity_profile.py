"""그림 1: RAD51 vs DMC1 국소 서열 동일성 프로파일.

핵심: PhePP 결합 루프(RAD51 174-185)는 양옆의 고도로 보존된 구간 사이에
끼인 '국소 보존 최소점'이다. 전체 동일성 54.3% 대비 이 구간은 25.0%,
바로 위아래 구간은 각각 68.8% / 66.7% 이다.
"""
import os, sys
import numpy as np, matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from Bio import Align
from Bio.Align import substitution_matrices
sys.path.insert(0, os.path.dirname(__file__))
from _style import apply, note, BLUE, ORANGE, AQUA, TEXT, TEXT2

apply()
def rd(p):
    L = open(p).read().splitlines()
    return "".join(x.strip() for x in L[1:] if x.strip())
rad51, dmc1 = rd("data/RAD51_Q06609.fasta"), rd("data/DMC1_Q14565.fasta")

al = Align.PairwiseAligner()
al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score, al.extend_gap_score, al.mode = -11, -1, "local"
aln = al.align(rad51, dmc1)[0]
a, b = str(aln[0]), str(aln[1])

start = aln.aligned[0][0][0]
pos, ident = [], []
i = start
for x, y in zip(a, b):
    if x != "-":
        i += 1
        pos.append(i); ident.append(1 if x == y else 0)
pos, ident = np.array(pos), np.array(ident)
overall = ident.mean() * 100

W = 11
smooth = np.convolve(ident, np.ones(W) / W, mode="same") * 100
def wid(lo, hi):
    m = (pos >= lo) & (pos <= hi)
    return ident[m].mean() * 100

WINS = [(160, 175, "flank\n68.8%" , AQUA),
        (174, 185, "PhePP loop\n25.0%", ORANGE),
        (186, 200, "flank\n66.7%",  AQUA)]

fig, ax = plt.subplots(figsize=(7.6, 4.1))
ax.plot(pos, smooth, color=BLUE, lw=2, zorder=3)
ax.axhline(overall, color=TEXT2, lw=1, ls="--", zorder=1)
ax.text(pos[0] + 3, overall + 2, f"overall identity {overall:.1f}%",
        fontsize=8.5, color=TEXT2, va="bottom")

for lo, hi, lab, c in WINS:
    v = wid(lo, hi)
    ax.add_patch(Rectangle((lo, 0), hi - lo, 105, color=c, alpha=0.18, zorder=2))
    ax.plot([lo, hi], [v, v], color=c, lw=3, solid_capstyle="butt", zorder=4)

ax.annotate("PhePP-binding loop\nRAD51 178-YGLS-181\nDMC1  177-FNVD-180",
            xy=(180, wid(174, 185)), xytext=(214, 92), fontsize=8.8,
            color=TEXT, ha="left", va="top",
            arrowprops=dict(arrowstyle="-|>", color=ORANGE, lw=1.5,
                            connectionstyle="arc3,rad=-0.25"))
ax.text(167, 74, "flank\n68.8%", ha="center", va="bottom", fontsize=8, color=TEXT)
ax.text(193, 72, "flank\n66.7%", ha="center", va="bottom", fontsize=8, color=TEXT)
ax.text(179.5, 28, "25.0%", ha="center", va="bottom", fontsize=8.5,
        color=TEXT, fontweight="bold")

ax.set_xlim(pos[0], pos[-1]); ax.set_ylim(0, 108)
ax.set_xlabel("RAD51 residue number")
ax.set_ylabel(f"local sequence identity (%)\n{W}-residue sliding window")
ax.set_title("The PhePP-binding loop is a conservation minimum between conserved flanks",
             pad=10, fontsize=10.5)
ax.grid(True, axis="y"); ax.set_axisbelow(True)
note(ax, "pairwise local alignment (BLOSUM62) · UniProt Q06609 vs Q14565 · "
         "NCBI blastp: 53.99% identity, 96% query cover, E = 3e-122", y=-0.23)
fig.savefig("figures/fig1_identity_profile.png")
print("saved. windows:", {f"{lo}-{hi}": round(wid(lo, hi), 1) for lo, hi, _, _ in WINS})
