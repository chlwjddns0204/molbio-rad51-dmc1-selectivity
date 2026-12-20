"""보고서 삽입용 축소판 그림 — 작은 크기로 넣어도 축 글자가 읽히도록 폰트를 키우고
캔버스를 줄여 다시 렌더링한다. 출력: figures/print/
"""
import os, sys
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from _style import BLUE, ORANGE, AQUA, TEXT, TEXT2, GRID, GROUP_COLORS, GROUP_LABELS

mpl.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 400, "savefig.bbox": "tight",
    "figure.facecolor": "white", "axes.facecolor": "white",
    "axes.edgecolor": TEXT2, "axes.linewidth": 0.7, "axes.labelcolor": TEXT,
    "axes.titlesize": 8.5, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False,
    "xtick.color": TEXT2, "ytick.color": TEXT2, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "grid.color": GRID, "grid.linewidth": 0.5, "legend.frameon": False,
    "legend.fontsize": 7, "font.family": "DejaVu Sans", "font.size": 8,
})
OUT = "figures/print/"

# ── 그림 1: ipTM 2x2
df = pd.read_csv("data/iptm.csv")
order, pos = ["C1", "C2", "C3", "C4"], [0, 0.72, 2.0, 2.72]
lab = {"C1": "RAD51", "C2": "DMC1", "C3": "DMC1", "C4": "RAD51"}
g = df.groupby("combo_id")
m, sd = g["iptm_interface"].mean().reindex(order), g["iptm_interface"].std().reindex(order)
cols = [BLUE if c == "cognate" else ORANGE for c in g["cognate"].first().reindex(order)]
fig, ax = plt.subplots(figsize=(3.7, 2.55))
ax.bar(pos, m, yerr=sd, capsize=2.5, color=cols, width=0.6, edgecolor="white",
       linewidth=1.2, error_kw=dict(ecolor=TEXT2, lw=0.8))
for p, v, s in zip(pos, m, sd):
    ax.text(p, v + s + 0.012, f"{v:.2f}", ha="center", va="bottom", fontsize=7.5,
            color=TEXT, fontweight="bold")
ymax = (m + sd).max()
for a, b in [(0, 1), (2, 3)]:
    x0, x1, y = pos[a], pos[b], ymax * 1.30
    ax.plot([x0, x0, x1, x1], [y - .015, y, y, y - .015], lw=0.8, color=TEXT2)
    ax.text((x0 + x1) / 2, y + .006, f"{m.iloc[a]/m.iloc[b]:.1f}×", ha="center",
            va="bottom", fontsize=7.5, color=TEXT, fontweight="bold")
ax.set_xticks(pos); ax.set_xticklabels([lab[o] for o in order])
for xc, t in [(0.36, "BRCA2 Ex27"), (2.36, "BRCA2 Ex14")]:
    ax.text(xc, -0.17, t, transform=ax.get_xaxis_transform(), ha="center",
            va="top", fontsize=7.5, color=TEXT, fontweight="bold")
ax.set_ylim(0, ymax * 1.60); ax.set_xlim(-0.55, 3.3)
ax.set_ylabel("interface ipTM\n(mean ± SD, n = 5)")
ax.set_title("2×2 cross-prediction reproduces PhePP selectivity", pad=16)
ax.yaxis.grid(True); ax.set_axisbelow(True)
ax.legend([plt.Rectangle((0,0),1,1,color=BLUE), plt.Rectangle((0,0),1,1,color=ORANGE)],
          ["cognate (reported)", "non-cognate"], loc="upper center", ncol=2,
          bbox_to_anchor=(0.5, 1.07), handlelength=1.1, columnspacing=1.0)
fig.savefig(OUT + "p1_iptm.png"); plt.close(fig)

# ── 그림 2: 친화도 박스플롯
a = pd.read_csv("data/affinity.csv")
tg = ["RAD51", "DMC1"]
fig, ax = plt.subplots(figsize=(3.6, 2.7))
ax.boxplot([a.loc[a.target == t, "affinity_kcal_mol"].values for t in tg],
           positions=[0, 1], widths=0.42, patch_artist=True, showfliers=False,
           medianprops=dict(color=TEXT, lw=1.6),
           boxprops=dict(facecolor="#f2f2f2", edgecolor=TEXT2, lw=0.8),
           whiskerprops=dict(color=TEXT2, lw=0.8), capprops=dict(color=TEXT2, lw=0.8))
rng = np.random.default_rng(0)
for i, t in enumerate(tg):
    sub = a[a.target == t]
    ax.scatter(i + rng.uniform(-0.11, 0.11, len(sub)), sub["affinity_kcal_mol"],
               c=[GROUP_COLORS[x] for x in sub["group"]], s=28, edgecolor="white",
               linewidth=0.9, zorder=3)
    med = np.median(sub["affinity_kcal_mol"])
    ax.text(i + 0.26, med, f"median {med:.2f}", va="center", ha="left",
            fontsize=7.5, color=TEXT, fontweight="bold")
ax.set_xticks([0, 1]); ax.set_xticklabels(tg); ax.set_xlim(-0.5, 1.75)
ax.set_ylabel("predicted affinity (kcal/mol)\nmore negative = stronger ↑")
ax.invert_yaxis()
ax.set_title("No overall selectivity between the two recombinases", pad=8)
ax.yaxis.grid(True); ax.set_axisbelow(True)
ax.legend([plt.Line2D([], [], marker="o", ls="", mfc=c, mec="white", ms=5)
           for c in GROUP_COLORS.values()], list(GROUP_LABELS.values()),
          loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=3, handletextpad=0.3,
          columnspacing=0.9)
fig.savefig(OUT + "p2_box.png"); plt.close(fig)

# ── 그림 3: 선택성 산점도
w = a.pivot_table(index=["ligand_name", "group", "MW"], columns="target",
                  values="affinity_kcal_mol").reset_index()
fig, ax = plt.subplots(figsize=(3.5, 3.2))
lo = min(w.RAD51.min(), w.DMC1.min()) - 0.5
hi = max(w.RAD51.max(), w.DMC1.max()) + 0.5
ax.plot([lo, hi], [lo, hi], color=TEXT2, lw=0.8, ls="--", zorder=0)
ax.fill_between([lo, hi], [lo, hi], hi, color=BLUE, alpha=0.05, zorder=0)
ax.text(lo + (hi-lo)*0.19, lo + (hi-lo)*0.19, "y = x (no selectivity)", ha="center",
        va="bottom", fontsize=6.8, color=TEXT2, style="italic", rotation=45,
        rotation_mode="anchor", transform_rotates_text=True)
ax.text(lo + 0.15, hi - 0.15, "RAD51-selective", ha="left", va="top",
        fontsize=7, color=BLUE, style="italic", fontweight="bold")
sizes = 22 + (w.MW - w.MW.min()) / (w.MW.max() - w.MW.min()) * 110
ax.scatter(w.RAD51, w.DMC1, s=sizes, c=[GROUP_COLORS[x] for x in w.group],
           edgecolor="white", linewidth=1.0, zorder=3)
for _, r in w.iterrows():
    right = r.RAD51 > (lo + hi) / 2
    ax.annotate(r.ligand_name, (r.RAD51, r.DMC1), xytext=(-6 if right else 6, 6),
                textcoords="offset points", ha="right" if right else "left",
                fontsize=7, color=TEXT)
ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect("equal")
ax.set_xlabel("RAD51 — predicted affinity (kcal/mol)")
ax.set_ylabel("DMC1 — predicted affinity (kcal/mol)")
ax.set_title("Only CAM833 leaves the diagonal", pad=8)
ax.grid(True); ax.set_axisbelow(True)
fig.savefig(OUT + "p3_scatter.png"); plt.close(fig)
print("print figures saved")

# ── 그림 2 (2패널 합본): A 박스플롯 + B 선택성 산점도
fig, (axA, axB) = plt.subplots(1, 2, figsize=(7.0, 3.05),
                               gridspec_kw={"width_ratios": [1.05, 1.0], "wspace": 0.38})
# A
axA.boxplot([a.loc[a.target == t, "affinity_kcal_mol"].values for t in tg],
            positions=[0, 1], widths=0.42, patch_artist=True, showfliers=False,
            medianprops=dict(color=TEXT, lw=1.6),
            boxprops=dict(facecolor="#f2f2f2", edgecolor=TEXT2, lw=0.8),
            whiskerprops=dict(color=TEXT2, lw=0.8), capprops=dict(color=TEXT2, lw=0.8))
rng = np.random.default_rng(0)
for i, t in enumerate(tg):
    sub = a[a.target == t]
    axA.scatter(i + rng.uniform(-0.11, 0.11, len(sub)), sub["affinity_kcal_mol"],
                c=[GROUP_COLORS[x] for x in sub["group"]], s=26, edgecolor="white",
                linewidth=0.9, zorder=3)
    med = np.median(sub["affinity_kcal_mol"])
    dx, ha = (-0.30, "right") if i == 0 else (0.30, "left")
    axA.text(i + dx, med, f"median\n{med:.2f}", va="center", ha=ha,
             fontsize=6.8, color=TEXT, fontweight="bold", linespacing=1.1)
axA.set_xticks([0, 1]); axA.set_xticklabels(tg); axA.set_xlim(-0.88, 1.88)
axA.set_ylabel("predicted affinity (kcal/mol)\nmore negative = stronger ↑")
axA.invert_yaxis(); axA.yaxis.grid(True); axA.set_axisbelow(True)
axA.set_title("A  No overall selectivity", pad=6)
axA.legend([plt.Line2D([], [], marker="o", ls="", mfc=c, mec="white", ms=5)
            for c in GROUP_COLORS.values()], ["A: PPI (FxxA)", "B: filament", "C: control"],
           loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3,
           handletextpad=0.25, columnspacing=0.7, fontsize=6.5)
# B
axB.plot([lo, hi], [lo, hi], color=TEXT2, lw=0.8, ls="--", zorder=0)
axB.fill_between([lo, hi], [lo, hi], hi, color=BLUE, alpha=0.05, zorder=0)
axB.text(lo + (hi-lo)*0.19, lo + (hi-lo)*0.19, "y = x (no selectivity)", ha="center",
         va="bottom", fontsize=6.3, color=TEXT2, style="italic", rotation=45,
         rotation_mode="anchor", transform_rotates_text=True)
axB.text(lo + 0.15, hi - 0.15, "RAD51-selective", ha="left", va="top",
         fontsize=6.8, color=BLUE, style="italic", fontweight="bold")
axB.scatter(w.RAD51, w.DMC1, s=20 + (w.MW - w.MW.min()) / (w.MW.max() - w.MW.min()) * 95,
            c=[GROUP_COLORS[x] for x in w.group], edgecolor="white", linewidth=1.0, zorder=3)
for _, r in w.iterrows():
    right = r.RAD51 > (lo + hi) / 2
    axB.annotate(r.ligand_name, (r.RAD51, r.DMC1), xytext=(-5 if right else 5, 5),
                 textcoords="offset points", ha="right" if right else "left",
                 fontsize=6.5, color=TEXT)
axB.set_xlim(lo, hi); axB.set_ylim(lo, hi); axB.set_aspect("equal")
axB.set_xlabel("RAD51 — predicted affinity (kcal/mol)")
axB.set_ylabel("DMC1 — predicted affinity (kcal/mol)")
axB.set_title("B  Only CAM833 leaves the diagonal", pad=6)
axB.grid(True); axB.set_axisbelow(True)
fig.savefig(OUT + "p23_combined.png"); plt.close(fig)
print("combined panel saved")

# ── 그림 1(복원): RAD51/DMC1 국소 서열 동일성 프로파일
from matplotlib.patches import Rectangle
from Bio import Align
from Bio.Align import substitution_matrices
def _rd(path):
    L = open(path).read().splitlines()
    return "".join(x.strip() for x in L[1:] if x.strip())
r51, dm1 = _rd("data/RAD51_Q06609.fasta"), _rd("data/DMC1_Q14565.fasta")
al = Align.PairwiseAligner(); al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score, al.extend_gap_score, al.mode = -11, -1, "local"
aln = al.align(r51, dm1)[0]
sa, sb = str(aln[0]), str(aln[1])
idx = aln.aligned[0][0][0]
pos, ident = [], []
for x, y in zip(sa, sb):
    if x != "-":
        idx += 1; pos.append(idx); ident.append(1 if x == y else 0)
pos, ident = np.array(pos), np.array(ident)
overall = ident.mean() * 100
W = 11
smooth = np.convolve(ident, np.ones(W) / W, mode="same") * 100
def wid(a_, b_):
    m = (pos >= a_) & (pos <= b_); return ident[m].mean() * 100

fig, ax = plt.subplots(figsize=(4.4, 2.35))
ax.plot(pos, smooth, color=BLUE, lw=1.4, zorder=3)
ax.axhline(overall, color=TEXT2, lw=0.8, ls="--", zorder=1)
ax.text(pos[0] + 4, overall + 2.5, f"overall {overall:.1f}%", fontsize=6.8,
        color=TEXT2, va="bottom")
for a_, b_, c_ in [(160, 175, AQUA), (174, 185, ORANGE), (186, 200, AQUA)]:
    ax.add_patch(Rectangle((a_, 0), b_ - a_, 116, color=c_, alpha=0.18, zorder=2))
    ax.plot([a_, b_], [wid(a_, b_)] * 2, color=c_, lw=2.2, solid_capstyle="butt", zorder=4)
ax.annotate("PhePP loop\nRAD51 178-YGLS-181\nDMC1  177-FNVD-180",
            xy=(181, wid(174, 185)), xytext=(216, 105), fontsize=6.8, color=TEXT,
            ha="left", va="top", linespacing=1.25,
            arrowprops=dict(arrowstyle="-|>", color=ORANGE, lw=1.1,
                            connectionstyle="arc3,rad=-0.25"))
ax.text(167, 75, "69%", ha="center", fontsize=6.8, color=TEXT)
ax.text(193, 73, "67%", ha="center", fontsize=6.8, color=TEXT)
ax.text(179.5, 29, "25%", ha="center", fontsize=7.2, color=TEXT, fontweight="bold")
from matplotlib.lines import Line2D
from matplotlib.patches import Patch as _Patch
ax.legend(handles=[_Patch(facecolor=ORANGE, alpha=0.18, label="PhePP loop (174-185)"),
                   _Patch(facecolor=AQUA, alpha=0.18, label="flanking regions"),
                   Line2D([0],[0], color=TEXT2, lw=0.8, ls="--", label="overall identity")],
          loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, fontsize=6.4,
          frameon=False, handlelength=1.6, columnspacing=1.4, handletextpad=0.5)
ax.set_xlim(pos[0], pos[-1]); ax.set_ylim(0, 118)
ax.set_xlabel("RAD51 residue number")
ax.set_ylabel(f"local identity (%)\n{W}-residue window")
ax.set_title("PhePP loop is a conservation minimum between conserved flanks", pad=18)
ax.grid(True, axis="y"); ax.set_axisbelow(True)
fig.savefig(OUT + "p0_identity.png"); plt.close(fig)
print("identity profile saved")
