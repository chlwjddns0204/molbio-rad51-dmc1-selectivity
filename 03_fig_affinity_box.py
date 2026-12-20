"""그림 3: Boltz-2 예측 친화도 박스플롯 — 기존 저해제에 RAD51/DMC1 선택성이 없음을 입증.
입력: data/affinity.csv (없으면 data/affinity_DUMMY.csv)
출력: figures/fig3_affinity_box.png
"""
import os, sys
import numpy as np, pandas as pd, matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from _style import apply, note, TEXT, TEXT2, GROUP_COLORS, GROUP_LABELS

apply()
src = "data/affinity.csv" if os.path.exists("data/affinity.csv") else "data/affinity_DUMMY.csv"
if "DUMMY" in src: print("⚠ 더미 데이터 사용 중:", src)
df = pd.read_csv(src).dropna(subset=["affinity_pred_value"])

targets = ["RAD51", "DMC1"]
data = [df.loc[df.target == t, "affinity_pred_value"].values for t in targets]

fig, ax = plt.subplots(figsize=(6.4, 4.4))
bp = ax.boxplot(data, positions=[0, 1], widths=0.45, patch_artist=True,
                showfliers=False, medianprops=dict(color=TEXT, lw=2),
                boxprops=dict(facecolor="#f2f2f2", edgecolor=TEXT2, lw=1),
                whiskerprops=dict(color=TEXT2), capprops=dict(color=TEXT2),
                )

rng = np.random.default_rng(0)
for i, t in enumerate(targets):
    sub = df[df.target == t]
    jitter = rng.uniform(-0.13, 0.13, len(sub))
    ax.scatter(i + jitter, sub["affinity_pred_value"],
               c=[GROUP_COLORS[g] for g in sub["group"]], s=55,
               edgecolor="white", linewidth=1.5, zorder=3)
    med = np.median(sub["affinity_pred_value"])
    ax.text(i + 0.30, med, f"median {med:.2f}", va="center", ha="left",
            fontsize=9, color=TEXT, fontweight="bold")

ax.set_xticks([0, 1]); ax.set_xticklabels(targets)
ax.set_xlim(-0.55, 1.8)
ax.set_ylabel("predicted binding affinity (kcal/mol)\nmore negative = stronger binding ↑")
ax.invert_yaxis()
ax.set_title("Known RAD51 modulators: no overall selectivity between the two recombinases", pad=10, fontsize=10.5)
ax.yaxis.grid(True); ax.set_axisbelow(True)
handles = [plt.Line2D([], [], marker="o", ls="", mfc=c, mec="white", ms=8)
           for c in GROUP_COLORS.values()]
ax.legend(handles, list(GROUP_LABELS.values()), loc="upper center",
          bbox_to_anchor=(0.5, -0.10), ncol=3, fontsize=8)
note(ax, "in silico prediction · Boltz-2", y=-0.3)
fig.savefig("figures/fig3_affinity_box.png")
print("saved figures/fig3_affinity_box.png")
