"""그림 2: AlphaFold3 2x2 교차 예측 — 펩타이드-수용체 계면 ipTM (방법 검증).

지표 설명:
  수용체를 이량체로 모델링했으므로 전체 ipTM 에는 수용체-수용체 계면이 섞인다.
  따라서 펩타이드 체인(C) 과 수용체 체인(A/B) 사이의 chain_pair_iptm 최댓값을
  '계면 ipTM' 으로 정의하고 이 값을 비교한다.
"""
import os, sys
import numpy as np, pandas as pd, matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from _style import apply, note, BLUE, ORANGE, TEXT, TEXT2

apply()
src = "data/iptm.csv" if os.path.exists("data/iptm.csv") else "data/iptm_DUMMY.csv"
if "DUMMY" in src: print("⚠ 더미 데이터 사용 중:", src)
df = pd.read_csv(src)
col = "iptm_interface" if "iptm_interface" in df.columns else "ipTM"

order  = ["C1", "C2", "C3", "C4"]
pos    = [0, 0.75, 2.05, 2.80]
labels = {"C1": "RAD51", "C2": "DMC1", "C3": "DMC1", "C4": "RAD51"}
g    = df.groupby("combo_id")
mean = g[col].mean().reindex(order)
sd   = g[col].std().reindex(order)
cog  = g["cognate"].first().reindex(order)
cols = [BLUE if c == "cognate" else ORANGE for c in cog]

fig, ax = plt.subplots(figsize=(6.6, 4.3))
ax.bar(pos, mean, yerr=sd, capsize=4, color=cols, width=0.62,
       edgecolor="white", linewidth=2, error_kw=dict(ecolor=TEXT2, lw=1))
for p, m, s in zip(pos, mean, sd):
    ax.text(p, m + s + 0.015, f"{m:.2f}", ha="center", va="bottom",
            fontsize=9.5, color=TEXT, fontweight="bold")

ymax = (mean + sd).max()
for (a, b), lab in [((0, 1), None), ((2, 3), None)]:
    x0, x1 = pos[a], pos[b]
    y = ymax * 1.32
    ax.plot([x0, x0, x1, x1], [y - .02, y, y, y - .02], lw=1, color=TEXT2)
    ratio = mean.iloc[a] / mean.iloc[b]
    ax.text((x0 + x1) / 2, y + .008, f"{ratio:.1f}× higher", ha="center",
            va="bottom", fontsize=9, color=TEXT, fontweight="bold")

ax.set_xticks(pos)
ax.set_xticklabels([labels[o] for o in order])
for xc, txt in [(0.375, "BRCA2 Ex27 peptide"), (2.425, "BRCA2 Ex14 peptide")]:
    ax.text(xc, -0.115, txt, transform=ax.get_xaxis_transform(),
            ha="center", va="top", fontsize=9.5, color=TEXT, fontweight="bold")

ax.set_ylim(0, ymax * 1.52)
ax.set_xlim(-0.6, 3.4)
ax.set_ylabel("interface ipTM  (peptide ↔ recombinase)\nmean ± SD, n = 5 models")
ax.set_title("2×2 cross-prediction reproduces the reported PhePP selectivity", pad=26)
ax.yaxis.grid(True); ax.set_axisbelow(True)
handles = [plt.Rectangle((0, 0), 1, 1, color=BLUE), plt.Rectangle((0, 0), 1, 1, color=ORANGE)]
ax.legend(handles, ["cognate pair (reported)", "non-cognate pair"],
          loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.06))
note(ax, "in silico prediction · AlphaFold3 (AlphaFold Server), receptor modelled as a dimer", y=-0.26)
fig.savefig("figures/fig2_iptm_2x2.png")
print("saved figures/fig2_iptm_2x2.png")
