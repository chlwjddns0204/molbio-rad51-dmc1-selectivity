"""그림 4: RAD51 vs DMC1 선택성 산점도 — 대각선에 몰리면 선택성 없음.
입력: data/affinity.csv (없으면 data/affinity_DUMMY.csv)
출력: figures/fig4_selectivity_scatter.png
"""
import os, sys
import numpy as np, pandas as pd, matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from _style import apply, note, TEXT, TEXT2, GROUP_COLORS, GROUP_LABELS

apply()
src = "data/affinity.csv" if os.path.exists("data/affinity.csv") else "data/affinity_DUMMY.csv"
if "DUMMY" in src: print("⚠ 더미 데이터 사용 중:", src)
df = pd.read_csv(src).dropna(subset=["affinity_pred_value"])
w = df.pivot_table(index=["ligand_id", "ligand_name", "group", "MW"],
                   columns="target", values="affinity_pred_value").reset_index()
w["delta"] = w["DMC1"] - w["RAD51"]

fig, ax = plt.subplots(figsize=(5.8, 5.4))
lo = min(w.RAD51.min(), w.DMC1.min()) - 0.4
hi = max(w.RAD51.max(), w.DMC1.max()) + 0.4
ax.plot([lo, hi], [lo, hi], color=TEXT2, lw=1, ls="--", zorder=0)
ax.fill_between([lo, hi], [lo, hi], hi, color="#257de0", alpha=0.05, zorder=0)
ax.text(lo + (hi-lo)*0.20, lo + (hi-lo)*0.20, "y = x  (no selectivity)", ha="center",
        va="bottom", fontsize=8, color=TEXT2, style="italic", rotation=45,
        rotation_mode="anchor", transform_rotates_text=True)
ax.text(lo + 0.12, hi - 0.12, "RAD51-selective region\n(stronger on RAD51, weaker on DMC1)", ha="left", va="top",
        fontsize=8, color="#257de0", style="italic")

sizes = 30 + (w["MW"] - w["MW"].min()) / (w["MW"].max() - w["MW"].min()) * 220
ax.scatter(w.RAD51, w.DMC1, s=sizes, c=[GROUP_COLORS[g] for g in w.group],
           edgecolor="white", linewidth=1.5, zorder=3)
for _, r in w.iterrows():
    if True:
        right = r.RAD51 > (lo + hi) / 2
        ax.annotate(r.ligand_name, (r.RAD51, r.DMC1),
                    xytext=(-7 if right else 7, 7), textcoords="offset points",
                    ha="right" if right else "left", fontsize=8, color=TEXT)

ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect("equal")
ax.set_xlabel("RAD51 — predicted affinity (kcal/mol)  ←  stronger")
ax.set_ylabel("DMC1 — predicted affinity (kcal/mol)  ←  stronger")
ax.set_title("Only CAM833 leaves the diagonal — and still binds DMC1", pad=10, fontsize=10.5)
ax.grid(True); ax.set_axisbelow(True)
handles = [plt.Line2D([], [], marker="o", ls="", mfc=c, mec="white", ms=8)
           for c in GROUP_COLORS.values()]
ax.legend(handles, list(GROUP_LABELS.values()), loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3, fontsize=8)
note(ax, "in silico prediction · Boltz-2 · marker size ∝ molecular weight", y=-0.33)
fig.savefig("figures/fig4_selectivity_scatter.png")
print("saved figures/fig4_selectivity_scatter.png")
