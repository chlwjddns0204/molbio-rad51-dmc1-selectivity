"""공통 스타일 — dataviz 검증 팔레트(slot 1-3) 사용."""
import matplotlib as mpl
import matplotlib.pyplot as plt

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
TEXT, TEXT2, GRID = "#191919", "#666666", "#d9d9d9"
GROUP_COLORS = {"A_PPI_FxxA": BLUE, "B_filament": ORANGE, "C_control": AQUA}
GROUP_LABELS = {"A_PPI_FxxA": "A: PPI interface (FxxA)",
                "B_filament": "B: filament / ssDNA",
                "C_control":  "C: control"}

def apply():
    mpl.rcParams.update({
        "figure.dpi": 150, "savefig.dpi": 300,
        "savefig.bbox": "tight", "figure.facecolor": "white",
        "axes.facecolor": "white", "axes.edgecolor": TEXT2,
        "axes.linewidth": 0.8, "axes.labelcolor": TEXT,
        "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlelocation": "left",
        "axes.labelsize": 10, "axes.spines.top": False, "axes.spines.right": False,
        "xtick.color": TEXT2, "ytick.color": TEXT2,
        "xtick.labelsize": 9, "ytick.labelsize": 9,
        "grid.color": GRID, "grid.linewidth": 0.6,
        "legend.frameon": False, "legend.fontsize": 9,
        "font.family": "DejaVu Sans", "font.size": 10,
    })

def note(ax, text="in silico prediction", y=-0.16):
    ax.annotate(text, xy=(1, y), xycoords="axes fraction",
                ha="right", va="top", fontsize=8, color=TEXT2, style="italic")
