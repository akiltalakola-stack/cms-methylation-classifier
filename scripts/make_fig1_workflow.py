"""
Figure 1: Study workflow for CMS methylation classifier paper.
Clean publication-ready flowchart.
"""
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

fig, ax = plt.subplots(figsize=(14, 9), dpi=150)
ax.set_xlim(0, 14)
ax.set_ylim(0, 9)
ax.axis("off")

# Color palette
NAVY = "#1E3A5F"
TEAL = "#2E86AB"
AMBER = "#D97706"
GREEN = "#059669"
BG = "#F3F4F6"
TEXT_DARK = "#111827"
TEXT_MUTED = "#4B5563"

def box(x, y, w, h, title, body, color=NAVY, text_color="white", body_color=None):
    """Draw a rounded rectangle box with a bold title and body text."""
    box = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.02,rounding_size=0.15",
        linewidth=0, facecolor=color
    )
    ax.add_patch(box)
    ax.text(x + w/2, y + h - 0.32, title,
            ha="center", va="top", fontsize=11, fontweight="bold",
            color=text_color)
    ax.text(x + w/2, y + h - 0.8, body,
            ha="center", va="top", fontsize=9,
            color=body_color if body_color else text_color)

def arrow(x1, y1, x2, y2, color=TEAL, style="-|>"):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle=style, color=color, lw=2))

# ---- Title ----
ax.text(7, 8.6, "Figure 1. Study workflow",
        ha="center", va="center", fontsize=14, fontweight="bold",
        color=TEXT_DARK)

# ---- Row 1: Data sources ----
box(0.5, 6.8, 4.0, 1.4,
    "TCGA COAD + READ",
    "n = 318 primary tumors\nIllumina 450K methylation\n+ STAR counts RNA-seq",
    color=NAVY)

box(9.5, 6.8, 4.0, 1.4,
    "Colonomics (GSE48684)",
    "n = 76 colon tumors\nIllumina 450K methylation\n(external validation)",
    color=NAVY)

# ---- Row 2: SSP labeling ----
box(0.5, 4.7, 4.0, 1.5,
    "CMS labeling (SSP)",
    "Single Sample Predictor\nfrom CMSclassifier\nn = 318 labeled tumors",
    color=TEAL)

box(9.5, 4.7, 4.0, 1.5,
    "CMS labels",
    "Published Colonomics\nCMS assignments",
    color=TEAL)

# Arrows row 1 -> row 2
arrow(2.5, 6.8, 2.5, 6.25, color=TEAL)
arrow(11.5, 6.8, 11.5, 6.25, color=TEAL)

# ---- Row 3: ComBat batch correction (spans both) ----
box(2.5, 3.3, 9.0, 1.2,
    "ComBat batch correction (sva)",
    "Integrate TCGA + Colonomics methylation across cohorts\nVariance filter SD > 0.05, parametric priors",
    color=AMBER)

arrow(2.5, 4.7, 4.5, 4.5, color=AMBER)
arrow(11.5, 4.7, 9.5, 4.5, color=AMBER)

# ---- Row 4: Train / Test split ----
box(0.5, 1.5, 4.0, 1.4,
    "Training",
    "TCGA 80% (n = 254)\nMultinomial elastic net\nalpha = 0.6\nCMS3 class weight 1.25",
    color=GREEN)

box(5.0, 1.5, 4.0, 1.4,
    "Internal test",
    "TCGA 20% held out\nn = 64\nStratified by CMS",
    color=GREEN)

box(9.5, 1.5, 4.0, 1.4,
    "External test",
    "Colonomics\nn = 76\nIndependent cohort",
    color=GREEN)

arrow(4.0, 3.3, 2.5, 2.9, color=GREEN)
arrow(7.0, 3.3, 7.0, 2.9, color=GREEN)
arrow(10.0, 3.3, 11.5, 2.9, color=GREEN)

# ---- Row 5: Outputs ----
box(2.5, 0.1, 9.0, 1.0,
    "Evaluation",
    "Per-class sensitivity, specificity, PPV  |  ROC/AUC  |  top discriminative CpGs  |  benchmark vs Van den Berg 2021",
    color=TEXT_DARK)

arrow(2.5, 1.5, 3.5, 1.1, color=TEXT_DARK)
arrow(7.0, 1.5, 7.0, 1.1, color=TEXT_DARK)
arrow(11.5, 1.5, 10.5, 1.1, color=TEXT_DARK)

plt.tight_layout()
out = "/home/claude/cms-methylation-classifier/figures/fig1_workflow.png"
plt.savefig(out, dpi=200, bbox_inches="tight", facecolor="white")
print(f"Wrote {out}")
