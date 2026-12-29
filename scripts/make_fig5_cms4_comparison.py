"""
Figure 5: CMS4 sensitivity comparison to Van den Berg 2021.
Shows the main innovation: this classifier clears the 70% clinical biomarker
threshold on both cohorts; Van den Berg does not.
"""
import matplotlib.pyplot as plt
import numpy as np

fig, ax = plt.subplots(figsize=(10, 6), dpi=200)

methods = ["Van den Berg 2021\n(prior art)",
           "This classifier\n(TCGA held-out)",
           "This classifier\n(Colonomics external)"]
sens    = [46.7, 71.4, 75.0]
colors  = ["#9CA3AF", "#1E3A5F", "#059669"]
n_total = ["7/15", "5/7", "6/8"]

x = np.arange(len(methods))
bars = ax.bar(x, sens, color=colors, width=0.55, edgecolor="white", linewidth=1.5)

# Threshold line
ax.axhline(70, color="#DC2626", linestyle="--", linewidth=1.5, alpha=0.8,
           label="Clinical biomarker threshold (70%)")

# Value labels on top of bars
for i, (bar, val, nt) in enumerate(zip(bars, sens, n_total)):
    ax.text(bar.get_x() + bar.get_width()/2, val + 1.5,
            f"{val}%", ha="center", va="bottom",
            fontsize=14, fontweight="bold",
            color=colors[i])
    ax.text(bar.get_x() + bar.get_width()/2, val - 4,
            f"n = {nt}", ha="center", va="top",
            fontsize=10, color="white", fontweight="bold")

# Styling
ax.set_ylim(0, 90)
ax.set_ylabel("CMS4 sensitivity (%)", fontsize=12, fontweight="bold")
ax.set_xticks(x)
ax.set_xticklabels(methods, fontsize=11)
ax.set_title("CMS4 identification: new classifier vs prior methylation-based method",
             fontsize=13, fontweight="bold", pad=15)

# Clean frame
for spine in ["top", "right"]:
    ax.spines[spine].set_visible(False)
ax.spines["left"].set_color("#D1D5DB")
ax.spines["bottom"].set_color("#D1D5DB")
ax.tick_params(axis="y", colors="#6B7280")
ax.tick_params(axis="x", colors="#111827")
ax.grid(axis="y", alpha=0.25, linestyle="-", color="#D1D5DB")
ax.set_axisbelow(True)

# Legend
ax.legend(loc="upper left", frameon=False, fontsize=10)

plt.tight_layout()
out = "/home/claude/cms-methylation-classifier/figures/fig5_cms4_comparison.png"
plt.savefig(out, dpi=200, bbox_inches="tight", facecolor="white")
print(f"Wrote {out}")
