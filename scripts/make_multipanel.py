"""
Assemble Figures 2, 3, 5 as multi-panel figures with A/B/C labels.
Publication-ready, 300 DPI.
"""
from PIL import Image, ImageDraw, ImageFont
import os

FIG_DIR = "/home/claude/figures"
OUT_DIR = "/home/claude/figures"

# Try to get a nice font; fall back to default
def get_font(size):
    for path in [
        "/usr/share/fonts/truetype/dejavu/DejaVu-Sans-Bold.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
        "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf",
    ]:
        if os.path.exists(path):
            return ImageFont.truetype(path, size)
    return ImageFont.load_default()

def load(name):
    return Image.open(os.path.join(FIG_DIR, name)).convert("RGBA")

def resize_to_width(img, target_w):
    w, h = img.size
    new_h = int(h * target_w / w)
    return img.resize((target_w, new_h), Image.LANCZOS)

def resize_to_height(img, target_h):
    w, h = img.size
    new_w = int(w * target_h / h)
    return img.resize((new_w, target_h), Image.LANCZOS)

def add_label(img, letter, pad=30, size=80):
    """Place a bold A/B/C letter in the top-left corner."""
    out = img.copy()
    d = ImageDraw.Draw(out)
    font = get_font(size)
    d.text((pad, pad), letter, fill=(0, 0, 0, 255), font=font)
    return out

def assemble(panels, out_name, bg_color=(255, 255, 255, 255)):
    """panels: list of lists. Each inner list is a row of PIL images.
    All rows have the same width."""
    row_images = []
    for row in panels:
        widths = [im.size[0] for im in row]
        heights = [im.size[1] for im in row]
        row_w = sum(widths)
        row_h = max(heights)
        row_img = Image.new("RGBA", (row_w, row_h), bg_color)
        x = 0
        for im in row:
            # vertically center within the row
            y = (row_h - im.size[1]) // 2
            row_img.paste(im, (x, y), im)
            x += im.size[0]
        row_images.append(row_img)
    total_w = max(im.size[0] for im in row_images)
    total_h = sum(im.size[1] for im in row_images)
    out = Image.new("RGBA", (total_w, total_h), bg_color)
    y = 0
    for im in row_images:
        x = (total_w - im.size[0]) // 2
        out.paste(im, (x, y), im)
        y += im.size[1]
    out.convert("RGB").save(os.path.join(OUT_DIR, out_name), dpi=(300, 300))
    print(f"Wrote {out_name} ({out.size[0]}x{out.size[1]})")

# ============================================================
# FIGURE 2: Overall classifier performance
#   A: metrics bars (precision/recall/F1 per CMS)
#   B: TCGA held-out confusion matrix
#   C: Colonomics external confusion matrix
# ============================================================

# Top row: full-width metrics bars
target_w = 2400
metrics = resize_to_width(load("metrics_bars.png"), target_w)
metrics_labeled = add_label(metrics, "A", size=90)

# Bottom row: two confusion matrices side by side
half = target_w // 2
conf_tcga = resize_to_width(load("confusion_tcga.png"), half)
conf_colo = resize_to_width(load("confusion_colonomics.png"), half)
# Pad heights to match
target_h = max(conf_tcga.size[1], conf_colo.size[1])
def pad_height(im, h):
    if im.size[1] == h:
        return im
    new = Image.new("RGBA", (im.size[0], h), (255,255,255,255))
    new.paste(im, (0, (h - im.size[1]) // 2), im)
    return new
conf_tcga = add_label(pad_height(conf_tcga, target_h), "B", size=90)
conf_colo = add_label(pad_height(conf_colo, target_h), "C", size=90)

assemble([[metrics_labeled], [conf_tcga, conf_colo]], "Figure2_performance.png")

# ============================================================
# FIGURE 3: Discrimination
#   A: ROC curves (one-vs-rest per CMS)
#   B: Predicted probability heatmap
# ============================================================

target_w = 2400
roc = resize_to_width(load("roc_curves.png"), target_w)
prob = resize_to_width(load("probability_heatmap.png"), target_w)

roc_labeled = add_label(roc, "A", size=90)
prob_labeled = add_label(prob, "B", size=90)

assemble([[roc_labeled], [prob_labeled]], "Figure3_discrimination.png")

# ============================================================
# FIGURE 5: CMS4 benchmark & external validation
#   A: CMS4 sensitivity vs Van den Berg (new)
#   B: Van den Berg validation confusion matrix
#   C: Subset-to-white comparison (training on white-only vs all)
# ============================================================

# Top: full-width CMS4 comparison bar chart
target_w = 2400
cms4 = resize_to_width(load("fig5_cms4_comparison.png"), target_w)
cms4_labeled = add_label(cms4, "A", size=90)

# Bottom: two side-by-side
half = target_w // 2
vdb = resize_to_width(load("van_den_berg_confusion.png"), half)
white = resize_to_width(load("subset_to_white_comparison.png"), half)
target_h = max(vdb.size[1], white.size[1])
vdb = add_label(pad_height(vdb, target_h), "B", size=90)
white = add_label(pad_height(white, target_h), "C", size=90)

assemble([[cms4_labeled], [vdb, white]], "Figure5_external_validation.png")

# Also rename fig1 and fig5 to cleaner names
os.rename(os.path.join(OUT_DIR, "fig1_workflow.png"),
          os.path.join(OUT_DIR, "Figure1_workflow.png"))
# Figure 4 is just top_cpgs_heatmap, no assembly needed — just rename
import shutil
shutil.copy(os.path.join(FIG_DIR, "top_cpgs_heatmap.png"),
            os.path.join(OUT_DIR, "Figure4_top_cpgs.png"))

print("\nDone. Final figures:")
for f in sorted(os.listdir(OUT_DIR)):
    if f.startswith("Figure"):
        w, h = Image.open(os.path.join(OUT_DIR, f)).size
        kb = os.path.getsize(os.path.join(OUT_DIR, f)) // 1024
        print(f"  {f:40s} {w}x{h}  ({kb} KB)")
