"""
Recompose Figure 4 - v3
Layout:
  Left column:  A (top) + C (bottom)
  Right column: B (spans full left-column height, KEEP original aspect ratio)
  Bottom: D (full width, much taller now)

Key fixes vs v2:
  - B is NOT stretched; keeps native 1.35:1 ratio
  - Wider canvas so D (2.69:1) gets more height
  - All panels clearly legible
"""
from PIL import Image
import os

BASE = os.environ.get('OPLL_BASE', '/Users/penglei/Downloads/脊柱-生信分析')
d = os.path.join(BASE, '首投推荐_终稿推进包_20260822', 'JOT_首投版', 'Figure1-8')
files = {
    'A': 'Figure4A_Schematic model of the fibroblast-ECM feed-forward loop.png',
    'B': 'Figure4B_Top ligand-receptor interactions in OPLL-dominant clusters.png',
    'C': 'Figure4C_Cluster-cluster communication-strength heatmap among OPLL-enriched clusters.png',
    'D': 'Figure4D_Dominant communication pathways, with COLLAGEN and FN1 emerging as the strongest ECM-associated signaling axes..png',
}

imgs = {k: Image.open(os.path.join(d, v)).convert('RGB') for k, v in files.items()}

gap = 24

# Native aspect ratios (w: A=1.79, B=1.346, C=1.346, D=2.693
def scale_width(img, target_w):
    w, h = img.size
    return img.resize((target_w, int(h * target_w / w)), Image.LANCZOS)

def scale_height(img, target_h):
    w, h = img.size
    return img.resize((int(w * target_h / h), target_h), Image.LANCZOS)

# Left column width
left_w = 1600

A = scale_width(imgs['A'], left_w)              # 1600 x 894
C = scale_width(imgs['C'], left_w)              # 1600 x 1185

left_total_h = A.size[1] + gap + C.size[1]       # ~2099

# B keeps native ratio; height = left_total_h
B = scale_height(imgs['B'], left_total_h)          # keeps 1.346:1 ratio
B_w = B.size[0]                                    # width = 2099*1.346 = 2825

full_w = left_w + gap + B_w                       # 1600+24+2825 = 4449
D = scale_width(imgs['D'], full_w)               # 4449 x 1652

canvas_w = full_w
canvas_h = left_total_h + gap + D.size[1]
canvas = Image.new('RGB', (canvas_w, canvas_h), 'white')

# Place A (top-left)
canvas.paste(A, (0, 0))
# Place C (below A)
canvas.paste(C, (0, A.size[1] + gap))
# Place B (right, spanning 2 rows, native ratio)
canvas.paste(B, (left_w + gap, 0))
# Place D (bottom, full width)
canvas.paste(D, (0, left_total_h + gap))

out = os.path.join(d, 'Figure4_communication_grouped_recomposed.png')
canvas.save(out, quality=95)
print(f"Saved: {out}")
print(f"Canvas: {canvas.size[0]} x {canvas.size[1]}")
print(f"A: {A.size}, B: {B.size}, C: {C.size}, D: {D.size}")
