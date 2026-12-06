"""
Recompose Figure 4 with D (pathways) spanning full width at bottom.
Layout:
  A (top-left) | B (top-right, spans 2 rows)
  C (mid-left) | B continues
  D (bottom, full width)
This makes D much larger.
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

gap = 20
left_w = 1500   # left column width for A and C
right_w = 1900  # right column width for B

# Scale A, C to left_w
def scale_width(img, target_w):
    w, h = img.size
    new_h = int(h * target_w / w)
    return img.resize((target_w, new_h), Image.LANCZOS)

A = scale_width(imgs['A'], left_w)
C = scale_width(imgs['C'], left_w)
# B to right_w, will be scaled to fit 2 rows
B_raw = scale_width(imgs['B'], right_w)

# Left column total height = A_h + gap + C_h
left_total_h = A.size[1] + gap + C.size[1]
# B should match left_total_h (2 rows)
B = B_raw.resize((right_w, left_total_h), Image.LANCZOS)

# D spans full width
full_w = left_w + gap + right_w
D = scale_width(imgs['D'], full_w)

canvas_w = full_w
canvas_h = left_total_h + gap + D.size[1]
canvas = Image.new('RGB', (canvas_w, canvas_h), 'white')

# Place A (top-left)
canvas.paste(A, (0, 0))
# Place C (below A)
canvas.paste(C, (0, A.size[1] + gap))
# Place B (right, spanning 2 rows)
canvas.paste(B, (left_w + gap, 0))
# Place D (bottom, full width)
canvas.paste(D, (0, left_total_h + gap))

out = os.path.join(d, 'Figure4_communication_grouped_recomposed.png')
canvas.save(out, quality=95)
print(f"Saved: {out}")
print(f"Canvas size: {canvas.size}")
print(f"A: {A.size}, B: {B.size}, C: {C.size}, D: {D.size}")
