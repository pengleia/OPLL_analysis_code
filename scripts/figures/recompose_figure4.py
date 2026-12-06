"""
Recompose Figure 4 from individual panels (A, B, C, D) into one grouped figure.
Layout: 2x2 grid, all panels equal width.
"""
from PIL import Image
import os

BASE = os.environ.get('OPLL_BASE', '/Users/penglei/Downloads/脊柱-生信分析')
d = os.path.join(BASE, '首投推荐_终稿推进包_20260822', 'JOT_首投版', 'Figure1-8')
files = [
    'Figure4A_Schematic model of the fibroblast-ECM feed-forward loop.png',
    'Figure4B_Top ligand-receptor interactions in OPLL-dominant clusters.png',
    'Figure4C_Cluster-cluster communication-strength heatmap among OPLL-enriched clusters.png',
    'Figure4D_Dominant communication pathways, with COLLAGEN and FN1 emerging as the strongest ECM-associated signaling axes..png',
]

imgs = [Image.open(os.path.join(d, f)).convert('RGB') for f in files]

# Target: 2x2 grid, all panels equal width
panel_w = 1600
# Scale each to panel_w width, keep aspect ratio
scaled = []
for img in imgs:
    w, h = img.size
    new_h = int(h * panel_w / w)
    scaled.append(img.resize((panel_w, new_h), Image.LANCZOS))

# Row heights
row1_h = max(scaled[0].size[1], scaled[1].size[1])
row2_h = max(scaled[2].size[1], scaled[3].size[1])

gap = 20
canvas_w = panel_w * 2 + gap
canvas_h = row1_h + row2_h + gap

canvas = Image.new('RGB', (canvas_w, canvas_h), 'white')

# Row 1: A (left), B (right)
canvas.paste(scaled[0], (0, 0))
canvas.paste(scaled[1], (panel_w + gap, 0))

# Row 2: C (left), D (right)
canvas.paste(scaled[2], (0, row1_h + gap))
canvas.paste(scaled[3], (panel_w + gap, row1_h + gap))

out = os.path.join(d, 'Figure4_communication_grouped_recomposed.png')
canvas.save(out, quality=95)
print(f"Saved: {out}")
print(f"Canvas size: {canvas.size}")
