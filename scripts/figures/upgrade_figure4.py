"""
Upgrade Figure 4 to a core mechanistic figure with a cell-matrix interaction schematic.
Panel layout (2x2):
  Top-left: Mechanistic schematic (NEW) - feed-forward fibroblast-ECM model
  Top-right: Top ligand-receptor pairs
  Bottom-left: Cluster-cluster communication heatmap
  Bottom-right: Top communication pathways
"""
from PIL import Image, ImageDraw, ImageFont
import os

BASE = os.environ.get('OPLL_BASE', '/Users/penglei/Downloads/脊柱-生信分析')
base = os.path.join(BASE, '升级执行结果_20260911', '升级版投稿包', 'figures')
src = os.path.join(base, 'Figure4_communication_grouped.png')
dst = os.path.join(base, 'Figure4_cell_matrix_interaction_mechanistic.png')
dst_mb = os.path.join(BASE, '期刊投稿定制包_20260822', 'Matrix Biology-艾斯',
                      'Figure4_cell_matrix_interaction_mechanistic.png')

# Load the original grouped figure (we'll extract/use its panels)
# The original has heatmap (top-left), ligand-receptor (top-right), pathways (bottom)
orig = Image.open(src).convert('RGB')
W, H = orig.size
print(f"Original size: {W}x{H}")

# We'll create a new figure with a schematic panel added.
# Layout: top row = schematic (left) + ligand-receptor (right)
#         bottom row = heatmap (left) + pathways (right)
# Since original is roughly: top-left heatmap ~ W/2, top-right LR ~ W/2, bottom pathways spans bottom

# Extract regions from original
# Based on the image: heatmap is left-half top, LR is right-half top, pathways is bottom spanning
heatmap = orig.crop((0, 0, W//2, H//2))
lr = orig.crop((W//2, 0, W, H//2))
pathways = orig.crop((0, H//2, W, H))

# Create schematic panel (same size as heatmap panel)
schem_w, schem_h = heatmap.size
schematic = Image.new('RGB', (schem_w, schem_h), 'white')
draw = ImageDraw.Draw(schematic)

# Try to get a font
try:
    font_title = ImageFont.truetype("/System/Library/Fonts/Supplemental/Arial Bold.ttf", 16)
    font_sub = ImageFont.truetype("/System/Library/Fonts/Supplemental/Arial.ttf", 12)
    font_small = ImageFont.truetype("/System/Library/Fonts/Supplemental/Arial.ttf", 10)
except:
    font_title = ImageFont.load_default()
    font_sub = ImageFont.load_default()
    font_small = ImageFont.load_default()

# Draw schematic: feed-forward fibroblast-ECM model
margin = 20
cw, ch = schem_w - 2*margin, schem_h - 2*margin

# Title
draw.text((margin, margin), "Cell-matrix interaction: feed-forward remodeling", fill='#8B0000', font=font_title)

# Fibroblast box (left)
fib_x = margin
fib_y = margin + 50
fib_w = 110
fib_h = 70
draw.rounded_rectangle([fib_x, fib_y, fib_x+fib_w, fib_y+fib_h], radius=10, fill='#FFE4B5', outline='#D2691E', width=2)
draw.text((fib_x+10, fib_y+10), "Activated", fill='#8B4513', font=font_sub)
draw.text((fib_x+10, fib_y+30), "Fibroblast", fill='#8B4513', font=font_sub)
draw.text((fib_x+10, fib_y+50), "(POSTN/FN1/COL1A1)", fill='#A0522D', font=font_small)

# ECM box (middle)
ecm_x = fib_x + fib_w + 50
ecm_y = fib_y - 10
ecm_w = 130
ecm_h = 90
draw.rounded_rectangle([ecm_x, ecm_y, ecm_x+ecm_w, ecm_y+ecm_h], radius=10, fill='#E6E6FA', outline='#483D8B', width=2)
draw.text((ecm_x+15, ecm_y+10), "ECM matrix", fill='#483D8B', font=font_sub)
draw.text((ecm_x+10, ecm_y+32), "COL1A1/COL1A2", fill='#483D8B', font=font_small)
draw.text((ecm_x+10, ecm_y+50), "FN1", fill='#483D8B', font=font_small)
draw.text((ecm_x+10, ecm_y+68), "(POSTN-centered)", fill='#6A5ACD', font=font_small)

# Receptor box (right, on fibroblast membrane conceptually)
rec_x = ecm_x + ecm_w + 40
rec_y = fib_y
rec_w = 100
rec_h = 70
draw.rounded_rectangle([rec_x, rec_y, rec_x+rec_w, rec_y+rec_h], radius=10, fill='#E0FFFF', outline='#008B8B', width=2)
draw.text((rec_x+15, rec_y+10), "Receptors", fill='#008B8B', font=font_sub)
draw.text((rec_x+15, rec_y+32), "CD44 / ITGA11", fill='#008B8B', font=font_small)
draw.text((rec_x+15, rec_y+52), "ITGB1", fill='#008B8B', font=font_small)

# Arrow 1: fibroblast -> ECM (produces)
arr1_x1 = fib_x + fib_w
arr1_y1 = fib_y + fib_h//2
arr1_x2 = ecm_x
arr1_y2 = ecm_y + ecm_h//2
draw.line([arr1_x1, arr1_y1, arr1_x2, arr1_y2], fill='#228B22', width=3)
draw.text((arr1_x1+5, arr1_y1-20), "deposits", fill='#228B22', font=font_small)

# Arrow 2: ECM -> receptor (binds)
arr2_x1 = ecm_x + ecm_w
arr2_y1 = ecm_y + ecm_h//2
arr2_x2 = rec_x
arr2_y2 = rec_y + rec_h//2
draw.line([arr2_x1, arr2_y1, arr2_x2, arr2_y2], fill='#4169E1', width=3)
draw.text((arr2_x1+5, arr2_y1-18), "binds", fill='#4169E1', font=font_small)

# Arrow 3: receptor -> fibroblast (feedback, curved)
# Draw a curved feedback arrow from receptor back to fibroblast
fb_y = fib_y - 35
draw.line([rec_x+rec_w//2, rec_y, rec_x+rec_w//2, fb_y], fill='#DC143C', width=2)
draw.line([rec_x+rec_w//2, fb_y, fib_x+fib_w//2, fb_y], fill='#DC143C', width=2)
draw.line([fib_x+fib_w//2, fb_y, fib_x+fib_w//2, fib_y], fill='#DC143C', width=2)
draw.text((fib_x+fib_w//2 - 50, fb_y - 18), "reinforces activation", fill='#DC143C', font=font_small)

# Bottom label
draw.text((margin, schem_h - 30), "Cell-matrix interaction as upstream organizer of pathological ECM remodeling", fill='#333333', font=font_small)

# Now compose the new figure
# Top row: schematic + ligand-receptor
# Bottom row: heatmap + pathways
new_W = max(schem_w + lr.size[0], heatmap.size[0] + pathways.size[0])
# Actually let's make it 2x2 grid
top_h = max(schem_h, lr.size[1])
bot_h = max(heatmap.size[1], pathways.size[1])
new_H = top_h + bot_h

new_W = schem_w + lr.size[0]
new_img = Image.new('RGB', (new_W, new_H), 'white')

# Top-left: schematic
new_img.paste(schematic, (0, 0))
# Top-right: ligand-receptor
lr_resized = lr.resize((schem_w, schem_h))
new_img.paste(lr_resized, (schem_w, 0))

# Bottom-left: heatmap (resized to schem_w)
hm_resized = heatmap.resize((schem_w, schem_h))
new_img.paste(hm_resized, (0, top_h))
# Bottom-right: pathways (resized)
pw_resized = pathways.resize((schem_w, schem_h))
new_img.paste(pw_resized, (schem_w, top_h))

new_img.save(dst)
new_img.save(dst_mb)
print(f"Saved: {dst}")
print(f"Saved: {dst_mb}")
