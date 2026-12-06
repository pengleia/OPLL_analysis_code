"""
Split grouped figures into individual panels.
Output folder: Figure1-8 (single figures)
"""
from PIL import Image
import os

BASE = os.environ.get('OPLL_BASE', '/Users/penglei/Downloads/脊柱-生信分析')

src_dir = os.path.join(BASE, '首投推荐_终稿推进包_20260822', 'JOT_首投版', 'Figure1-8_终版组图')
dst_dir = os.path.join(BASE, '首投推荐_终稿推进包_20260822', 'JOT_首投版', 'Figure1-8')
os.makedirs(dst_dir, exist_ok=True)

def save_crop(img, box, name):
    cropped = img.crop(box)
    cropped.save(os.path.join(dst_dir, name))
    print(f"  saved: {name}")

# ---------- Figure 1: single panel ----------
print("Figure 1:")
fig1 = Image.open(os.path.join(src_dir, 'Figure1_workflow.png')).convert('RGB')
fig1.save(os.path.join(dst_dir, 'Figure1_workflow.png'))
print("  saved: Figure1_workflow.png")

# ---------- Figure 2: 2x2 grid (use DESeq2 v2) ----------
print("Figure 2:")
fig2 = Image.open(os.path.join(src_dir, 'Figure2_bulk_grouped_DESeq2_v2.png')).convert('RGB')
W, H = fig2.size
# 2x2: each panel is W/2 x H/2
save_crop(fig2, (0, 0, W//2, H//2), 'Figure2A_DEG_summary.png')
save_crop(fig2, (W//2, 0, W, H//2), 'Figure2B_PCA.png')
save_crop(fig2, (0, H//2, W//2, H), 'Figure2C_volcano.png')
save_crop(fig2, (W//2, H//2, W, H), 'Figure2D_heatmap.png')

# ---------- Figure 3: 2x2 grid ----------
print("Figure 3:")
fig3 = Image.open(os.path.join(src_dir, 'Figure3_singlecell_grouped.png')).convert('RGB')
W, H = fig3.size
save_crop(fig3, (0, 0, W//2, H//2), 'Figure3A_UMAP_cluster.png')
save_crop(fig3, (W//2, 0, W, H//2), 'Figure3B_UMAP_group.png')
save_crop(fig3, (0, H//2, W//2, H), 'Figure3C_UMAP_celltype.png')
save_crop(fig3, (W//2, H//2, W, H), 'Figure3D_cluster_proportions.png')

# ---------- Figure 4: 2 top + 1 bottom ----------
print("Figure 4:")
fig4 = Image.open(os.path.join(src_dir, 'Figure4_communication_grouped.png')).convert('RGB')
W, H = fig4.size
# Top row is roughly the top half, bottom row is the pathways
# The pathways panel spans the full width but centered in bottom half
top_h = H // 2
save_crop(fig4, (0, 0, W//2, top_h), 'Figure4A_communication_heatmap.png')
save_crop(fig4, (W//2, 0, W, top_h), 'Figure4B_ligand_receptor_pairs.png')
save_crop(fig4, (0, top_h, W, H), 'Figure4C_communication_pathways.png')

# ---------- Figure 5: 2 top + 1 bottom ----------
print("Figure 5:")
fig5 = Image.open(os.path.join(src_dir, 'Figure5_integrative_grouped.png')).convert('RGB')
W, H = fig5.size
top_h = H // 2
save_crop(fig5, (0, 0, W//2, top_h), 'Figure5A_top_integrated_genes.png')
save_crop(fig5, (W//2, 0, W, top_h), 'Figure5B_GO_enrichment.png')
save_crop(fig5, (0, top_h, W, H), 'Figure5C_KEGG_enrichment.png')

# ---------- Figure 6: 2x2 grid ----------
print("Figure 6:")
fig6 = Image.open(os.path.join(src_dir, 'Figure6_pseudotime_grouped.png')).convert('RGB')
W, H = fig6.size
save_crop(fig6, (0, 0, W//2, H//2), 'Figure6A_UMAP_pseudotime.png')
save_crop(fig6, (W//2, 0, W, H//2), 'Figure6B_pseudotime_by_group.png')
save_crop(fig6, (0, H//2, W//2, H), 'Figure6C_gene_trends_pseudotime.png')
save_crop(fig6, (W//2, H//2, W, H), 'Figure6D_qPCR_candidate_priority.png')

# ---------- Figure 7: 2x2 grid ----------
print("Figure 7:")
fig7 = Image.open(os.path.join(src_dir, 'Figure7_fibroblast_grouped.png')).convert('RGB')
W, H = fig7.size
save_crop(fig7, (0, 0, W//2, H//2), 'Figure7A_fibroblast_refined_states.png')
save_crop(fig7, (W//2, 0, W, H//2), 'Figure7B_fibroblast_state_proportion.png')
save_crop(fig7, (0, H//2, W//2, H), 'Figure7C_fine_pseudotime_by_state.png')
save_crop(fig7, (W//2, H//2, W, H), 'Figure7D_fibroblast_gene_trends.png')

# ---------- Figure 8: 2x2 grid ----------
print("Figure 8:")
fig8 = Image.open(os.path.join(src_dir, 'Figure8_pySCENIC_composite.png')).convert('RGB')
W, H = fig8.size
save_crop(fig8, (0, 0, W//2, H//2), 'Figure8A_regulon_heatmap.png')
save_crop(fig8, (W//2, 0, W, H//2), 'Figure8B_regulon_ranking.png')
save_crop(fig8, (0, H//2, W//2, H), 'Figure8C_regulon_UMAP.png')
save_crop(fig8, (W//2, H//2, W, H), 'Figure8D_regulon_pseudotime_dynamics.png')

print("\nDone! All figures split into individual panels.")
print(f"Output folder: {dst_dir}")
