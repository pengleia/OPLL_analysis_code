"""
Polish MB manuscript for Matrix Biology journal.
Modifications per user's 7 points:
1. Narrative: how pathological ECM remodeling is organized by fibroblast state transition
2. Title: ECM-focused
3. Abstract: first sentence in ECM context
4. Introduction: add ECM biology background paragraph
5. Discussion: explicit advancement to ECM field
6. Discussion: fibroblast-ECM interaction as upstream organizer
7. Elevate COL1A1/COL1A2/FN1 - CD44/ITGA11 communication axis as core mechanistic figure
"""
from docx import Document
from copy import deepcopy
import os

BASE = os.environ.get('OPLL_BASE', '/Users/penglei/Downloads/脊柱-生信分析')
MB_DIR = os.path.join(BASE, '期刊投稿定制包_20260822', 'Matrix Biology-艾斯')
src = os.path.join(MB_DIR, 'MB-main manuscript.docx')
dst = os.path.join(MB_DIR, 'MB-main manuscript_ECM-focused.docx')

doc = Document(src)

# ---------- helpers ----------
def replace_text(paragraph, new_text):
    if not paragraph.runs:
        paragraph.add_run(new_text)
        return
    first_run = paragraph.runs[0]
    first_run.text = new_text
    for run in paragraph.runs[1:]:
        run.text = ''

def insert_paragraph_after(paragraph, text):
    new_p = deepcopy(paragraph._p)
    for r in new_p.findall('{http://schemas.openxmlformats.org/wordprocessingml/2006/main}r'):
        new_p.remove(r)
    paragraph._p.addnext(new_p)
    from docx.text.paragraph import Paragraph
    new_para = Paragraph(new_p, paragraph._parent)
    new_para.add_run(text)
    return new_para

# ---------- 1. Title (point 2) ----------
replace_text(doc.paragraphs[0],
    "Fibroblast state transition organizes pathological extracellular "
    "matrix remodeling in ossification of the posterior longitudinal ligament")

# ---------- 2. Abstract (point 3) ----------
replace_text(doc.paragraphs[18],
    "Extracellular matrix (ECM) remodeling is increasingly recognized as an active "
    "driver of pathological tissue remodeling, yet how fibroblast state plasticity "
    "organizes ECM reorganization during disease progression remains poorly defined. "
    "Ossification of the posterior longitudinal ligament (OPLL) provides a clinically "
    "relevant model in which progressive ligament remodeling culminates in ectopic "
    "ossification and neurological compromise. Here, by integrating bulk and "
    "single-cell transcriptomic datasets, we identify a fibroblast-centered "
    "remodeling axis that organizes pathological ECM remodeling in OPLL. Across "
    "analytical layers, ligament-associated fibroblasts shifted from homeostatic "
    "states toward activated matrix-remodeling, inflammatory-ECM, and late "
    "disease-enriched states, accompanied by reinforced ECM-adhesion signaling "
    "centered on COL1A1/COL1A2/FN1 and CD44/ITGA11-related receptors. This "
    "transition converged on a compact POSTN-centered effector module, with FN1 "
    "and COL1A1 emerging as the most consistent companion genes across tissue-level, "
    "single-cell, and orthogonal disease-related contexts. Regulon analysis further "
    "implicated HES1- and HMGA1-associated programs in late pathogenic fibroblast "
    "states. Together, these findings position pathological ligament ossification "
    "as an actively organized fibroblast-ECM remodeling process rather than a "
    "passive calcific endpoint, and establish a conceptual framework linking "
    "fibroblast state transition to convergent ECM remodeling in disease.")

# ---------- 3. Introduction ECM background (point 4) ----------
intro_para1 = doc.paragraphs[25]
ecm_bg = (
    "From an extracellular matrix (ECM) perspective, tissues are not merely "
    "supported by a static protein scaffold; rather, the ECM functions as a "
    "dynamic, instructive microenvironment that actively regulates cell fate, "
    "mechanotransduction, and tissue patterning. Key ECM components such as "
    "periostin (POSTN), fibronectin (FN1), and type I collagen (COL1A1/COL1A2) "
    "are not only structural constituents but also signaling hubs that engage "
    "cell-surface receptors including CD44 and integrins (e.g., ITGA11) to "
    "modulate fibroblast activation, matrix assembly, and mineralization "
    "competence. In pathological contexts, sustained fibroblast-ECM crosstalk "
    "can drive feed-forward remodeling cycles in which activated fibroblasts "
    "deposit and reorganize ECM, which in turn reinforces the activated state "
    "through adhesion-dependent signaling. How this reciprocal fibroblast-ECM "
    "axis is organized during the progression of ectopic ossification, and which "
    "matrix effectors are most consistently retained across disease contexts, "
    "remains a central unresolved question in ECM and disease biology."
)
insert_paragraph_after(intro_para1, ecm_bg)

# knowledge gap paragraph
replace_text(doc.paragraphs[27],
    "Despite these advances, several key questions remain open from the "
    "perspective of ECM biology. It is still unclear whether OPLL is driven "
    "primarily by isolated osteogenic signals or by a sustained fibroblast-ECM "
    "remodeling axis, whether disease-associated fibroblasts represent discrete "
    "subclasses or a progressive state continuum organized by ECM-adhesion "
    "signaling, and which matrix-remodeling effectors are most consistently "
    "retained across datasets and related biological contexts. These unresolved "
    "issues limit mechanistic interpretation and hinder the prioritization of "
    "biologically coherent candidates for downstream validation.")

# study design paragraph
replace_text(doc.paragraphs[28],
    "Here, we integrated public bulk RNA-seq and single-cell RNA-seq datasets "
    "related to OPLL to build a multi-layered transcriptomic framework for "
    "disease-state reconstruction. We hypothesized that pathological ECM "
    "remodeling in OPLL is organized by a fibroblast-centered state transition "
    "coupled to reinforced ECM-adhesion signaling, rather than by isolated "
    "osteogenic activation alone. To test this hypothesis, we combined bulk "
    "differential expression analysis, single-cell clustering and annotation, "
    "ligand-receptor communication analysis, trajectory inference, "
    "fibroblast-focused reclustering, regulon analysis, and cross-context "
    "triangulation to define the cellular architecture, ECM-adhesion logic, "
    "and prioritized matrix effector modules underlying OPLL.")

# ---------- 4. Discussion (points 5, 6, 7) ----------
disc_start = None
for i, p in enumerate(doc.paragraphs):
    if p.text.strip() == 'Discussion':
        disc_start = i
        break

# para1: overall model + ECM field advancement + upstream organizer
replace_text(doc.paragraphs[disc_start + 1],
    "This study supports a model in which pathological ossification in OPLL is "
    "organized by a sustained fibroblast-ECM remodeling axis rather than by "
    "isolated osteogenic signals alone. Across bulk and single-cell "
    "transcriptomic layers, the dominant disease signal converged on a "
    "structured fibroblast state transition coupled to ECM remodeling, "
    "reinforced cell-matrix communication, and a compact POSTN-centered "
    "effector module. From the perspective of ECM biology, the principal "
    "advancement of this work is to demonstrate that ectopic ossification is "
    "not a passive endpoint of osteogenic differentiation but an actively "
    "organized process in which fibroblast state plasticity and ECM-adhesion "
    "signaling function as upstream organizers of tissue pathology. These "
    "findings directly address whether OPLL reflects a static transcriptional "
    "difference or a dynamically organized pathogenic process, and instead "
    "support the latter interpretation. More broadly, they position OPLL as a "
    "clinically relevant model of pathological tissue remodeling in which "
    "stromal state plasticity and convergent matrix programs may actively "
    "shape ectopic ossification.")

# para2: fibroblast continuum + ECM organizing role
replace_text(doc.paragraphs[disc_start + 2],
    "A central implication of this work is that fibroblasts appear to occupy a "
    "more organizing role in OPLL than has been appreciated from prior "
    "bulk-level analyses. Rather than representing a single uniform stromal "
    "compartment, fibroblasts in OPLL were distributed across a continuum "
    "extending from homeostatic ligament-associated states toward activated "
    "matrix-remodeling, inflammatory-ECM, metabolic-stress-associated, and "
    "proliferative states. This pattern is more consistent with progressive "
    "state remodeling than with the presence of fixed, unrelated subpopulations. "
    "Importantly, this fibroblast continuum is not merely a cellular "
    "description: each state transition is accompanied by a corresponding shift "
    "in ECM composition and adhesion-receptor usage, suggesting that the ECM "
    "does not simply mirror fibroblast activation but participates in "
    "organizing it. Such a view also helps reconcile earlier transcriptomic "
    "studies that identified osteogenic, inflammatory, or matrix-associated "
    "signatures without resolving how these signals were integrated at the "
    "cellular level. In this context, the present data suggest that the "
    "fibroblast compartment may function as a dynamic stromal backbone through "
    "which ECM-centered pathological programs are coordinated during disease "
    "progression.")

# para3: communication axis ELEVATED as core mechanistic figure (point 7)
replace_text(doc.paragraphs[disc_start + 3],
    "This fibroblast pathogenic continuum was accompanied by a prominent "
    "ECM-adhesion interaction network centered on COL1A1, COL1A2, and FN1 as "
    "matrix ligands and CD44 and ITGA11/ITGB1 as the corresponding "
    "cell-surface receptors. This COL1A1/COL1A2/FN1-CD44/ITGA11 axis represents "
    "direct evidence of active cell-matrix interaction, because it links "
    "canonical ECM structural proteins to the very adhesion receptors that "
    "transduce matrix-derived signals into fibroblast behavior. Biologically, "
    "this pattern supports a feed-forward model in which activated fibroblasts "
    "deposit and remodel collagen- and fibronectin-rich ECM; the remodeled "
    "matrix, in turn, engages CD44 and ITGA11 to reinforce fibroblast "
    "activation and matrix production through adhesion-dependent signaling. "
    "This positions the ECM-adhesion axis not as a secondary by-product of "
    "disease but as a core organizing mechanism through which pathological "
    "ossification is sustained. The communication layer should be interpreted "
    "cautiously, as it prioritizes dominant interaction axes rather than "
    "establishing causality. Nevertheless, when considered together with "
    "trajectory and fibroblast-focused analyses, these findings argue that "
    "cell-matrix interaction is a central, upstream component of the OPLL "
    "remodeling program.")

# para4: POSTN module
replace_text(doc.paragraphs[disc_start + 4],
    "Within this ECM-remodeling framework, POSTN, FN1, COL1A1, and PDGFA "
    "emerged as the most consistently supported matrix-remodeling effectors "
    "across bulk dysregulation, single-cell localization, communication "
    "relevance, and cross-context triangulation. Among these candidates, "
    "POSTN was the most coherent anchor for a compact effector module, "
    "particularly when considered alongside FN1 and COL1A1. The partial "
    "preservation of these signals in an orthogonal chondrogenic-differentiation "
    "context provides additional support for their biological prioritization as "
    "ECM effectors. At the same time, the attenuated or opposite trends "
    "observed in GSE188760 indicate that this layer should be interpreted as "
    "supportive triangulation rather than definitive external replication. "
    "Such heterogeneity may arise from differences in cohort composition, "
    "disease stage, sampling depth, or technical preprocessing, and it "
    "reinforces the importance of conservative interpretation when integrating "
    "public datasets. Rather than weakening the model, this heterogeneity "
    "suggests that the core fibroblast-ECM axis is best understood as a "
    "reproducible but context-sensitive remodeling program.")

# para6: translational + ECM advancement
replace_text(doc.paragraphs[disc_start + 6],
    "From a translational and ECM-biology perspective, the main value of this "
    "study lies not in nominating a long list of disease-associated genes, but "
    "in organizing OPLL into a biologically coherent fibroblast-ECM pathogenic "
    "framework. By linking fibroblast state transition to ECM remodeling, "
    "reinforced cell-matrix adhesion, and a convergent POSTN-centered matrix "
    "module, the study provides a more tractable basis for downstream "
    "validation and prioritization. In particular, the COL1A1/COL1A2/FN1-"
    "CD44/ITGA11 adhesion axis and the POSTN-centered module may offer "
    "practical entry points for tissue-level confirmation and perturbation-"
    "based follow-up, while the broader fibroblast-ECM model may help "
    "reinterpret OPLL as an actively remodeled stromal disorder rather than as "
    "a passive ossification endpoint. Conceptually, this framework may also be "
    "relevant to other disorders characterized by aberrant matrix remodeling "
    "and ectopic ossification, although such extrapolation remains to be "
    "tested directly.")

# ---------- 5. Conclusion ----------
concl_start = None
for i, p in enumerate(doc.paragraphs):
    if p.text.strip() == 'Conclusion':
        concl_start = i
        break
replace_text(doc.paragraphs[concl_start + 1],
    "The present integrative analyses support a fibroblast-centered ECM "
    "remodeling model of OPLL in which pathological ossification is linked to "
    "stromal state transition, reinforced ECM-adhesion signaling, and "
    "convergent POSTN-centered matrix effector modules. By combining "
    "robustness analysis, fibroblast-state resolution, cross-context "
    "triangulation, and module-level interpretation, this study strengthens "
    "the biological coherence of the proposed fibroblast-ECM axis while "
    "maintaining a conservative interpretation of cohort heterogeneity and "
    "the absence of direct experimental validation. These findings provide a "
    "conceptually integrated framework for understanding pathological ligament "
    "ossification as an actively organized cell-matrix remodeling process and "
    "a tractable basis for future validation of POSTN-centered matrix "
    "effectors and their upstream regulatory context.")

doc.save(dst)
print(f"Saved to: {dst}")
print("Done.")
