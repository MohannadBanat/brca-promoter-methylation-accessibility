"""Appendix S1: STROBE items (cross-sectional/observational) with the manuscript section where each is addressed.
Run: python3 -I reporting_checklist.py <out.docx>"""
import sys
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.section import WD_ORIENT
d = Document(); s = d.sections[0]; s.orientation = WD_ORIENT.LANDSCAPE; s.page_width, s.page_height = Cm(27.94), Cm(21.59)
for m in ('left_margin', 'right_margin', 'top_margin', 'bottom_margin'): setattr(s, m, Cm(1.8))
st = d.styles['Normal']; st.font.name = 'Times New Roman'; st.font.size = Pt(10)
p = d.add_paragraph(); r = p.add_run('Appendix S1. STROBE checklist'); r.bold = True; r.font.size = Pt(13)
d.add_paragraph('Promoter DNA methylation adds little to promoter chromatin accessibility in explaining gene expression differences between tumors: A pre-specified test in nine cancer types. '
                'Design: secondary, observational (cross-sectional) analysis of public TCGA data. Sections refer to the manuscript; "n/a" marks items that do not apply to a secondary analysis of public molecular data.')
rows = [
 ('Title and abstract', '1', 'Study design indicated with a common term; informative, balanced abstract', 'Title ("pre-specified test"); Abstract (secondary analysis of TCGA tumors, analysis plan, main estimates with 95% CIs, unmet criterion)'),
 ('Background/rationale', '2', 'Scientific background and rationale', 'Introduction'),
 ('Objectives', '3', 'Specific objectives, including pre-specified hypotheses', 'Introduction (final paragraph); Materials and methods: Pre-specified criteria'),
 ('Study design', '4', 'Key elements of study design early in the paper', 'Materials and methods: Study design and analysis plans'),
 ('Setting', '5', 'Setting, locations and relevant dates', 'Materials and methods: Data (TCGA data sources); Study design and analysis plans (plan dates); Table S1 (timing of every change)'),
 ('Participants', '6', 'Eligibility criteria and sources of participants', 'Materials and methods: Cohorts (primary tumors with all three assays; test types with at least 15 tumors)'),
 ('Variables', '7', 'Outcomes, exposures, predictors, confounders and effect modifiers defined', 'Materials and methods: Promoter features; Models and per-type statistics; Secondary analyses (purity, array platform, CpG-island status)'),
 ('Data sources/measurement', '8', 'Sources of data and methods of measurement for each variable', 'Materials and methods: Data; Promoter features'),
 ('Bias', '9', 'Efforts to address potential sources of bias', 'Materials and methods: Study design and analysis plans (plan hashed before data were read); Negative controls; Secondary analyses; Discussion (limitations)'),
 ('Study size', '10', 'How the study size was arrived at', 'Materials and methods: Cohorts (all eligible tumors; threshold fixed in the plan); Table 1'),
 ('Quantitative variables', '11', 'How quantitative variables were handled in the analyses', 'Materials and methods: Promoter features (z-scored predictors, variability filters); Models and per-type statistics'),
 ('Statistical methods', '12a', 'Statistical methods, including those used to control for confounding', 'Materials and methods: Models and per-type statistics; Pre-specified criteria; Secondary analyses (purity added to every model)'),
 ('', '12b', 'Methods used to examine subgroups and interactions', 'Materials and methods: Secondary analyses (CpG-island and non-island promoters, array platform); Results (per cancer type)'),
 ('', '12c', 'How missing data were addressed', 'Materials and methods: Cohorts (tumors with all three assays only); Promoter features (genes with complete data only)'),
 ('', '12d', 'Analytical methods taking account of sampling strategy', 'n/a (all eligible tumors analyzed; no sampling)'),
 ('', '12e', 'Sensitivity analyses', 'Materials and methods: Secondary analyses; Negative controls; Post hoc analyses; Results: Robustness; Table 4; Table S4'),
 ('Participants', '13a', 'Numbers of individuals at each stage', 'Materials and methods: Cohorts (404 with ATAC-seq, 353 with all three assays, 276 non-breast, 191 in test types); Table 1'),
 ('', '13b', 'Reasons for non-participation at each stage', 'Materials and methods: Cohorts (no RNA-seq, HumanMethylation27 only, types below the size threshold)'),
 ('', '13c', 'Flow diagram', 'Not provided; counts at each stage are given in Cohorts and Table 1'),
 ('Descriptive data', '14a', 'Characteristics of study participants', 'Table 1 (tumors per type, genes analyzed, promoter coupling); Table S5'),
 ('', '14b', 'Number of participants with missing data for each variable', 'n/a (complete-case design; see 12c)'),
 ('Outcome data', '15', 'Numbers of outcome events or summary measures', 'Results; Tables 2 and 3; Table S2 (per-gene values)'),
 ('Main results', '16a', 'Unadjusted and adjusted estimates with precision (95% CI)', 'Results; Tables 2–4; Figures 1 and 2 (jackknife 95% CIs; purity-adjusted estimates in Secondary analyses)'),
 ('', '16b', 'Category boundaries when continuous variables were categorized', 'Materials and methods: Promoter features (expression and variability thresholds)'),
 ('', '16c', 'Translation of relative risk into absolute risk', 'n/a (no risk estimates)'),
 ('Other analyses', '17', 'Other analyses: subgroups, interactions, sensitivity analyses', 'Results: Robustness; Exploratory: Genes for which methylation is informative; Table 4; Tables S4 and S6'),
 ('Key results', '18', 'Key results with reference to study objectives', 'Discussion (first paragraph)'),
 ('Limitations', '19', 'Limitations, sources of potential bias or imprecision', 'Discussion (limitations paragraph)'),
 ('Interpretation', '20', 'Cautious overall interpretation', 'Discussion; Conclusions'),
 ('Generalisability', '21', 'Generalisability (external validity)', 'Discussion; Conclusions (nine test types plus pooled analysis of 17 types)'),
 ('Funding', '22', 'Source of funding and role of funders', 'Title page: Funding and Acknowledgments (Deanship of Scientific Research and Graduate Studies, King Khalid University, grant R.G.P.2/191/47)'),
]
t = d.add_table(rows=1, cols=4); t.style = 'Table Grid'
for c, h in zip(t.rows[0].cells, ('Section/topic', 'Item', 'Recommendation (summary)', 'Where addressed')):
    c.text = ''; r = c.paragraphs[0].add_run(h); r.bold = True
for row in rows:
    cells = t.add_row().cells
    for c, v in zip(cells, row): c.text = v
widths = (Cm(3.6), Cm(1.2), Cm(7.5), Cm(12.0))
for row in t.rows:
    for c, w in zip(row.cells, widths): c.width = w
d.add_paragraph()
d.add_paragraph('STROBE: von Elm E, Altman DG, Egger M, Pocock SJ, Gøtzsche PC, Vandenbroucke JP. The Strengthening the Reporting of Observational Studies in Epidemiology (STROBE) statement: guidelines for reporting observational studies. PLoS Med. 2007;4: e296. doi: 10.1371/journal.pmed.0040296')
d.save(sys.argv[1]); print('saved')
