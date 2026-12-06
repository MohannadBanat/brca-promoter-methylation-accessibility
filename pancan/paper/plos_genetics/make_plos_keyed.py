"""Derive the PLOS Genetics keyed manuscript from the Cancers keyed manuscript (same text, results and checks).
Changes are only those the PLOS Genetics guidelines require or that a new readership needs (listed in comments)."""
import re, sys
src = open(sys.argv[1], encoding='utf-8').read()
def sub1(old, new):
    global src
    n = src.count(old); assert n == 1, (n, old[:90]); src = src.replace(old, new)

# title: sentence case (PLOS rule), short title <= 70 characters
sub1('# Promoter DNA Methylation Adds Little to Promoter Chromatin Accessibility in Explaining Gene Expression Differences Between Tumors: A Pre-Specified Test in Nine Cancer Types',
     '# Promoter DNA methylation adds little to promoter chromatin accessibility in explaining gene expression differences between tumors: A pre-specified test in nine cancer types\n\nSHORTTITLE: Promoter methylation versus accessibility in tumor gene expression')
sub1('(H.A.O.)', '(HAO)'); sub1('(A.Alg.)', '(AAlg)')
# abstract (<= 300 words, no headings, no citations, specialist abbreviations avoided) and author summary (150-200 words, first person)
pre, rest = src.split('## Simple Summary', 1); _, rest = rest.split('**Keywords:**', 1); rest = rest.split('\n', 1)[1]
FRONT = """## Abstract
Promoter DNA methylation is widely read as marking gene silencing in tumors, but it is rarely compared with promoter chromatin accessibility measured in the same tumors. In 73 primary breast tumors, accessibility explained far more of the variation in expression between tumors than methylation did. We tested this in other cancer types, using primary tumors from The Cancer Genome Atlas with matched chromatin accessibility, DNA methylation array and RNA sequencing data, under an analysis plan whose hash was recorded before any non-breast values were read. For each gene and cancer type, we measured how well linear models of expression on promoter methylation, accessibility or both predicted held-out tumors (leave-one-out cross-validated R²), summarized this by the median across genes and combined cancer types by random-effects meta-analysis. In nine test types (191 tumors), adding methylation to accessibility did not improve prediction (pooled median gain −0.046; 95% CI −0.060 to −0.032; co-primary criterion met), and in 266 tumors pooled within type the gain was 0.003 (−0.001 to 0.008). Relative to predicting each tumor by its type mean, methylation alone explained a median −4% to 5% of expression variance per type and 2.1% pooled, against 17.2% for accessibility. Accessibility outperformed methylation on average (pooled difference 0.130; 0.053 to 0.207) but in only seven of nine types (not prostate or stomach), missing the co-primary consistency criterion. Promoter methylation and accessibility were consistently but modestly anticorrelated (pooled median Spearman ρ −0.27). In exploratory analyses, 59 genes, including zinc-finger, germline and imprinted genes, were methylation-informative in at least five of ten cohorts. Across cancer types, promoter methylation carries little information about expression differences between tumors beyond promoter accessibility, except for a recurring set of genes. Outside such genes, a difference in promoter methylation between tumors is weak evidence that a gene is silenced.

## Author summary
Cells switch genes on and off partly through chemical marks on DNA. One such mark, methylation at the start of a gene, is often taken as a sign that the gene is switched off, and cancer researchers compare it between tumors to find disease markers. But the start of a gene can also be open or closed to the cell's machinery, and this openness can be measured directly. We asked which of the two tells us more about why a gene is more active in some tumors than in others of the same cancer type. We first studied breast tumors, then fixed our tests in advance and recorded a fingerprint of that plan publicly before we looked at nine other cancer types. In those tumors, knowing the methylation added almost nothing once openness was known, and methylation on its own explained only a few percent of the differences between tumors. Openness did better on average, although not in prostate or stomach cancer. Methylation did matter for a recurring group of genes, including genes normally active only in sperm and egg cells. Outside such genes, a difference in methylation alone is weak evidence that a gene has been switched off.
"""
src = pre + FRONT + rest
# headings: unnumbered, sentence case, at most three levels; Methods kept before Results (explained in the cover letter)
H = {'## 1. Introduction': '## Introduction', '## 2. Materials and Methods': '## Materials and methods',
     '### 2.1. Study Design and Analysis Plans': '### Study design and analysis plans', '### 2.2. Data': '### Data',
     '### 2.3. Cohorts': '### Cohorts', '### 2.4. Promoter Features': '### Promoter features',
     '### 2.5. Models and Per-Type Statistics': '### Models and per-type statistics', '### 2.6. Pre-Specified Criteria': '### Pre-specified criteria',
     '### 2.7. Secondary Analyses': '### Secondary analyses', '### 2.8. Negative Controls': '### Negative controls',
     '### 2.9. Post Hoc Analyses': '### Post hoc analyses', '### 2.10. Software and Reproducibility': '### Software, reproducibility and use of generative AI',
     '## 3. Results': '## Results', '### 3.1. Cohorts': '### Cohorts analyzed',
     '### 3.2. Methylation Alone Explained Little of the Variation in Expression Between Tumors': '### Methylation alone explained little of the variation in expression between tumors',
     '### 3.3. Methylation Added Little or Nothing to Accessibility': '### Methylation added little or nothing to accessibility',
     '### 3.4. Accessibility Outperformed Methylation on Average but Not in Every Type': '### Accessibility outperformed methylation on average but not in every type',
     '### 3.5. Methylation and Accessibility Were Modestly Coupled': '### Methylation and accessibility were modestly coupled',
     '### 3.6. Robustness': '### Robustness', '### 3.7. Exploratory: Genes Where Methylation Is Informative': '### Exploratory: Genes for which methylation is informative',
     '## 4. Discussion': '## Discussion', '## 5. Conclusions': '## Conclusions'}
for k, v in H.items(): sub1(k + '\n', v + '\n')
sub1('(Section 2.7)', '(see Secondary analyses)')
sub1('described in Section 2.5;', 'described under Models and per-type statistics;')
sub1('mentioned in Section 2.9.', 'listed under Post hoc analyses.')
sub1('as explained in Section 3.3.', 'as explained in the Results.')
# abbreviations defined at first use (no abbreviations list in PLOS)
sub1('As specified in the plan, CV-R² was', 'As specified in the plan, the cross-validated R² (CV-R²) was')
sub1('variable in all three layers: methylation SD ≥ 0.05', 'variable in all three layers: methylation standard deviation (SD) ≥ 0.05')
# ethics statement in Methods (PLOS requirement for research using human data)
sub1('### Data\n', 'The study is reported following the STROBE guidelines for observational studies (S1 Checklist).\n\n### Ethics statement\nThis study is a secondary analysis of publicly available, de-identified data from The Cancer Genome Atlas (TCGA). TCGA specimens were obtained from patients with appropriate consent from the relevant institutional review board of each tissue source site [@tcga2012lusc]. The form of consent (written or oral) was determined by each site\'s board, and individual consent records are not available to secondary users of the data. The authors had no access to identifying information and collected no new data, so no further institutional review board approval was required for this analysis.\n\n### Data\n')
# URLs in the text become numbered references
sub1('are available at https://github.com/MohannadBanat/brca-promoter-methylation-accessibility (archived version {{VERSION}}: https://doi.org/{{DOI}}).',
     'are available in the project repository [@githubrepo] and archived on Zenodo as version {{VERSION}} [@pancan2026zenodo].')
# data sources are cited where the data are described (PLOS data policy: identifiers where data are mentioned)
sub1('obtained from the NCI Genomic Data Commons (GDC) publication page;', 'obtained from the NCI Genomic Data Commons (GDC) publication page [@gdcatac];')
sub1('GDC harmonized SeSAMe level-3 beta values', 'GDC harmonized [@gdcportal] SeSAMe level-3 beta values')
sub1('probes flagged by the general mask of the same resource removed [@zhou2017].', 'probes flagged by the general mask of the same resource removed [@zhou2017; @infiniumanno].')
sub1('from the UCSC Xena TCGA hub [@goldman2020].', 'from the UCSC Xena TCGA hub [@goldman2020; @xenahub].')
sub1('ABSOLUTE estimates from the TCGA PanCancer Atlas [@carter2012].', 'ABSOLUTE estimates from the TCGA PanCancer Atlas [@carter2012; @pancanatlas].')
# supporting information naming (S1 Table ...)
src = src.replace('Supplementary Tables S4 and S5', 'S4 and S5 Tables')
src = re.sub(r'Supplementary Table S(\d)', r'S\1 Table', src)
# figures: "Fig" in text and captions (title + legend), placed after the first-citing paragraph by the builders
src = re.sub(r'\bFigure (\d)', r'Fig \1', src).replace('Figures ', 'Figs ')
for n, title, old_head in [
    ('1', 'Cross-validated R² of methylation, accessibility and combined models relative to the cancer-type mean.', '**Fig 1.** '),
    ('2', 'Forest plots of the pre-specified primary measures D and G.', "**Fig 2.** Forest plots of the pre-specified primary measures, on the plan's scale. "),
    ('3', 'Genes for which promoter methylation is informative (exploratory).', '**Fig 3.** Genes for which promoter methylation is informative (exploratory). ')]:
    lead = "Both measures are on the plan's scale. " if n == '2' else ''
    sub1(old_head, f'FIGCAP: {n}|{title}|{lead}')
sub1('## Figure legends', '## Figures')
# back matter: funding, contributions, competing interests and data availability go in the submission form (PLOS rule)
back = src[src.index('BACK: Supplementary Materials'):src.index('## References')]
NEW = """SI: S1 Checklist|STROBE checklist.|Items of the STROBE statement for observational studies and the section of the manuscript where each is addressed.
SI: S1 Table|Deviations from the two committed analysis plans and their timing.|Includes the full SHA-256 hashes of both plans and of each logged change.
SI: S2 Table|Per-gene cross-validated R² in every cohort.|Methylation-only, accessibility-only and combined models for the nine test types and breast.
SI: S3 Table|Breast discovery cohort: detailed results.|Includes the Basal-versus-luminal comparison, exploratory in this paper.
SI: S4 Table|Post hoc analyses.|Deviations log entries 3–5: gene selection within the jackknife, probe-number strata, two-state methylation model, ATAC-seq quality, single-predictor null, CV-R² relative to the type mean, pooled coupling, Hartung–Knapp–Sidik–Jonkman and prediction intervals.
SI: S5 Table|Full per-type results.|Gene counts, variance analysis, coupling, negative controls and secondary analyses S1–S7; exploratory results for the eight non-breast types with 5–14 tumors.
SI: S6 Table|Methylation-informative genes and their recurrence across cohorts.|Genes with methylation-only CV-R² > 0.3, counts per cohort, recurrence, and comparison with random genes and with accessibility-informative genes.
ACK: The authors thank The Cancer Genome Atlas Research Network and the TCGA ATAC-seq Analysis Working Group for making the data openly available. During the preparation of this study, the authors used Claude (Anthropic; models Claude Fable 5.2 and Claude Opus 5.5, accessed through claude.ai, November 2026) to help design the analysis plans, write and run the analysis code, search the literature, prepare the figures and draft the manuscript, as described in Materials and methods. The authors reviewed and edited the output and take full responsibility for the content of this publication.
"""
src = src.replace(back, NEW)
src = re.sub(r'\nABBR: .*', '', src)   # PLOS has no abbreviations list; abbreviations are defined at first use
assert 'Supplementary' not in src.split('SI: S1')[0] and 'Section ' not in src and 'mdpi' not in src.lower()
open(sys.argv[2], 'w', encoding='utf-8').write(src)
print('ok')
