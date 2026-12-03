"""Derive the Epigenetics & Chromatin (BMC Research article) keyed manuscript from the Cancers keyed manuscript.
Text, numbers and citations are unchanged except where the journal format requires it (listed below)."""
import re, sys
src = open(sys.argv[1], encoding='utf-8').read()
def sub1(old, new):
    global src
    assert src.count(old) == 1, (src.count(old), old[:80]); src = src.replace(old, new)

# --- correspondence initials in BMC style ---
sub1('(H.A.O.)', '(HAO)'); sub1('(A.Alg.)', '(AAlg)')
# --- title (sentence case) ---
sub1('# Promoter DNA Methylation Adds Little to Promoter Chromatin Accessibility in Explaining Gene Expression Differences Between Tumors: A Pre-Specified Test in Nine Cancer Types',
     '# Promoter DNA methylation adds little to promoter chromatin accessibility in explaining gene expression differences between tumors: a pre-specified test in nine cancer types')
# --- Simple Summary removed; abstract restructured (Background / Results / Conclusions, no references) ---
pre, rest = src.split('## Simple Summary', 1); _, rest = rest.split('## Abstract', 1); _, rest = rest.split('**Keywords:**', 1)
ABS = """## Abstract
**Background:** Promoter DNA methylation is widely read as marking gene silencing in tumors but is rarely compared with promoter chromatin accessibility measured in the same tumors. In 73 primary breast tumors, accessibility explained far more of the variation in expression between tumors than methylation did. We tested this in other cancer types, using primary tumors from The Cancer Genome Atlas with matched ATAC-seq, HumanMethylation450 and RNA-seq data, under an analysis plan whose hash was recorded before any non-breast values were read. For each gene and cancer type, the leave-one-out cross-validated R² of linear models of expression on promoter methylation, accessibility or both was summarized by its median, and cancer types were combined by random-effects meta-analysis.

**Results:** In nine test types (191 tumors), adding methylation to accessibility did not improve prediction (pooled median gain −0.046; 95% CI −0.060 to −0.032; co-primary criterion met), and in 266 tumors pooled within type the gain was 0.003 (−0.001 to 0.008). Relative to predicting each tumor by its type mean, methylation alone explained a median −4% to 5% of expression variance per type and 2.1% pooled, against 17.2% for accessibility. Accessibility outperformed methylation on average (pooled difference 0.130; 0.053 to 0.207) but in only seven of nine types (not prostate or stomach), missing the co-primary consistency criterion. Across tumors, promoter methylation and accessibility were consistently but modestly anticorrelated (pooled median Spearman ρ −0.27). In exploratory analyses, 59 genes, including zinc-finger, germline and imprinted genes, were methylation-informative in at least five of ten cohorts.

**Conclusions:** Across cancer types, promoter methylation carries little information about expression differences between tumors beyond promoter accessibility, except for a recurring set of genes that includes zinc-finger, germline and imprinted genes. Outside such genes, a difference in promoter methylation between tumors is weak evidence that a gene is silenced.

**Keywords:**"""
src = pre + ABS + rest
# --- section headings: BMC order Background, Methods, Results, Discussion, Conclusions; unnumbered, sentence case ---
H = {'## 1. Introduction': '## Background', '## 2. Materials and Methods': '## Methods',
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
     '### 3.6. Robustness': '### Robustness', '### 3.7. Exploratory: Genes Where Methylation Is Informative': '### Exploratory: genes for which methylation is informative',
     '## 4. Discussion': '## Discussion', '## 5. Conclusions': '## Conclusions'}
for k, v in H.items(): sub1(k + '\n', v + '\n')
# --- cross-references to numbered sections ---
sub1('(Section 2.7)', '(see Secondary analyses)')
sub1('described in Section 2.5;', 'described under Models and per-type statistics;')
sub1('mentioned in Section 2.9.', 'listed under Post hoc analyses.')
sub1('as explained in Section 3.3.', 'as explained in the Results.')
sub1('The asymmetry noted in the Introduction', 'The asymmetry noted in the Background')
# --- URLs in the text become numbered references (BMC rule) ---
sub1('are available at https://github.com/MohannadBanat/brca-promoter-methylation-accessibility (archived version {{VERSION}}: https://doi.org/{{DOI}}).',
     'are available in the project repository [@githubrepo] and archived on Zenodo as version {{VERSION}} [@pancan2026zenodo].')
# --- supplementary tables become Additional file 1 ---
src = src.replace('Supplementary Tables S4 and S5', 'Additional file 1: Tables S4 and S5').replace('Supplementary Table S', 'Additional file 1: Table S')
assert 'Supplementary' not in src.split('BACK:')[0], 'leftover'
# --- figure titles (<= 15 words) separated from legends ---
sub1('**Figure 1.** Median per-gene cross-validated R² (95% jackknife CI) relative to the cancer-type mean, for the methylation-only',
     'FIGTITLE: 1|Cross-validated R² of methylation, accessibility and combined models relative to the cancer-type mean\nFIGLEGEND: 1|Median per-gene cross-validated R² (95% jackknife CI) relative to the cancer-type mean, for the methylation-only')
sub1('**Figure 2.** Forest plots of the pre-specified primary measures, on the plan\'s scale. ',
     "FIGTITLE: 2|Forest plots of the pre-specified primary measures D and G\nFIGLEGEND: 2|Both measures are on the plan's scale. ")
sub1('**Figure 3.** Genes for which promoter methylation is informative (exploratory). ',
     'FIGTITLE: 3|Genes for which promoter methylation is informative (exploratory)\nFIGLEGEND: 3|')
sub1('## Figure legends', '## Figures')
# --- back matter: BMC Declarations ---
back = src[src.index('BACK: Supplementary Materials'):src.index('## References')]
DECL = """ADDFILE: Additional file 1|.xlsx|Supplementary Tables S1–S6|Table S1: Deviations from the two committed analysis plans and their timing. Table S2: Per-gene cross-validated R² in every cohort. Table S3: Breast discovery cohort, detailed results, including the Basal-versus-luminal comparison. Table S4: Post hoc analyses. Table S5: Full per-type results, including negative controls, secondary analyses and exploratory results for the eight non-breast types with 5–14 tumors. Table S6: Methylation-informative genes and their recurrence across cohorts.
DECL: Ethics approval and consent to participate|This study is a secondary analysis of publicly available, de-identified data from The Cancer Genome Atlas (TCGA). Tissue collection, informed consent and ethics approval were obtained by the original TCGA investigators under the oversight of their institutional review boards. No new data were collected, and no further ethics approval was required for this analysis.
DECL: Consent for publication|Not applicable.
DECL: Availability of data and materials|All data analyzed in this study are publicly available: ATAC-seq peak calls, normalized counts and quality statistics from the GDC ATACseq-AWG publication page [@gdcatac]; harmonized methylation beta values from the GDC Data Portal [@gdcportal]; RNA-seq from the UCSC Xena TCGA hub [@xenahub]; probe annotations and masks from the Zhou lab InfiniumAnnotation resource [@infiniumanno]; and ABSOLUTE purity from the TCGA PanCancer Atlas [@pancanatlas]. The code, both committed analysis plans with their SHA-256 hashes, the deviations logs, all outputs and input checksums generated during the current study are available in the Zenodo repository, https://doi.org/{{DOI}} [@pancan2026zenodo]. Project name: brca-promoter-methylation-accessibility. Project home page: https://github.com/MohannadBanat/brca-promoter-methylation-accessibility. Archived version: {{VERSION}}, https://doi.org/{{DOI}}. Operating system: platform independent. Programming language: Python 3. Other requirements: NumPy, pandas, SciPy, Matplotlib and openpyxl (versions given in Methods). License: MIT. Any restrictions to use by non-academics: none.
DECL: Competing interests|The authors declare that they have no competing interests.
DECL: Funding|This research was financially supported by the Deanship of Scientific Research and Graduate Studies at King Khalid University under research grant number R.G.P.2/191/47.
DECL: Authors' contributions|HAO and MB conceived the study. MB designed the analysis, wrote the software, curated the data, carried out the formal analysis, prepared the figures and wrote the original draft. HAO supervised the study. AAlg acquired the funding. HAO, AAls, MB, DAF and AAlg reviewed and edited the manuscript. All authors read and approved the final manuscript.
DECL: Acknowledgements|The authors thank The Cancer Genome Atlas Research Network and the TCGA ATAC-seq Analysis Working Group for making the data openly available. During the preparation of this study, the authors used Claude (Anthropic; models Claude Fable 5.2 and Claude Opus 5.5, accessed through claude.ai, November 2026) to help design the analysis plans, write and run the analysis code, search the literature, prepare the figures and draft the manuscript, as described in Methods. The authors reviewed and edited the output and take full responsibility for the content of this publication.
"""
src = src.replace(back, DECL)
open(sys.argv[2], 'w', encoding='utf-8').write(src)
print('ok', len(src))
