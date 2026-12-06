"""PLOS (Vancouver/ICMJE) reference library: first six authors then 'et al.', NLM journal abbreviations,
'Year;Vol: pages. doi: ...'. Author lists come from Crossref records (data/crossref_compact.json, fetched 6 Dec 2026);
titles, journals, volumes and pages from the checked MDPI library."""
import json, re, sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE)); from refs import REFS as M
CR = json.load(open(os.path.join(HERE, 'data', 'crossref_compact.json'), encoding='utf-8'))
def initials(given):
    parts = re.split(r'[\s\-]+', given.replace('.', ' ').strip())
    return ''.join(p[0].upper() for p in parts if p and p[0].isalpha())
def au_list(doi):
    a = CR[doi.lower()]['author']
    names = [f"{x['family']} {initials(x['given'])}".strip() if x['family'] else x['name'] for x in a]
    return (', '.join(names[:6]) + (', et al.' if len(names) > 6 else '.')), names
def parse(s):
    m = re.match(r'^(.*?\.) (.+?)\. \*(.+?)\* \*\*(\d{4})\*\*, \*(.+?)\*, (.+?)\. https://doi\.org/(\S+)$', s)
    return m.groups() if m else None
REFS, CHECK = {}, []
for k, s in M.items():
    p = parse(s)
    if not p: continue
    au_mdpi, ti, jo, yr, vol, pg, doi = p
    au, names = au_list(doi)
    first = au_mdpi.split(';')[0].split(',')[0].strip()
    CHECK.append((k, first, names[0].split(' ')[0] if names else '?', len(names)))
    jo = jo.replace('.', '')
    REFS[k] = f'{au} {ti}. {jo}. {yr};{vol}: {pg.replace("–", "-")}. doi: {doi}'
REFS['efron1982'] = 'Efron B. The jackknife, the bootstrap and other resampling plans. Philadelphia: Society for Industrial and Applied Mathematics; 1982. doi: 10.1137/1.9781611970319'
REFS['breast2026zenodo'] = ('Abu Owida H, Alsarhan A, Banat M, Al-Fraihat D, Algarni A. Promoter chromatin accessibility outperforms promoter DNA methylation in explaining gene expression in primary breast tumors: code, analysis plan and results. Version 1.0.1 [software]. Zenodo; 2026. doi: 10.5281/zenodo.24294127')
REFS['pancan2026zenodo'] = ('Abu Owida H, Alsarhan A, Banat M, Al-Fraihat D, Algarni A. Promoter DNA methylation and promoter chromatin accessibility as explanations of gene expression in primary tumors: breast discovery analysis and pre-specified pan-cancer test in TCGA (code, analysis plans and results). Version 2.0.0 [software]. Zenodo; 2026. doi: 10.5281/zenodo.24627804')
REFS['tcga2012lusc'] = 'Cancer Genome Atlas Research Network. Comprehensive genomic characterization of squamous cell lung cancers. Nature. 2012;489: 519-525. doi: 10.1038/nature11404'
C = '[cited 2026 Dec 6]'
REFS['githubrepo'] = f'Banat M. brca-promoter-methylation-accessibility [software]. GitHub; 2026 {C}. Available from: https://github.com/MohannadBanat/brca-promoter-methylation-accessibility'
REFS['gdcatac'] = f'National Cancer Institute Genomic Data Commons. ATACseq-AWG: the chromatin accessibility landscape of primary human cancers {C}. Available from: https://gdc.cancer.gov/about-data/publications/ATACseq-AWG'
REFS['gdcportal'] = f'National Cancer Institute Genomic Data Commons. GDC Data Portal [Internet] {C}. Available from: https://portal.gdc.cancer.gov'
REFS['xenahub'] = f'University of California Santa Cruz. UCSC Xena: TCGA hub [Internet] {C}. Available from: https://xenabrowser.net'
REFS['infiniumanno'] = f'Zhou W. InfiniumAnnotation: Infinium DNA methylation BeadChip probe annotations and masks [Internet] {C}. Available from: https://zwdzwd.github.io/InfiniumAnnotation'
REFS['pancanatlas'] = f'National Cancer Institute Genomic Data Commons. PanCanAtlas publications [Internet] {C}. Available from: https://gdc.cancer.gov/about-data/publications/pancanatlas'
assert not [k for k in M if k not in REFS]
if __name__ == '__main__':
    bad = [c for c in CHECK if c[1].lower() != c[2].lower()]
    print('first-author mismatches:', bad)
    print('author counts:', [(c[0], c[3]) for c in CHECK])
    for k in ('weber2007', 'efron1982'):
        if k in REFS: print(REFS[k])
    print(next(iter(REFS.values())))
