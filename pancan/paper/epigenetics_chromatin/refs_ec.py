"""Reference library in BMC (Vancouver) style, converted from the MDPI library, plus the web resources the BMC rules require as numbered references."""
import re, sys
sys.path.insert(0, __file__.rsplit('/', 1)[0]); sys.path.insert(0, __file__.rsplit('/', 2)[0]); from refs import REFS as M
def authors(a):
    a = a.strip().rstrip('.')
    parts = [x.strip() for x in a.split(';')]
    out = []
    for x in parts:
        if x in ('et al', 'et al.'): out.append('et al'); continue
        sur, _, ini = x.partition(',')
        ini = ini.replace('.', '').replace(' ', '')
        out.append(f'{sur.strip()} {ini}'.strip())
    s = ', '.join(o for o in out if o != 'et al')
    return s + (', et al.' if 'et al' in out else '.')
def conv(k, s):
    m = re.match(r'^(.*?\.) (.+?)\. \*(.+?)\* \*\*(\d{4})\*\*, \*(.+?)\*, (.+?)\. (https://doi\.org/\S+)$', s)
    if not m: return None
    au, ti, jo, yr, vol, pg, doi = m.groups()
    jo = jo.replace('.', '')
    pg = pg.replace('–', '-')
    return f'{authors(au)} {ti}. {jo}. {yr};{vol}:{pg}. {doi}'
REFS = {}
for k, s in M.items():
    c = conv(k, s)
    if c: REFS[k] = c
REFS['efron1982'] = 'Efron B. The jackknife, the bootstrap and other resampling plans. Philadelphia: Society for Industrial and Applied Mathematics; 1982. https://doi.org/10.1137/1.9781611970319'
REFS['breast2026zenodo'] = ('Abu Owida H, Alsarhan A, Banat M, Al-Fraihat D, Algarni A. Promoter chromatin accessibility outperforms promoter DNA methylation in explaining gene expression in primary breast tumors: code, analysis plan and results, version 1.0.1. Zenodo. 2026. https://doi.org/10.5281/zenodo.24294127')
REFS['pancan2026zenodo'] = ('Abu Owida H, Alsarhan A, Banat M, Al-Fraihat D, Algarni A. Promoter DNA methylation and promoter chromatin accessibility as explanations of gene expression in primary tumors: breast discovery analysis and pre-specified pan-cancer test in TCGA (code, analysis plans and results), version 2.0.0. Zenodo. 2026. https://doi.org/10.5281/zenodo.24627804')
ACC = 'Accessed 4 Dec 2026.'
REFS['githubrepo'] = f'Banat M. brca-promoter-methylation-accessibility. GitHub. https://github.com/MohannadBanat/brca-promoter-methylation-accessibility. {ACC}'
REFS['gdcatac'] = f'National Cancer Institute Genomic Data Commons. ATACseq-AWG: the chromatin accessibility landscape of primary human cancers. https://gdc.cancer.gov/about-data/publications/ATACseq-AWG. {ACC}'
REFS['gdcportal'] = f'National Cancer Institute Genomic Data Commons. GDC Data Portal. https://portal.gdc.cancer.gov. {ACC}'
REFS['xenahub'] = f'University of California Santa Cruz. UCSC Xena: TCGA hub. https://xenabrowser.net. {ACC}'
REFS['infiniumanno'] = f'Zhou W. InfiniumAnnotation: Infinium DNA methylation BeadChip probe annotations and masks. https://zwdzwd.github.io/InfiniumAnnotation. {ACC}'
REFS['pancanatlas'] = f'National Cancer Institute Genomic Data Commons. PanCanAtlas publications. https://gdc.cancer.gov/about-data/publications/pancanatlas. {ACC}'
missing = [k for k in M if k not in REFS]; assert not missing, missing
if __name__ == '__main__':
    for k, v in REFS.items(): print(k, '|', v)
