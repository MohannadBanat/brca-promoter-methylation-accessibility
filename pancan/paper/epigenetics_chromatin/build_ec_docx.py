"""Build the Epigenetics & Chromatin (BMC) Research manuscript as plain Word: double spacing, continuous line numbers,
page numbers, no page breaks, figures uploaded separately (titles and legends in the text), tables as Word tables without shading.
Order: title page, abstract, keywords, Background, Methods, Results, Discussion, Conclusions, abbreviations, additional files,
declarations, references, figure titles and legends, tables.
Run: python3 -I build_ec_docx.py <manuscript_source_ec.md> <out.docx>"""
import re, sys
from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt, Cm

SRC, OUT = sys.argv[1:3]
L = open(SRC, encoding='utf-8').read().split('\n')
doc = Document()
sec = doc.sections[0]; sec.page_width, sec.page_height = Cm(21), Cm(29.7)
for m in ('left_margin', 'right_margin', 'top_margin', 'bottom_margin'): setattr(sec, m, Cm(2.5))
ln = OxmlElement('w:lnNumType'); ln.set(qn('w:countBy'), '1'); ln.set(qn('w:restart'), 'continuous'); ln.set(qn('w:distance'), '284')
sp = sec._sectPr; sp.insert(list(sp).index(sp.find(qn('w:pgMar'))) + 1, ln)
st = doc.styles['Normal']; st.font.name = 'Times New Roman'; st.font.size = Pt(12)
st.element.rPr.rFonts.set(qn('w:eastAsia'), 'Times New Roman')
pf = st.paragraph_format; pf.line_spacing_rule = WD_LINE_SPACING.DOUBLE; pf.space_after = Pt(0); pf.space_before = Pt(0)
# page number footer
fp = sec.footer.paragraphs[0]; fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
def field(p, instr):
    r = p.add_run(); a = OxmlElement('w:fldChar'); a.set(qn('w:fldCharType'), 'begin'); r._r.append(a)
    r = p.add_run(); t = OxmlElement('w:instrText'); t.set(qn('xml:space'), 'preserve'); t.text = instr; r._r.append(t)
    r = p.add_run(); b = OxmlElement('w:fldChar'); b.set(qn('w:fldCharType'), 'end'); r._r.append(b)
field(fp, 'PAGE')

def runs(p, text, bold=False, size=None):
    for tok in re.split(r'(\*\*[^*]+\*\*|\*[^*]+\*|\^[^^]+\^)', text):
        if not tok: continue
        b, i, sup = bold, False, False
        if tok.startswith('**'): tok, b = tok[2:-2], True
        elif tok.startswith('*') and len(tok) > 1: tok, i = tok[1:-1], True
        elif tok.startswith('^'): tok, sup = tok[1:-1], True
        r = p.add_run(tok.replace('\\*', '*')); r.bold = b or None; r.italic = i or None
        if sup: r.font.superscript = True
        if size: r.font.size = Pt(size)
def para(text='', bold=False, align=None, size=None, space_before=0, keep=False):
    p = doc.add_paragraph()
    if text: runs(p, text, bold, size)
    if align == 'c': p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(space_before)
    if keep: p.paragraph_format.keep_with_next = True
    return p
def head(text, level):
    p = para(text, bold=True, size=14 if level == 1 else 12, space_before=12 if level == 1 else 6, keep=True)
    if level == 2: p.runs[0].italic = True
    return p

# ---- parse ----
title = next(l[2:] for l in L if l.startswith('# '))
authors = next(l[8:].strip() for l in L if l.startswith('AUTHORS:'))
affils = [l[6:].strip().split('|', 1) for l in L if l.startswith('AFFIL:')]
ABBR = [l[5:].strip().split('|', 1) for l in L if l.startswith('ABBR:')]
ADD = [l[8:].strip().split('|') for l in L if l.startswith('ADDFILE:')]
DECL = [l[5:].strip().split('|', 1) for l in L if l.startswith('DECL:')]
FT = {l[9:].split('|')[0].strip(): l.split('|', 1)[1] for l in L if l.startswith('FIGTITLE:')}
FL = {l[10:].split('|')[0].strip(): l.split('|', 1)[1] for l in L if l.startswith('FIGLEGEND:')}
i0 = L.index('## Abstract'); ik = next(i for i, l in enumerate(L) if l.startswith('**Keywords:**'))
abstract = [l for l in L[i0 + 1:ik] if l.strip()]
keywords = L[ik].replace('**Keywords:**', '').strip()
ib = L.index('## Background'); it = L.index('## Tables'); ifg = L.index('## Figures'); ir = L.index('## References')
body = L[ib:it]; tables = L[it + 1:ifg]; refs = [l for l in L[ir + 1:] if re.match(r'^\d+\. ', l)]

# ---- title page ----
para(title, bold=True, size=14, align='c')
para()
# authors: "Name ^1,\*^" -> superscripts; corresponding marked with *
a = doc.add_paragraph(); a.alignment = WD_ALIGN_PARAGRAPH.CENTER
for k, part in enumerate(re.split(r'\^([^^]+)\^', authors.replace('\\*', '*'))):
    if k % 2 == 0:
        if part: a.add_run(part)
    else:
        r = a.add_run(part); r.font.superscript = True
para()
for num, txt in affils:
    num = num.replace('\\*', '*')
    txt = re.sub(r'; [\w.\-]+@[\w.\-]+$', '', txt.strip())  # emails of non-corresponding authors go in the submission system
    if num == '*':
        p = para(); r = p.add_run('*Correspondence: '); r.bold = True
        p.add_run(txt.replace('Correspondence: ', ''))
    else:
        p = para(); r = p.add_run(num); r.font.superscript = True; p.add_run(' ' + txt)
para()
# ---- abstract ----
head('Abstract', 1)
for l in abstract: p = para(); runs(p, l)
p = para(space_before=6); r = p.add_run('Keywords: '); r.bold = True; p.add_run(keywords)
# ---- body ----
buf = []
def flush():
    if buf: p = para(); runs(p, ' '.join(buf)); buf.clear()
for l in body:
    if l.startswith('### '): flush(); head(l[4:], 2)
    elif l.startswith('## '): flush(); head(l[3:], 1)
    elif not l.strip(): flush()
    else: buf.append(l.strip())
flush()
# ---- abbreviations ----
head('List of abbreviations', 1)
for k, v in ABBR:
    p = para(); p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.DOUBLE; runs(p, f'{k}: {v}')
# ---- additional files ----
head('Supplementary information', 1)
for name, ext, ttl, desc in ADD:
    p = para(); r = p.add_run(f'{name} ({ext}). '); r.bold = True; runs(p, f'{ttl}. {desc}')
# ---- declarations ----
head('Declarations', 1)
for h, t in DECL:
    head(h, 2); p = para(); runs(p, t)
# ---- references ----
head('References', 1)
for r_ in refs:
    p = para(); runs(p, r_)
# ---- figures ----
head('Figure titles and legends', 1)
for n in sorted(FT):
    p = para(space_before=6); r = p.add_run(f'Figure {n}. {FT[n].strip()}'); r.bold = True
    p = para(); runs(p, FL[n].strip())
# ---- tables ----
head('Tables', 1)
blocks, cur = [], []
for l in tables:
    if l.startswith('**Table'):
        if cur: blocks.append(cur)
        cur = [l]
    elif cur is not None and l.strip(): cur.append(l)
if cur: blocks.append(cur)
def cell_text(c, text, bold=False):
    c.text = ''; p = c.paragraphs[0]; p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE
    runs(p, text, bold, size=9)
for b in blocks:
    cap = b[0]; rows = [l for l in b[1:] if l.startswith('|') and not re.match(r'^\|[-| ]+\|$', l)]; notes = [l for l in b[1:] if not l.startswith('|')]
    p = para(space_before=12, keep=True); runs(p, cap)
    cells = [[c.strip() for c in r.strip('|').split('|')] for r in rows]
    t = doc.add_table(rows=len(cells), cols=len(cells[0])); t.style = 'Table Grid'
    for i, row in enumerate(cells):
        for j, v in enumerate(row): cell_text(t.cell(i, j), v, bold=(i == 0))
    for n_ in notes: p = para(); runs(p, n_, size=10)
doc.core_properties.title = title; doc.core_properties.author = 'Abu Owida H, Alsarhan A, Banat M, Al-Fraihat D, Algarni A'
doc.save(OUT)
# report
import docx as _d
d = _d.Document(OUT); txt = '\n'.join(p.text for p in d.paragraphs)
print('paragraphs', len(d.paragraphs), 'tables', len(d.tables), 'words', len(txt.split()))
for n in sorted(FT): print('fig', n, 'title words', len(FT[n].split()), 'legend words', len(re.sub(r'\*', '', FL[n]).split()))
for b in blocks: print('table title words', len(re.sub(r'\*\*Table \d+\.\*\*', '', b[0]).split()))
