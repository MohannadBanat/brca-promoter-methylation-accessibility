"""PLOS Genetics manuscript as Word: double spacing, continuous line numbers, page numbers; title page; abstract;
author summary; body with each table and figure caption directly after the paragraph that first cites it;
acknowledgments; references; supporting information captions. Figures are uploaded as Fig1.tif etc.
Run: python3 -I build_plos_docx.py <manuscript_source_plos.md> <out.docx>"""
import re, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from parse_plos import parse
from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt, Cm
D = parse(sys.argv[1]); OUT = sys.argv[2]
doc = Document(); sec = doc.sections[0]; sec.page_width, sec.page_height = Cm(21.59), Cm(27.94)
for m in ('left_margin', 'right_margin', 'top_margin', 'bottom_margin'): setattr(sec, m, Cm(2.54))
ln = OxmlElement('w:lnNumType'); ln.set(qn('w:countBy'), '1'); ln.set(qn('w:restart'), 'continuous'); ln.set(qn('w:distance'), '284')
sp = sec._sectPr; sp.insert(list(sp).index(sp.find(qn('w:pgMar'))) + 1, ln)
st = doc.styles['Normal']; st.font.name = 'Times New Roman'; st.font.size = Pt(12)
st.element.rPr.rFonts.set(qn('w:eastAsia'), 'Times New Roman')
st.paragraph_format.line_spacing_rule = WD_LINE_SPACING.DOUBLE; st.paragraph_format.space_after = Pt(0)
fp = sec.footer.paragraphs[0]; fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
for kind, val in (('begin', None), ('instr', 'PAGE'), ('end', None)):
    r = fp.add_run()
    if kind == 'instr':
        t = OxmlElement('w:instrText'); t.set(qn('xml:space'), 'preserve'); t.text = val; r._r.append(t)
    else:
        f = OxmlElement('w:fldChar'); f.set(qn('w:fldCharType'), kind); r._r.append(f)
def runs(p, text, bold=False, size=None, italic=False):
    for tok in re.split(r'(\*\*[^*]+\*\*|\*[^*]+\*|\^[^^]+\^)', text):
        if not tok: continue
        b, i, sup = bold, italic, False
        if re.fullmatch(r'\*\*[^*]+\*\*', tok): tok, b = tok[2:-2], True
        elif re.fullmatch(r'\*[^*]+\*', tok): tok, i = tok[1:-1], True
        elif re.fullmatch(r'\^[^^]+\^', tok): tok, sup = tok[1:-1], True
        r = p.add_run(tok.replace('\\*', '*')); r.bold = b or None; r.italic = i or None
        if sup: r.font.superscript = True
        if size: r.font.size = Pt(size)
def para(text='', bold=False, size=None, before=0, keep=False, center=False):
    p = doc.add_paragraph()
    if text: runs(p, text, bold, size)
    p.paragraph_format.space_before = Pt(before)
    if keep: p.paragraph_format.keep_with_next = True
    if center: p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    return p
def head(t, lvl):
    p = para(t, bold=True, size=14 if lvl == 1 else 12, before=12 if lvl == 1 else 6, keep=True)
    return p
# title page
para(D['title'], bold=True, size=16)
p = para(); r = p.add_run('Short title: '); r.bold = True; p.add_run(D['short'])
p = para(before=6)
for k, part in enumerate(re.split(r'\^([^^]+)\^', D['authors'].replace('\\*', '*'))):
    if k % 2 == 0:
        if part: p.add_run(part.replace(' and ', ', '))
    else: r = p.add_run(part); r.font.superscript = True
for num, txt in D['affils']:
    num = num.replace('\\*', '*')
    if num == '*':
        emails = re.findall(r'[\w.\-]+@[\w.\-]+\w', txt)
        para('* Corresponding authors: ' + '; '.join(emails), before=6)
    else:
        txt = re.sub(r'; [\w.\-]+@[\w.\-]+$', '', txt.strip())
        p = para(); r = p.add_run(num); r.bold = True; p.add_run(' ' + txt)
head('Abstract', 1); p = para(); runs(p, D['abstract'])
head('Author summary', 1); p = para(); runs(p, D['summary'])
def table(n):
    t = D['tables'][n]
    p = para(before=6, keep=True); r = p.add_run(f'Table {n}. '); r.bold = True; runs(p, t['title'], bold=True)
    rows = t['rows']; tb = doc.add_table(rows=len(rows), cols=len(rows[0])); tb.style = 'Table Grid'
    for i, row in enumerate(rows):
        for j, v in enumerate(row):
            c = tb.cell(i, j); c.text = ''; q = c.paragraphs[0]; q.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE
            runs(q, v, bold=(i == 0), size=9)
    for nt in t['notes']: p = para(); runs(p, nt, size=10)
def fig(n):
    title, leg = D['figcaps'][n]
    p = para(before=6); r = p.add_run(f'Fig {n}. '); r.bold = True; runs(p, title, bold=True); p.add_run(' '); runs(p, leg)
for kind, v in D['body']:
    if kind == 'h1': head(v, 1)
    elif kind == 'h2': head(v, 2)
    elif kind == 'p': runs(para(), v)
    elif kind == 'table': table(v)
    elif kind == 'fig': fig(v)
head('Acknowledgments', 1); runs(para(), D['ack'])
head('References', 1)
for i, r_ in enumerate(D['refs'], 1): runs(para(), f'{i}. {r_}')
head('Supporting information', 1)
for name, title, leg in D['si']:
    p = para(before=6); r = p.add_run(name + '. '); r.bold = True; runs(p, title, bold=True); p.add_run(' '); runs(p, leg)
doc.core_properties.title = D['title']; doc.core_properties.author = 'Abu Owida H, Alsarhan A, Banat M, Al-Fraihat D, Algarni A'
doc.save(OUT); print('saved', OUT)
