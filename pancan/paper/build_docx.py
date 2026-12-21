"""Manuscript as Word, in this order: title page (authors, affiliations,
e-mail addresses, correspondence, running title, statements); structured abstract and keywords; text; references; tables;
figure legends; supporting information. Double spacing, continuous line numbers and page numbers for review. Figures are
uploaded separately (Figure1.tif etc.).
Run: python3 -I build_docx.py <manuscript_source.md> <out.docx>"""
import re, sys
from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING, WD_BREAK, WD_COLOR_INDEX
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt, Cm
SRC, OUT = sys.argv[1:3]
L = open(SRC, encoding='utf-8').read().split('\n')
one = lambda key: next(l.split(':', 1)[1].strip() for l in L if l.startswith(key + ':'))
title = next(l[2:] for l in L if l.startswith('# '))
affils = [l[6:].strip().split('|', 1) for l in L if l.startswith('AFFIL:')]
stmts = [l[5:].strip().split('|', 1) for l in L if l.startswith('STMT:')]
si = [l[3:].strip().split('|') for l in L if l.startswith('SI:')]
caps = {}
for l in L:
    if l.startswith('FIGCAP:'):
        n, t, leg = l[7:].strip().split('|', 2); caps[n] = (t.strip(), leg.strip())
def block(a, b): return L[L.index(a) + 1:L.index(b)]
abstract = [x.strip() for x in block('## Abstract', '## Introduction') if x.strip() and not x.startswith('KEYWORDS:')]
tabs, cur = {}, None
for l in block('## Tables', '## Figure legends'):
    m = re.match(r'^\*\*Table (\d)\.\*\* (.*)$', l)
    if m: cur = m.group(1); tabs[cur] = {'title': m.group(2).strip(), 'rows': [], 'notes': []}; continue
    if cur is None or not l.strip(): continue
    if l.startswith('|'):
        if not re.match(r'^\|[-| ]+\|$', l): tabs[cur]['rows'].append([c.strip() for c in l.strip('|').split('|')])
    else: tabs[cur]['notes'].append(l.strip())
body, buf = [], []
def flush():
    if buf: body.append(('p', ' '.join(buf))); buf.clear()
for l in L[L.index('## Introduction'):L.index('## Tables')]:
    if l.startswith('### '): flush(); body.append(('h2', l[4:]))
    elif l.startswith('## '): flush(); body.append(('h1', l[3:]))
    elif not l.strip(): flush()
    else: buf.append(l.strip())
flush()
refs = [re.sub(r'^\d+\. ', '', l) for l in L[L.index('## References') + 1:] if re.match(r'^\d+\. ', l)]
# every table and figure is cited in the text, in order
txt = ' '.join(v for k, v in body if k == 'p')
ft = [int(x) for x in re.findall(r'\bFigures? (\d)', txt)]; tt = [int(x) for x in re.findall(r'(?<![S\d])\bTables? (\d)\b', txt)]
assert sorted(set(ft)) == [1, 2, 3] and sorted(set(tt)) == [1, 2, 3, 4], (ft, tt)
assert [x for i, x in enumerate(ft) if x not in ft[:i]] == [1, 2, 3] and [x for i, x in enumerate(tt) if x not in tt[:i]] == [1, 2, 3, 4]

doc = Document(); sec = doc.sections[0]; sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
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
    for tok in re.split(r'(\*\*[^*]+\*\*|\*[^*]+\*|\^[^^]+\^|\[e-mail to be added\])', text):
        if not tok: continue
        b, i, sup, hl = bold, italic, False, False
        if re.fullmatch(r'\*\*[^*]+\*\*', tok): tok, b = tok[2:-2], True
        elif re.fullmatch(r'\*[^*]+\*', tok): tok, i = tok[1:-1], True
        elif re.fullmatch(r'\^[^^]+\^', tok): tok, sup = tok[1:-1], True
        elif tok == '[e-mail to be added]': hl = True
        r = p.add_run(tok.replace('\\*', '*')); r.bold = b or None; r.italic = i or None
        if sup: r.font.superscript = True
        if hl: r.font.highlight_color = WD_COLOR_INDEX.YELLOW
        if size: r.font.size = Pt(size)
def para(text='', bold=False, size=None, before=0, keep=False):
    p = doc.add_paragraph()
    if text: runs(p, text, bold, size)
    p.paragraph_format.space_before = Pt(before)
    if keep: p.paragraph_format.keep_with_next = True
    return p
def head(t, lvl): return para(t, bold=True, size=14 if lvl == 1 else 12, before=12 if lvl == 1 else 6, keep=True)
def labelled(label, text, before=0):
    p = para(before=before); r = p.add_run(label + ': '); r.bold = True; runs(p, text); return p
def pagebreak(): doc.add_paragraph().add_run().add_break(WD_BREAK.PAGE)

# ---------------- title page
para(title, bold=True, size=16)
labelled('Running title', one('RUNNINGTITLE'), before=6)
p = para(before=6)
for k, part in enumerate(re.split(r'\^([^^]+)\^', one('AUTHORS').replace('\\*', '*'))):
    if k % 2 == 0:
        if part: p.add_run(part.replace(' and ', ', '))
    else: r = p.add_run(part); r.font.superscript = True
for num, t in affils:
    p = para(); r = p.add_run(num); r.font.superscript = True; p.add_run(' ' + t)
labelled('Author e-mail addresses', one('EMAILS'), before=6)
p = para(before=6); r = p.add_run('* Correspondence: '); r.bold = True
for k, c in enumerate(one('CORR').split('|')): runs(p, ('; ' if k else '') + c)
mw = len(re.sub(r'[*^]', '', txt).split()) + sum(len(h.split()) for k, h in body if k != 'p')
abw = len(' '.join(re.sub(r'\*\*(Background|Methods|Results|Conclusions):\*\*', '', a) for a in abstract).split())
labelled('Word counts', f'abstract {abw}; main text (Introduction to Conclusions) {mw}; tables 4; figures 3; references {len(refs)}', before=6)
for h, t in stmts:
    head(h, 2); runs(para(), t)
pagebreak()
# ---------------- abstract
head('Abstract', 1)
for a in abstract: runs(para(), a)
labelled('Keywords', one('KEYWORDS').replace(';', ','), before=6)
pagebreak()
# ---------------- text
for kind, v in body:
    if kind == 'h1': head(v, 1)
    elif kind == 'h2': head(v, 2)
    else: runs(para(), v)
head('References', 1)
for i, r_ in enumerate(refs, 1): runs(para(), f'{i}. {r_}')
# ---------------- tables (editable), each on its own page
for n in sorted(tabs):
    pagebreak(); t = tabs[n]
    p = para(keep=True); r = p.add_run(f'Table {n}. '); r.bold = True; runs(p, t['title'], bold=True)
    rows = t['rows']; tb = doc.add_table(rows=len(rows), cols=len(rows[0])); tb.style = 'Table Grid'
    for i, row in enumerate(rows):
        for j, v in enumerate(row):
            c = tb.cell(i, j); c.text = ''; q = c.paragraphs[0]; q.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE
            runs(q, v, bold=(i == 0), size=9)
    for nt in t['notes']:
        q = para(); q.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE; runs(q, nt, size=10)
# ---------------- figure legends and supporting information
pagebreak(); head('Figure legends', 1)
for n in sorted(caps):
    title_, leg = caps[n]
    p = para(before=6); r = p.add_run(f'Figure {n}. '); r.bold = True; runs(p, title_, bold=True); p.add_run(' '); runs(p, leg)
head('Supporting information', 1)
para('Additional supporting information can be found online in the Supporting Information section at the end of this article.')
for name, t_, leg in si:
    p = para(before=6); r = p.add_run(name + '. '); r.bold = True; runs(p, t_, bold=True); p.add_run(' '); runs(p, leg)
doc.core_properties.title = title; doc.core_properties.author = 'Abu Owida H, Alsarhan A, Banat M, Al-Fraihat D, Algarni A'
doc.core_properties.comments = ''
doc.save(OUT); print('saved', OUT, '| main-text words', mw, '| abstract words', abw)
