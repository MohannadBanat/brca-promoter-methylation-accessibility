"""PLOS Genetics manuscript as LaTeX on the official PLOS template (PLOS_latex_template.zip, 2025/2026 release):
preamble copied verbatim from the template, single .tex file, no graphics (figures uploaded separately),
captions after the first-citing paragraph, references typed in Vancouver style inside thebibliography.
Run: python3 -I build_plos_latex.py <manuscript_source_plos.md> <plos_latex_template.tex> <out.tex>"""
import re, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from parse_plos import parse
D = parse(sys.argv[1]); TPL = open(sys.argv[2], encoding='utf-8').read(); OUT = sys.argv[3]
preamble = TPL[:TPL.index('\\begin{document}')]
def esc(t):
    t = t.replace('\\*', '\x00STAR\x00')
    out = []
    for tok in re.split(r'(\*\*[^*]+\*\*|\*[^*]+\*|\^[^^]+\^)', t):
        if not tok: continue
        if re.fullmatch(r'\*\*[^*]+\*\*', tok): out.append('\\textbf{' + esc_plain(tok[2:-2]) + '}')
        elif re.fullmatch(r'\*[^*]+\*', tok): out.append('\\textit{' + esc_plain(tok[1:-1]) + '}')
        elif re.fullmatch(r'\^[^^]+\^', tok): out.append('\\textsuperscript{' + esc_plain(tok[1:-1]) + '}')
        else: out.append(esc_plain(tok))
    return ''.join(out).replace('\x00STAR\x00', '*')
def esc_plain(t):
    t = t.replace('\\', '\\textbackslash{}')
    for a, b in (('&', '\\&'), ('%', '\\%'), ('#', '\\#'), ('_', '\\_'), ('$', '\\$'), ('~', '\\textasciitilde{}')):
        t = t.replace(a, b)
    t = re.sub(r'−(\d[\d.]*)', r'$-\1$', t)          # signed numbers as one math object
    for a, b in (('−', '$-$'), ('±', '$\\pm$'), ('ρ', '$\\rho$'), ('≤', '$\\leq$'), ('≥', '$\\geq$'), ('′', "$'$"),
                 ('²', '\\textsuperscript{2}'), ('₀', '\\textsubscript{0}'), ('—', '---'), ('–', '--'),
                 ('<', '$<$'), ('>', '$>$'), ('^', '\\textasciicircum{}')):
        t = t.replace(a, b)
    return t
def cites(t):
    def rep(m):
        keys = []
        for part in m.group(1).split(', '):
            if '–' in part:
                a, b = part.split('–'); keys += [f'ref{i}' for i in range(int(a), int(b) + 1)]
            else: keys.append(f'ref{int(part)}')
        return '\x01CITE' + ','.join(keys) + '\x01'
    return re.sub(r' ?\[(\d+(?:(?:, |–)\d+)*)\]', rep, t)
def refs_in_text(t):
    t = re.sub(r'(?<!S\d )\bTable (\d)\b', lambda m: f'Table\x01REF table{m.group(1)}\x01', t)
    t = re.sub(r'\bFig (\d)', lambda m: f'Fig\x01REF fig{m.group(1)}\x01', t)
    t = re.sub(r'\bS(\d) (Table|Checklist)\b', lambda m: f'\x01NAMEREF S{m.group(1)}_{m.group(2)}\x01', t)
    return t
def tex(t):
    t = esc(refs_in_text(cites(t)))
    t = re.sub('\x01CITE([^\x01]+)\x01', lambda m: '~\\cite{' + m.group(1) + '}', t)
    t = re.sub('\x01REF ([^\x01]+)\x01', lambda m: '~\\ref{' + m.group(1) + '}', t)
    t = re.sub('\x01NAMEREF ([^\x01]+)\x01', lambda m: '\\nameref{' + m.group(1).replace('\\_', '_') + '}', t)
    return t
o = [preamble, '\\begin{document}\n\\vspace*{0.2in}\n\n\\begin{flushleft}\n{\\Large\n\\textbf{' + esc(D['title']) + '}\n}\n\\newline\n\\\\\n']
# authors
au = re.split(r'\^([^^]+)\^', D['authors'].replace(' and ', ', '))
names = []
for k in range(0, len(au) - 1, 2):
    nm = au[k].strip(' ,'); sup = au[k + 1].replace('\\*', '*')
    names.append(f'{nm}\\textsuperscript{{{sup}}}')
o.append(',\n'.join(names) + '\n\\\\\n\\bigskip\n')
emails = []
for num, txt in D['affils']:
    num = num.replace('\\*', '*')
    if num == '*': emails = re.findall(r'[\w.\-]+@[\w.\-]+\w', txt); continue
    txt = re.sub(r'; [\w.\-]+@[\w.\-]+$', '', txt.strip())
    o.append(f'\\textbf{{{num}}} {esc(txt)}\n\\\\\n')
o.append('\\bigskip\n\n' + '\n'.join(f'* {e}\\\\' if i == 0 else f'* {e}' for i, e in enumerate(emails)) + '\n\n\\end{flushleft}\n')
o.append('% Please keep the abstract below 300 words\n\\section*{Abstract}\n' + tex(D['abstract']) + '\n\n')
o.append('% Please keep the Author Summary between 150 and 200 words\n\\section*{Author summary}\n' + tex(D['summary']) + '\n\n')
o.append('\\clearpage\n\\newgeometry{top=0.85in,left=1in,right=1in,footskip=0.75in}\n\\linenumbers\n\n')
def table(n):
    t = D['tables'][n]; rows = t['rows']; nc = len(rows[0])
    avail = f'(\\textwidth-{2*nc}\\tabcolsep-{nc+1}\\arrayrulewidth)'
    first = 0.20 if nc >= 6 else 0.28
    rest = (1 - first) / (nc - 1)
    col = lambda f: 'p{\\dimexpr ' + avg(f) + '\\relax}'
    avg = lambda f: avail + f'*{int(round(f*10000))}/10000'
    spec = '|' + col(first) + '|' + '|'.join(col(rest) for _ in range(nc - 1)) + '|'
    s = ['\\begin{table}[!ht]', '\\centering', '\\caption{\\textbf{' + tex(t['title']) + '}}', '{\\footnotesize', '\\begin{tabular}{' + spec + '}', '\\hline']
    for i, r in enumerate(rows):
        cells = [('\\textbf{' + tex(c) + '}') if i == 0 else tex(c) for c in r]
        s.append(' & '.join(cells) + ' \\\\ ' + ('\\thickhline' if i == 0 else '\\hline'))
    s.append('\\end{tabular}}')
    s.append('\\begin{flushleft} ' + ' '.join(tex(x) for x in t['notes']) + '\n\\end{flushleft}')
    s.append(f'\\label{{table{n}}}'); s.append('\\end{table}')
    return '\n'.join(s) + '\n\n'
def fig(n):
    title, leg = D['figcaps'][n]
    return f'\\begin{{figure}}[!h]\n\\caption{{\\textbf{{{tex(title)}}}\n{tex(leg)}}}\n\\label{{fig{n}}}\n\\end{{figure}}\n\n'
for kind, v in D['body']:
    if kind == 'h1': o.append(f'\\section*{{{esc(v)}}}\n')
    elif kind == 'h2': o.append(f'\\subsection*{{{esc(v)}}}\n')
    elif kind == 'p': o.append(tex(v) + '\n\n')
    elif kind == 'table': o.append(table(v))
    elif kind == 'fig': o.append(fig(v))
o.append('\\section*{Supporting information}\n')
for name, title, leg in D['si']:
    lab = name.replace(' ', '_')
    o.append(f'\\paragraph*{{{name}.}}\n\\label{{{lab}}}\n\\textbf{{{tex(title)}}} {tex(leg)}\n\n')
o.append('\\section*{Acknowledgments}\n' + tex(D['ack']) + '\n\n\\nolinenumbers\n\n')
o.append('\\begin{thebibliography}{10}\n\n')
for i, r in enumerate(D['refs'], 1):
    rr = esc(r)
    rr = re.sub(r'(https?://\S+)', lambda m: '\\url{' + m.group(1).replace('\\_', '_').replace('\\#', '#').replace('\\%', '%') + '}', rr)
    o.append(f'\\bibitem{{ref{i}}}\n{rr}\n\n')
o.append('\\end{thebibliography}\n\n\\end{document}\n')
open(OUT, 'w', encoding='utf-8').write(''.join(o)); print('wrote', OUT)
