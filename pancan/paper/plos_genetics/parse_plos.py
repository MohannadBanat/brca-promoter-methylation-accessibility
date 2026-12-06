"""Parse the filled PLOS source (manuscript_source_plos.md) into a structure shared by the Word and LaTeX builders.
Tables and figure captions are attached to the paragraph in which they are first cited (PLOS read order)."""
import re
FIGREF = re.compile(r'\bFigs? (\d)')
TABREF = re.compile(r'(?<!S\d )\bTables? (\d)\b')
def parse(path):
    L = open(path, encoding='utf-8').read().split('\n')
    d = {}
    d['title'] = next(l[2:] for l in L if l.startswith('# '))
    d['short'] = next(l.split(':', 1)[1].strip() for l in L if l.startswith('SHORTTITLE:'))
    d['authors'] = next(l[8:].strip() for l in L if l.startswith('AUTHORS:'))
    d['affils'] = [l[6:].strip().split('|', 1) for l in L if l.startswith('AFFIL:')]
    d['si'] = [l[3:].strip().split('|') for l in L if l.startswith('SI:')]
    d['ack'] = next(l[4:].strip() for l in L if l.startswith('ACK:'))
    caps = {}
    for l in L:
        if l.startswith('FIGCAP:'):
            n, t, leg = l[7:].strip().split('|', 2); caps[n] = (t.strip(), leg.strip())
    d['figcaps'] = caps
    def block(start, end):
        i = L.index(start); j = L.index(end); return L[i + 1:j]
    d['abstract'] = ' '.join(x.strip() for x in block('## Abstract', '## Author summary') if x.strip())
    d['summary'] = ' '.join(x.strip() for x in block('## Author summary', '## Introduction') if x.strip())
    # tables
    tabs, cur = {}, None
    for l in block('## Tables', '## Figures'):
        m = re.match(r'^\*\*Table (\d)\.\*\* (.*)$', l)
        if m: cur = m.group(1); tabs[cur] = {'title': m.group(2).strip(), 'rows': [], 'notes': []}; continue
        if cur is None or not l.strip(): continue
        if l.startswith('|'):
            if not re.match(r'^\|[-| ]+\|$', l): tabs[cur]['rows'].append([c.strip() for c in l.strip('|').split('|')])
        else: tabs[cur]['notes'].append(l.strip())
    d['tables'] = tabs
    # body: list of ('h1'|'h2'|'p'|'table'|'fig', payload); tables/figs inserted after first-citing paragraph
    i = L.index('## Introduction'); j = L.index('## Tables')
    body, buf, seenT, seenF = [], [], set(), set()
    def flush():
        if not buf: return
        p = ' '.join(buf); buf.clear(); body.append(('p', p))
        for n in FIGREF.findall(p):
            if n not in seenF and n in caps: seenF.add(n); body.append(('fig', n))
        for n in TABREF.findall(p):
            if n not in seenT and n in tabs: seenT.add(n); body.append(('table', n))
    for l in L[i:j]:
        if l.startswith('### '): flush(); body.append(('h2', l[4:]))
        elif l.startswith('## '): flush(); body.append(('h1', l[3:]))
        elif not l.strip(): flush()
        else: buf.append(l.strip())
    flush()
    assert seenT == set(tabs) and seenF == set(caps), (seenT, seenF)
    d['body'] = body
    ir = L.index('## References')
    d['refs'] = [re.sub(r'^\d+\. ', '', l) for l in L[ir + 1:] if re.match(r'^\d+\. ', l)]
    return d
if __name__ == '__main__':
    import sys; d = parse(sys.argv[1])
    order = [(k, v if k != 'p' else v[:50]) for k, v in d['body'] if k in ('h1', 'table', 'fig')]
    for o in order: print(o)
    print(len(d['refs']), 'refs;', len(d['si']), 'SI')
