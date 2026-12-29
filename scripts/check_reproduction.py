"""Compare a re-run with the committed results, file by file, and print the headline numbers.
A file passes when it is byte-identical, or when every number agrees to a relative tolerance of 1e-6 and all else is equal.
Missing or different files make the exit status 1.
Run: python3 -I scripts/check_reproduction.py <output dir of run_all.sh>"""
import csv, json, math, os, statistics, sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
OUT = sys.argv[1]
PAIRS = [('results', 'results'), ('pancan/results', 'pancan_results')]

def same(a, b):
    if isinstance(a, dict) and isinstance(b, dict): return a.keys() == b.keys() and all(same(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list): return len(a) == len(b) and all(map(same, a, b))
    if a == b: return True
    try: x, y = float(a), float(b)
    except (TypeError, ValueError): return False
    return (math.isnan(x) and math.isnan(y)) or math.isclose(x, y, rel_tol=1e-6, abs_tol=1e-9)

def load(path):
    with open(path, newline='') as f:
        return json.load(f) if path.endswith('.json') else list(csv.reader(f))

def status(ref, new):
    if not os.path.exists(new): return 'MISSING'
    with open(ref, 'rb') as f, open(new, 'rb') as g:
        if f.read() == g.read(): return 'identical'
    return 'equal within tolerance' if same(load(ref), load(new)) else 'DIFFERENT'

bad = 0
for ref_dir, new_dir in PAIRS:
    for name in sorted(os.listdir(os.path.join(ROOT, ref_dir))):
        if not name.endswith(('.csv', '.json')): continue
        s = status(os.path.join(ROOT, ref_dir, name), os.path.join(OUT, new_dir, name))
        bad += s in ('MISSING', 'DIFFERENT')
        print(f'{s:24s}{ref_dir}/{name}')

breast = os.path.join(OUT, 'results', 'H2_per_gene_cvR2.csv')
if os.path.exists(breast):
    with open(breast, newline='') as f: rows = list(csv.DictReader(f))
    for col, label in [('cvR2_A', 'accessibility'), ('cvR2_M', 'methylation')]:
        print(f'Breast, {label} alone: median CV-R2 {statistics.median(float(r[col]) for r in rows):.4f} ({len(rows)} genes)')
pan = os.path.join(OUT, 'pancan_results', 'pancan_results.json')
if os.path.exists(pan):
    g = load(pan)['R3_pooled_G']
    print(f"Nine cancers, gain from adding methylation: {g['estimate']:.4f} (95% CI {g['CI95'][0]:.4f} to {g['CI95'][1]:.4f})")
print('Files missing or different:', bad)
sys.exit(bad > 0)
