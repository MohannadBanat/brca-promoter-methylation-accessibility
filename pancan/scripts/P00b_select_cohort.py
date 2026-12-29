"""Select the cohort used by P01 and P02 from the committed feasibility table: primary tumors with ATAC-seq, RNA-seq and
HM450 or HM27 methylation. Reads sample flags only.
Run: python3 -I P00b_select_cohort.py <pancan_feasibility_samples.tsv> <cohort_all3_primary.tsv>"""
import csv, sys

src, dst = sys.argv[1:3]
with open(src, newline='') as f:
    reader = csv.DictReader(f, delimiter='\t')
    fields = reader.fieldnames + ['plat']
    rows = [dict(r, plat='HM450' if r['hm450'] == 'True' else 'HM27') for r in reader
            if r['primary'] == 'True' and r['rna'] == 'True' and 'True' in (r['hm450'], r['hm27'])]
with open(dst, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n')
    w.writeheader(); w.writerows(rows)
print('tumors with all three assays:', len(rows))
