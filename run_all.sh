#!/usr/bin/env bash
# Runs both analyses in order and compares the output with the committed results.
#   ./run_all.sh all        every stage below, in this order
#   ./run_all.sh download   public inputs into data/ (needs network)
#   ./run_all.sh prepare    promoter-proximal subsets into $BREAST_IN and $PANCAN_IN (needs network)
#   ./run_all.sh breast     breast analysis into $OUT/results
#   ./run_all.sh pancan     nine-cancer analysis into $OUT/pancan_results (needs the breast stage)
#   ./run_all.sh check      compares $OUT with results/ and pancan/results/
# The committed results are never overwritten. Settings can be changed through the environment:
set -euo pipefail
cd "$(dirname "$0")"
PYTHON=${PYTHON:-python3}
OUT=${OUT:-reproduced}
BREAST_IN=${BREAST_IN:-processed}
PANCAN_IN=${PANCAN_IN:-processed_pancan}
REF=${REF:-$PANCAN_IN/ref}
py(){ echo "== $1" >&2; "$PYTHON" -I "$@"; }

download(){ bash scripts/00_download_data.sh; }

prepare(){
  # 01_prepare_inputs.py always writes to processed/ in the repository root
  if [ "$BREAST_IN" != processed ]; then echo "prepare needs BREAST_IN=processed" >&2; exit 1; fi
  py scripts/00_feasibility_counts.py
  py scripts/01_prepare_inputs.py
  mkdir -p "$REF"
  py pancan/scripts/P00b_select_cohort.py pancan/feasibility/pancan_feasibility_samples.tsv "$REF/cohort_all3_primary.tsv"
  py pancan/scripts/P01_prepare_pancan.py . "$REF/cohort_all3_primary.tsv" pancan/feasibility/gdc_methylation_pancan_manifest.tsv "$PANCAN_IN"
  cp "$BREAST_IN/genes_tss_gencode_v36.tsv" "$BREAST_IN/probe_annotation_shared.tsv" \
     data/HM450.hg38.mask.tsv.gz data/DataS1_samples.xlsx data/ABSOLUTE_pancan_purity.txt "$REF/"
}

breast(){
  mkdir -p "$OUT/results"
  py scripts/02_purity.py data "$BREAST_IN"
  py scripts/03_technical_covariates.py data/DataS1_samples.xlsx data/cohort_74_atac.txt \
     "$BREAST_IN/meth_shared_promoter_probes.tsv.gz" "$BREAST_IN/technical_covariates.tsv"
  NPERM=1000 py scripts/04_analysis.py "$BREAST_IN" "$OUT/results" 1000
  py scripts/05_jackknife_h2.py "$OUT/results"
  py scripts/05b_h3_both_measures.py "$OUT/results"
  py scripts/06_figures.py "$OUT/results" "$OUT/figures"
}

pancan(){
  local S=pancan/scripts R="$OUT/pancan_results" G="$OUT/results/H2_per_gene_cvR2.csv"
  mkdir -p "$R"
  py $S/P02_pancan_analysis.py "$PANCAN_IN" "$REF" "$BREAST_IN" "$R"
  py $S/P03_breast_rerun.py "$BREAST_IN" "$REF" "$R"
  py $S/P04_s5_meta_with_breast.py "$R"
  py $S/P05_posthoc_robustness.py "$PANCAN_IN" "$REF" "$R" "$G"
  py $S/P07_single_predictor_null.py "$PANCAN_IN" "$REF" "$R"
  py $S/P08_review_corrections.py "$PANCAN_IN" "$REF" "$R" "$BREAST_IN" "$G"
  py $S/P06_figures.py "$R" "$OUT/pancan_figures" "$G"
}

check(){ py scripts/check_reproduction.py "$OUT"; }

case "${1:-}" in
  download|prepare|breast|pancan|check) "$1" ;;
  all) download; prepare; breast; pancan; check ;;
  *) sed -n '2,9p' "$0"; exit 2 ;;
esac
