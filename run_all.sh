#!/usr/bin/env bash
# Rebuild every analysis output, log and figure from the committed inputs.
#   ./run_all.sh            use the committed data snapshot (reproduces the committed results)
#   ./run_all.sh --refresh  re-download the snapshot and redo the web lookups
#                           (current database versions; results may then differ)
# Needs: uv (https://docs.astral.sh/uv/). Optional: source/paper.pdf + poppler (pdfimages) to regenerate Fig. 2A-B.
set -euo pipefail
cd "$(dirname "$0")"

uv sync --frozen                   # exact environment from uv.lock into .venv
PY=".venv/bin/python -I"
REFRESH=0
for a in "$@"; do
    case "$a" in
        --refresh) REFRESH=1 ;;
        *) echo "unknown option: $a" >&2; exit 2 ;;
    esac
done

step() { printf '\n== %s\n' "$*"; }

step "Input data (A. gossypii RefSeq proteome + transcriptome, ~100 MB)"
if (( REFRESH )); then $PY scripts/fetch_data.py --refresh-snapshot; else $PY scripts/fetch_data.py; fi

step "Sequence analyses"
$PY scripts/pairwise_identity.py   > /dev/null   # data/pairwise_identity.tsv
$PY scripts/protparam_check.py     > /dev/null   # logs/protparam_check.log
$PY scripts/hmmer_analysis.py      > /dev/null   # logs/hmmer_analysis.log, data/hmmscan_selected_pfam.tsv, data/phmmer_vs_proteome.tsv
$PY scripts/primer_dsrna_check.py  > /dev/null   # logs/primer_dsrna_check.log
if (( REFRESH )); then $PY scripts/timeless_crosscheck.py --refresh > /dev/null
else $PY scripts/timeless_crosscheck.py > /dev/null; fi   # logs/timeless_crosscheck.log

step "Figures"
for f in fig1_domains fig2_structures fig3_evidence fig4_structure_metrics; do
    echo "  $f"; $PY scripts/$f.py > /dev/null
done

step "Done. Outputs in figures/, logs/, data/*.tsv. Compare with: git status / git diff --stat"
