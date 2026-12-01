#!/usr/bin/env bash
# Redraw the Results figures from the small tables distributed with the paper.
set -euo pipefail
repo=$(cd -- "$(dirname -- "$0")/../.." && pwd)
figures=$repo/figure-results
plot=$repo/plot/FigurePlots
out=${1:-reproduced-figures}
mkdir -p -- "$out"
out=$(cd -- "$out" && pwd)
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
export MPLBACKEND=Agg
export MPLCONFIGDIR="$work/matplotlib"
tar -xzf "$figures/plot-inputs.tar.gz" -C "$work"

reports=$work/comparison
pilot=$reports/SRR12432009/NC_045512/IKT0_K11_PI90_M4_T8_SC1_P_2484_1111_2444_2288_2848
python3 "$plot/recall_PARMIK_BLAST_fig3.py" "$pilot" --output "$out/figure_3_8core.png"
python3 "$plot/plot_baseline_recall_by_length.py" --comparison-root "$reports" --output "$out/baseline_recall_by_length.pdf"
python3 "$plot/timeVSrecall_PARMIK_BLAST_fig10.py" "$reports" --tools-root "$work" --output "$work/figure_4a_8core.pdf"
python3 "$plot/plot_figures_4b_5.py" 4b --comparison-root "$reports" --output "$work/figure_4b.pdf"
python3 "$plot/plot_kmer_cluster.py" --output "$out/kmer-cluster-themed.pdf"
python3 "$plot/plot_alignment_time_and_recall.py" --comparison-root "$reports" --tools-root "$work" --output "$out/alignment_time_and_recall.pdf"
python3 "$plot/plot_figures_4b_5.py" 5 --comparison-root "$reports" --output "$out/figure_5.pdf"
python3 "$plot/plot_recall_and_polishing.py" --comparison-root "$reports" --output "$out/recall_and_polishing.pdf"
python3 "$plot/plot_bestmatchperquery.py" --output "$out/bestmatchperquery.pdf"

data=$figures/figure7
python3 "$plot/plot_polishing_and_sensitivity.py" --data-dir "$data" --output "$out/polishing_and_sensitivity.pdf"
python3 "$repo/plot/polishingEval.py" "$data/polishing-lengths.tsv" "$work/polishing-scatter.pdf"
python3 "$repo/plot/polishingHeatmap.py" "$data/polishing-lengths.tsv" "$work/polishing-heatmap.pdf"
python3 "$repo/plot/kmerLenSensitivityAnalysis.py" "$data/kmer-length.tsv" "$work/kmer-length.pdf"
python3 "$repo/plot/iktSensitivityAnalysis.py" "$data/ikt.tsv" "$work/ikt.pdf"
python3 "$repo/plot/minNoKmerSensitivityAnalysis.py" "$data/shared-kmers.tsv" "$work/shared-kmers.pdf"

# Assemble the numerical panels with the two original manuscript illustrations.
cp "$figures/figure4/kmer-cluster.pdf" "$data/polishing-example.pdf" "$work/"
for n in 4 7; do
    (cd "$work" && pdflatex -interaction=nonstopmode -halt-on-error "$figures/figure$n/figure_$n.tex")
    cp "$work/figure_$n.pdf" "$out/"
done
cp "$work/figure_4a_8core.pdf" "$work/figure_4b.pdf" "$out/"
printf 'Figures written to %s\n' "$out"
