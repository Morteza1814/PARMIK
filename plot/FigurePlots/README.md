# Figure commands

For the finished Results figures, the workstation redraw command and the Figure 6
alignment workflow, start with the [reviewer guide](../../figure-results/README.md).

Run from the repository root. Replace `<...>` with your own values.
Run only the steps you need; current baseline recall count files can go straight
to plotting. Rebuild and regenerate comparisons when changing the recall definition.

## 1. Build

```bash
make -C src
```

For plotting, activate a Python environment with NumPy, pandas and Matplotlib.
On this server, the environment is already installed:

```bash
source .venv-plot-miniforge/bin/activate
```

For a new environment on UVA CS (once):

```bash
module load miniforge/26.7.2
python3 -m venv .venv-plot-miniforge
source .venv-plot-miniforge/bin/activate
python3 -m pip install numpy pandas matplotlib
```

## 2. Generate data for Figure 3

For the eight-core alignments of `SRR12432009` × `NC_045512`, submit one
independent comparison per completed alignment against the saved baseline at
PI 90%. Omit `--submit` to preview the archives, jobs and report directory.

```bash
python3 experiments/figure3/compare_and_plot.py --submit --tools parmik blast minimap2
```

Omitting `--tools` checks all four tools and skips completed comparisons and unfinished alignments. Each
comparison requests 8 cores and 192G by default (`--cores`, `--memory`).
Project storage groups comparisons by read dataset, query set and experiment
parameters. This run writes to
`/p/lava/parmik/partialMatcherProject/tools/comparison/SRR12432009/NC_045512/IKT0_K11_PI90_M4_T8_SC1_P_2484_1111_2444_2288_2848/`.
It holds the completed reports and each job's combined Slurm log
(`cmp_<tool>-<jobid>.out`). Other experiments can read these reports directly.
Pass `--output path/to/figure.png` to choose where the plot is saved.

Each comparator decompresses its alignment inside a temporary `.work-*/`
directory under the comparison directory. For PARMIK M=4, the decompressed
file is `.work-*/IKT0_K11_PI90_M4_T8_SC1_P_2484_1111_2444_2288_2848/parmikAln.txt`,
the path PARMIK mode 4 opens. Each job removes its working copy after comparison
and retains the original compressed archive in the tool's alignment directory.

When the Bowtie 2 alignment is ready, submit its comparison. After all four
comparison jobs finish, draw the figure in a separate step.

```bash
python3 experiments/figure3/compare_and_plot.py --submit --tools bowtie
python3 experiments/figure3/compare_and_plot.py --plot-only
```

Generate TP/FN counts from existing tool alignments and a matching
Smith–Waterman baseline. Run once per tool you want to evaluate:

```bash
./src/parmik -a 4 -l <tool> \
  -s 48 -c 150 -m 14 -t 0 -k 11 -d 90 -x \
  -i <read_count> -j <query_count> \
  -r <reads_file> -q <queries_file> -f <index_directory> \
  -b <tool_alignment_file> -z <baseline_directory> \
  -p <penalty_file> -o <results_directory>
```

Use `parmik`, `blast`, `bowtie`, or `minimap2` for `<tool>`.
The original Figure 3 uses 17,000,000 reads and up to 30,000 queries;
use the same processed inputs and penalties as the saved baseline.
This step can require substantial memory and overwrites existing comparison counts.

Counts are written in the `experiment dir` printed by PARMIK, beneath
`<results_directory>`, as `cmp_Baseline_<tool>_AlnSz_tp.txt` and
`cmp_Baseline_<tool>_AlnSz_fn.txt`. For `parmik`, the program reads
`parmikAln.txt` from that experiment directory instead of the supplied `-b` path.
This step evaluates saved alignments; it does not rerun the aligners.
Comparison queries must have unique, consecutive numeric IDs starting at 0,
ending at the loaded query count minus 1. The comparison rejects unsupported IDs
instead of silently skipping queries.

For parallel comparisons in mode `-a 4`, append `--comparison-threads 8` to
the command above. This option defaults to 1 and must be a positive integer.
It controls only comparison workers; it does not change the experiment
directory or the PARMIK alignment input path. Keep `-w` at the value used for
the saved experiment, since `-w` still participates in its directory name.

Append `--comparison-summary-only` to omit per-query details from
`cmp_Baseline_<tool>.txt` while retaining its overall summary and all count
reports. Detailed reporting remains enabled by default. The comparator decodes
baseline SAM records in bounded parallel batches and indexes compact records in
input order. It processes one 1,000-query baseline chunk at a time and distributes
its queries among workers. Each worker counts the frequency of observed values
for exact means and medians. Detailed reports retain query order.
Loading each chunk before processing its queries also fixes the previous case
where an `N` in query 0, 1000, etc. prevented loading the baseline for the rest
of that chunk. Results for such inputs can therefore differ from older runs.

When benchmarking, compare 1, 2, 4, and 8 workers on the same inputs with the
same reporting option. Input parsing and disk I/O can limit scaling; use the
worker count that improves elapsed time on your machine. Each run overwrites
the comparison reports in the same experiment directory, so run these trials
sequentially and save reports separately if you want to compare them.

### Existing Figure 3 Slurm jobs

| Purpose | Script (click for its repository location) |
| --- | --- |
| PARMIK counts | [cmp_parmik_IKT0_K11_PI90_M4_T1_SC1_P_2484_1111_2444_2288_2848.slurm](../../experiments/parmik/IK_SSW_PF/SRR12432009/NC_045512/cmp_parmik_IKT0_K11_PI90_M4_T1_SC1_P_2484_1111_2444_2288_2848.slurm) |
| BLAST counts | [cmp_blast_K11_PI90.slurm](../../experiments/parmik/IK_SSW_PF/SRR12432009/NC_045512/cmp_blast_K11_PI90.slurm) |
| Bowtie2 counts | [cmp_bowtie_K11_PI90.slurm](../../experiments/parmik/IK_SSW_PF/SRR12432009/NC_045512/cmp_bowtie_K11_PI90.slurm) |
| Minimap2 counts | [cmp_minamp2_K11_PI90.slurm](../../experiments/parmik/IK_SSW_PF/SRR12432009/NC_045512/cmp_minamp2_K11_PI90.slurm) |
| PARMIK alignments | [aln_IKT0_K11_PI90_M4_T1_SC1_P_2484_1111_2444_2288_2848.slurm](../../experiments/parmik/IK_SSW_PF/SRR12432009/NC_045512/aln_IKT0_K11_PI90_M4_T1_SC1_P_2484_1111_2444_2288_2848.slurm) |
| BLAST alignments | [aln_ws11_pi90_mts50M.slurm](../../experiments/blast/SRR12432009/NC_045512/mts_50M/aln_ws11_pi90_mts50M.slurm) |
| Bowtie2 alignments | [SRR12432009_NC_045512.slurm](../../experiments/bwotie2/SRR12432009/NC_045512/SRR12432009_NC_045512.slurm) |

Update paths and scheduler settings for your machine, then submit the desired job:

```bash
sbatch <script_path>
```

Wait for alignment jobs to finish before submitting their comparison jobs,
then plot once the counts are ready. The minimap2 comparison script
`cmp_minamp2_K11_PI90.slurm` reads `newm15.sam`. Regenerate any minimap2
counts that were produced using Bowtie2 output before plotting them.

List all available Slurm scripts from the repository root:

```bash
rg --files -g '*.slurm'
```

## 3. Generate Figure 3 and recall numbers

The [two-column Figure 3](../../figure-results/figure3/baseline_recall_by_length.pdf)
shows curves for minimum alignment sizes of 11–150 bp and grouped bars for 21–34 bp
from the same four eight-core comparison reports. Run the [compact plotter](plot_baseline_recall_by_length.py)
with the project storage mounted, or pass `--comparison-root` pointing to the
`comparison/` directory from the bundled plot inputs.

```bash
python3 plot/FigurePlots/plot_baseline_recall_by_length.py
```

Run the original plotter to generate the stacked layout and its recall table.

```bash
python3 plot/FigurePlots/recall_PARMIK_BLAST_fig3.py <counts_directory> --output <figure.pdf>
```

Use the experiment directory containing the count files as `<counts_directory>`.
If the alignments or recall definition changed, regenerate the affected count files before plotting.
The plot now requires `cmp_Baseline_<tool>_BaselineRecallByThreshold.txt` and
rejects older comparison reports for tools missing this file. It also rejects
different threshold grids or different eligible-baseline counts between tools,
which catches incompatible count sets. All runs must still use the same actual
baseline and query set; equal count totals alone do not prove input identity.

`BaselineRecallByThreshold.txt` has three columns: `R`, `TP_baseline(R)`,
`FN_baseline(R)`. These are direct counts, not histogram bins, and must not be
cumulatively summed. For each R, the eligible set contains accepted baseline
query/read pairs whose baseline alignment length B is at least R. A pair is TP
when its best accepted tool alignment has length L at least R; otherwise it is
FN. Thus `TP_baseline(R) + FN_baseline(R)` is the same baseline denominator for
every tool. An absent or rejected tool alignment uses L=0, and a missed pair
contributes FN when `L < R <= B`. Queries with no tool candidates contribute all
their eligible baseline pairs. The plotted percentage is
`100 * TP_baseline(R) / (TP_baseline(R) + FN_baseline(R))`; a zero denominator is
shown as 0%.

Two separate reports preserve the other information:

- `cmp_Baseline_<tool>_AdditionalHitsByThreshold.txt` has two columns: R and the
  number of accepted tool hits of length at least R outside the eligible baseline
  set. This includes pairs absent from the accepted baseline and pairs whose
  baseline alignment is shorter than R. These hits do not increase baseline recall.
- `cmp_Baseline_<tool>_RecallByThreshold.txt` retains the previous three-column
  counts using all accepted tool hits as TP. Its `TP / (TP + FN)` ratio is a
  separate metric, rather than recall against a fixed baseline-positive set.

The older `AlnSz_tp.txt` and `AlnSz_fn.txt` histograms remain available for
alignment-length summaries, but cannot reconstruct the threshold relationship.
Invalid data produces an error. The command saves `<figure.pdf>` and
`<figure>_recall.txt` beside it, creates output directories automatically,
and prints recall percentages. No graphical display is needed.

## 4. Generate Figure 4(a) from the eight-core runs

Preview the missing corrected comparisons across the eight pairs, PI 85/90/95,
and five series (including PARMIK M=4 and M=7). Add `--submit` to submit the
listed tasks as one Slurm array.

```bash
python3 experiments/figure4a/run_comparisons.py
python3 experiments/figure4a/run_comparisons.py --datasets SRR12432009 --queries NC_045512 \
  --pi 90 --tools parmik-m7 --cores 8 --concurrent 2 --submit
```

`--cores` controls comparison workers and `--concurrent` limits simultaneous tasks
in that array. `--alignment-cores` selects the measured alignment run (default 8).
Each worker decompresses one archive on project storage and publishes the corrected
report after a successful comparison. Bowtie 2 uses the default-score alignment.
Bowtie 2 and minimap2 reuse one alignment and its timing across the three PIs.
Each PI still has a separate recall report. PARMIK M=7 uses its own archive
and M=7 comparison directory. BLAST, Bowtie 2 and minimap2 use the M=4
comparison directory alongside PARMIK M=4.

Reports are under `tools/comparison/<dataset>/<query>/IKT0_K11_PI…_M…_T8_SC1_P_…/`
on project storage. Each submission saves its task list and combined Slurm
logs in `tools/comparison/jobs/array-*/`. To retry failed tasks after an array
ends, run the same selection again. Valid completed reports are skipped.
Use `--skip DATASET/QUERY/PI/TOOL` for a comparison already scheduled separately.

```bash
MPLBACKEND=Agg .venv-plot-miniforge/bin/python3 plot/FigurePlots/timeVSrecall_PARMIK_BLAST_fig10.py \
  --output-dir ./figure-results/figure4
```

The full plot requires 120 points. It reads the R=30 row from each
`BaselineRecallByThreshold.txt` and the elapsed alignment minutes from the
corresponding run's `time_*` file. For Bowtie experiment 1 (Wuhan-Hu-1
versus SRR12432009), all three PI panels use the eight-core repeat, Slurm job
7007906. Its `figure4a-8core-2.5.5-default-score-repeat1/time_bowtie` records
507.341704 minutes. The original alignment supplies the comparison reports.
The plot checks that all tools have the same
eligible baseline count for that pair and PI. The default PDF is
`figure_4a_8core.pdf`. Use `--output` to set a filename or `--allow-partial`
to save a preview with the number of available points. The default preview
name ends in `_partial.pdf`. Numbered circles identify the dataset pairs.
Where circles would overlap, fine lines connect the labels to the measured coordinates.

For a two-column version of the complete Figure 4, the
[compact plotter](plot_alignment_time_and_recall.py) draws all 120 measured
coordinates and the 40 recall bars, then includes a vector rendering of the
published Clustal Omega alignment with pdfLaTeX. The experiment key lists the query set and read dataset for
each numbered circle in A. Panel B uses the same numbers below its grouped
bars, with each read accession printed below the two corresponding experiments.
With the project storage mounted, run

```bash
python3 plot/FigurePlots/plot_alignment_time_and_recall.py
```

For the bundled data, the [reviewer redraw command](../../figure-results/README.md#redraw-all-figures-locally)
supplies the local `--comparison-root` and `--tools-root`.
Place the [compact PDF](../../figure-results/figure4/alignment_time_and_recall.pdf)
in the manuscript's `fig/` directory, then paste the
[Overleaf figure and caption](../../figure-results/figure4/alignment_time_and_recall.tex).

To redraw [panel C alone](../../figure-results/figure4/kmer-cluster-themed.pdf)
from its [25 aligned rows](../../figure-results/figure4/kmer-cluster-aligned.txt), run

```bash
python3 plot/FigurePlots/plot_kmer_cluster.py
```

## 5. Generate corrected comparison inputs for Figures 4(b) and 5

Preview the eight polished IKT=5000 comparisons and the two polishing-off comparisons.
Append `--submit` to each command to launch its Slurm array.

```bash
python3 experiments/figure4a/run_comparisons.py --historical-parmik IKT5000_SC1 \
  --pi 90 --cores 8 --memory 128G --concurrent 8
python3 experiments/figure4a/run_comparisons.py --historical-parmik IKT0_SC0 IKT5000_SC0 \
  --datasets SRR12432009 --queries NC_045512 --pi 90 --cores 8 --memory 128G --concurrent 2
```

These jobs read the original one-core `parmikAln.txt` in
`tools/parmik/IK_SSW_PF/<dataset>/<query>/<parameters>/` on project storage.
The comparator writes each variant's reports under `tools/comparison/<dataset>/<query>/<parameters>/`.
`T1` identifies the saved alignment, while `--cores` sets the comparator worker count.
When the corresponding eight-core M=4 report exists, each job checks that both reports
have the same eligible baseline count at every threshold before publishing its output.

Draw the figures from the completed comparisons with the plotting environment.

```bash
.venv-plot-miniforge/bin/python3 plot/FigurePlots/plot_figures_4b_5.py 4b
.venv-plot-miniforge/bin/python3 plot/FigurePlots/plot_figures_4b_5.py 5
```

The PDFs are saved as `figure-results/figure4/figure_4b.pdf` and
`figure-results/figure5/figure_5.pdf`. Use `--output` to choose another path.
Both figures use PI 90% and include minimap2. Figure 4(b) reads the R=30 row
for eight dataset pairs. Figure 5 uses the Wuhan-Hu-1 × SRR12432009 reports.
Panels A–C read the per-threshold baseline recall and recovered-pair counts.
Panel D uses the signed length differences for pairs recovered by both polished
PARMIK (IKT=all) and the baseline. The zero bin includes pairs with equal alignment
lengths and different edit distances.

For a two-column Figure 5, run the [compact plotter](plot_recall_and_polishing.py).
It writes a separate [7 × 3.95 inch PDF](../../figure-results/figure5/recall_and_polishing.pdf).
Panels B and C use lines for polished PARMIK and open symbols for unpolished
PARMIK so that both series remain visible at nearly identical values.

```bash
python3 plot/FigurePlots/plot_recall_and_polishing.py
```

Suggested caption for the compact figure

```latex
\caption{Effect of k-mer filtering and polishing on alignment recall for
Wuhan-Hu-1 queries against SRR12432009 at 90\% minimum identity.
\textbf{(A)} Recall against the baseline as the minimum alignment size
$R$ increases from 11 to 150~bp. Polished PARMIK is shown with all k-mers
and with an inexpensive k-mer threshold (IKT) of 5,000, alongside BLAST,
Bowtie~2, and minimap2.
\textbf{(B)} Recall at $R=26$--$35$~bp, including PARMIK with polishing
disabled (open circles and diamonds).
\textbf{(C)} Number of baseline query--read pairs recovered by each tool
at the thresholds in B. The dotted line gives the total number of eligible
baseline pairs at each threshold.
\textbf{(D)} Difference in alignment length for query--read pairs found by
both polished PARMIK (all k-mers) and the baseline. Positive values indicate
a longer PARMIK alignment, zero indicates equal lengths, and negative values
indicate a longer baseline alignment. Counts are shown on a logarithmic scale.}
```

## 6. Generate Figure 6

The [Figure 6 experiment workflow](../../figure-results/README.md#rerun-the-figure-6-experiments)
covers the five aligners, BWA index, archive names, portable input paths, the
current paper plot and a check against the saved counts. For the historical
five-panel layout, run from the repository root to rebuild the panels from the eight-core
PARMIK M=4, BLAST, Bowtie 2, minimap2 2.31 (`-s 20`), and BWA 0.7.19 (`-k 11`) archives for
Wuhan-Hu-1 × SRR12432009. This requires `g++`, `zstd`, and `pdflatex`.

```bash
.venv-plot-miniforge/bin/python3 plot/FigurePlots/plot_figure_6.py
```

`figure-results/figure6/` contains the assembled `figure_6.pdf`, the five
individual panels, and `figure_6_counts.tsv`. Panel (d) is the minimap2
histogram (`cmp_parmik_minimap2.pdf`). Panel (e) compares all four tools with PARMIK. To redraw from saved
counts, pass `--counts figure-results/figure6/figure_6_counts.tsv`. Use
`--output-dir` to choose a destination.

At PI ≥90%, the longest alignment wins, with fewer edits breaking a length tie.
“Same read” means that the sets of equally best read IDs overlap. The histogram
records a win on edits alone at 0 bp in the 0–9 bp bin. Its green series gives
the PARMIK alignment length when the other tool has no qualifying hit.
Panels (a–d) omit queries tied on both length and edits. Each bar in panel (e)
includes all 29,754 queries, including those ties.

### Best match per query

Redraw `figure-results/figure6/bestmatchperquery.pdf` from the saved counts with

```bash
.venv-plot-miniforge/bin/python3 plot/FigurePlots/plot_bestmatchperquery.py
```

Place `bestmatchperquery.pdf` in the manuscript's `fig/` directory and include it with

```latex
\begin{figure*}[htbp]
    \centering
    \includegraphics[width=\linewidth]{fig/bestmatchperquery.pdf}
    \caption{%
        Best alignments found by PARMIK, BLAST, BWA, Bowtie~2, and minimap2
        for 29,754 simulated Wuhan-Hu-1 queries against SRR12432009.
        Alignments were required to have at least 90\% identity.
        PARMIK used $M=4$, $\mathrm{IKT}=\mathrm{all}$, and $K=11$.
        \textbf{(A)} Each row compares PARMIK with one other tool.
        Bars show percentages of all queries, and the adjacent columns give
        counts. When both tools found a hit, the longer alignment ranked
        first, with fewer edits breaking a length tie.
        \textbf{(B)} For queries with a hit from both tools, cells give
        query counts by difference in best alignment length. The 0~bp
        column includes equal-length alignments with different edit counts.
        \textbf{(C)} Among queries with a hit from both tools, a read is
        shared if it is among the best hits for both. Each row sums to 100\%.
        \textbf{(D)} For queries with a qualifying hit only from PARMIK,
        dots mark the median alignment length and lines span the observed
        minimum and maximum.%
    }
    \label{fig:bestmatchperquery}
\end{figure*}
```

## Figure 7. Polishing and parameter sensitivity

Draw the [teal-and-gray version](../../figure-results/figure7/polishing_and_sensitivity.pdf)
from the four historical TSVs in [figure7](../../figure-results/figure7/).
The [plotter](plot_polishing_and_sensitivity.py) uses pdfLaTeX to place the
[original panel C](../../figure-results/figure7/polishing-example.pdf) in the top-right cell. It
accepts `--data-dir` and `--output`.

```bash
python3 plot/FigurePlots/plot_polishing_and_sensitivity.py
```
