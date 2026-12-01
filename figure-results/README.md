# Reproduce the Results figures

Run the commands from the repository root. Each finished figure below opens directly.

| Figure | Result | Data used in the plot |
| --- | --- | --- |
| [3](figure3/figure_3_8core.png) · [Compact layout](figure3/baseline_recall_by_length.pdf) | Baseline recall versus minimum alignment length for four tools | Corrected TP/FN counts for Wuhan-Hu-1 × SRR12432009. The [recall table](figure3/figure_3_8core_recall.txt) lists the plotted percentages. |
| [4](figure4/figure_4.pdf) · [Compact layout](figure4/alignment_time_and_recall.pdf) | [Alignment time versus recall](figure4/figure_4a_8core.pdf), [recall by dataset](figure4/figure_4b.pdf), [frequent k-mer cluster](figure4/kmer-cluster-themed.pdf) | (a) 120 measurements across eight pairs, three identity thresholds and five tool/settings combinations. (b) Recall at 90% identity and 30 bp. (c) 25 aligned 11-mers from the [original panel](figure4/kmer-cluster.pdf). |
| [5](figure5/figure_5.pdf) · [Compact layout](figure5/recall_and_polishing.pdf) | Effects of the inexpensive k-mer threshold and polishing | Both layouts use the same per-threshold counts and signed alignment-length differences for Wuhan-Hu-1 × SRR12432009. |
| [6](figure6/bestmatchperquery.pdf) | Best match per query | [Per-tool counts](figure6/figure_6_counts.tsv) for 29,754 queries, grouped by outcome, shared best read and length difference. |
| [7](figure7/figure_7.pdf) · [Teal-and-gray layout](figure7/polishing_and_sensitivity.pdf) | Polishing and parameter sensitivity | Historical [length-pair frequencies](figure7/polishing-lengths.tsv), [K](figure7/kmer-length.tsv), [IKT](figure7/ikt.tsv) and [M](figure7/shared-kmers.tsv) tables, with the [original polishing example](figure7/polishing-example.pdf). |

## Redraw all figures locally

Use Linux, Bash, Python 3.10 or later, NumPy, pandas, Matplotlib, and pdfLaTeX
with the `standalone` and `graphicx` packages. On the authors' cluster,
`source .venv-plot-miniforge/bin/activate` selects the plotting environment.
Elsewhere, create a Python environment and run `python3 -m pip install numpy pandas matplotlib`.

```bash
bash plot/FigurePlots/redraw_results.sh ./reproduced-figures
```

The [redraw script](../plot/FigurePlots/redraw_results.sh) uses bundled inputs
and runs on a workstation without Slurm or project storage. It writes the five
finished figures, the themed versions of Figures 3–5 and 7, the separate panels 4(a,b), and the Figure 3 recall table to
the destination.

## Plot one multi-panel figure

On the cluster, activate the environment above and run the command for the
figure you want. The defaults read the live comparison and timing reports for
Figures 3–5 and repository inputs for Figures 6–7. Each command writes the
current paper PDF in its own `figure-results/figureN/` directory. All five
accept `--output path/to/file.pdf`.

| Figure | Plot command from the repository root | Inputs consumed |
| --- | --- | --- |
| 3 (A–B) | `python3 plot/FigurePlots/plot_baseline_recall_by_length.py` | Four `cmp_Baseline_<tool>_BaselineRecallByThreshold.txt` reports at PI 90%, for SRR12432009 × NC_045512 (Wuhan-Hu-1). Both panels use these four reports. |
| 4 (A–C) | `python3 plot/FigurePlots/plot_alignment_time_and_recall.py` | A uses the R=30 rows of 120 reports and `time_<tool>` (minutes) with `completed-job`; B uses PI 90% reports plus eight historical polished PARMIK IKT=5000 reports; C uses [25 aligned rows](figure4/kmer-cluster-aligned.txt) and the [cluster plotter](../plot/FigurePlots/plot_kmer_cluster.py). |
| 5 (A–D) | `python3 plot/FigurePlots/plot_recall_and_polishing.py` | The four Figure 3 reports plus three historical PARMIK reports for the same pair. D also reads `cmp_Baseline_parmik_CmpAlnSz_tp.txt` and the R=1 TP count from polished M=4, IKT=all. |
| 6 (A–D) | `python3 plot/FigurePlots/plot_bestmatchperquery.py` | [figure_6_counts.tsv](figure6/figure_6_counts.tsv), obtained by comparing the best hits per query across five tool archives. |
| 7 (A–F) | `python3 plot/FigurePlots/plot_polishing_and_sensitivity.py` | A–B use [polishing-lengths.tsv](figure7/polishing-lengths.tsv); C embeds the [original PDF](figure7/polishing-example.pdf); D–F use [kmer-length.tsv](figure7/kmer-length.tsv), [ikt.tsv](figure7/ikt.tsv), and [shared-kmers.tsv](figure7/shared-kmers.tsv). |

To run one of Figures 3–5 without project storage, extract the [input archive](plot-inputs.tar.gz)
and point the corresponding plotter at it. Figures 6–7 use the commands above directly.

```bash
inputs=./reproduced-figures/inputs
out=./reproduced-figures
mkdir -p "$inputs"
tar -xzf figure-results/plot-inputs.tar.gz -C "$inputs"
plot=plot/FigurePlots
python3 "$plot/plot_baseline_recall_by_length.py" --comparison-root "$inputs/comparison" --output "$out/baseline_recall_by_length.pdf"
python3 "$plot/plot_alignment_time_and_recall.py" --comparison-root "$inputs/comparison" --tools-root "$inputs" --output "$out/alignment_time_and_recall.pdf"
python3 "$plot/plot_recall_and_polishing.py" --comparison-root "$inputs/comparison" --output "$out/recall_and_polishing.pdf"
```

## Generate the data for Figures 3–5

The project root on the cluster is `/p/lava/parmik/partialMatcherProject`.
The [configuration](../experiments/figure4a/figure4a_config.py) gives the read limits,
reference and query FASTA paths, [five scoring schemes](../experiments/parmik/CK_SSW_ID_PRCNTG/PenaltySets/2484_1111_2444_2288_2848),
tool binaries and CPU placement. The eight pairs are the four read datasets
SRR12432009, SRR14381418, SRR14381421 and SRR14381422 crossed with NC_045512
and SarsGenome. Figure 3 and Figure 5 use only the first read dataset and NC_045512.

**Shared baseline.** Comparisons require the matching Smith–Waterman
chunks under `tools/baseline_ssw/<dataset>/<query>/`. The project has 30 chunks
per pair. These were generated with PI 85%, an 11-base exact match and five
scoring schemes; comparison jobs filter that baseline at the requested PI.
For a fresh baseline, the [historical Slurm example](../experiments/baseline_ssw/SRR14381418/NC_045512/aln_K11I85_NC_045512_Q_0-5000.slurm)
shows the literal `src/parmik -a 3` invocation per 1,000-query chunk. Use the
corresponding read limit and cover every chunk for each pair. The generator is
[SSW_BaseLine.h](../src/Includes/SSW_BaseLine.h), dispatched by [main.cc](../src/main.cc).

For example, the following is the baseline command for the first chunk of the
pilot pair, to run in a compute allocation on a fresh project copy. Set
`project` to that copy. Repeat with each chunk's filename so the comparator
can find its range in the output name.

```bash
project=/path/to/fresh/partialMatcherProject
dataset=SRR12432009
query=NC_045512
base_out="$project/tools/baseline_ssw/$dataset/$query"
# Use an empty baseline destination for a fresh run.
mkdir -p "$base_out"
./src/parmik -a 3 -s 48 -c 150 -t 0 -k 11 -d 85 -i 17000000 -j 30000 -x \
    -r "$project/datasets/metagenomicDB/$dataset/${dataset}_reads" \
    -q "$project/datasets/queryFiles/covidQueryFiles/${query}_chunks/${query}_queries_0-999" \
    -f "$project/tools/parmik/CK_INDEX/$dataset/" -o "$base_out" \
    -p experiments/parmik/CK_SSW_ID_PRCNTG/PenaltySets/2484_1111_2444_2288_2848
```

**Indexes and alignments.** For a fresh eight-pair experiment, build PARMIK,
then run the stages in order. These preview commands print the actual tool commands.
On the configured cluster, change `commands` to `submit` to run that stage;
let the indexes finish before submitting alignments. For Figures 3 and 5
alone, select `--datasets SRR12432009`, `--queries NC_045512`, `--pi 90`
and alignment tools `parmik-m4 blast bowtie2 minimap2`. The index runner
accepts the dataset and index tools `parmik blast bowtie2 minimap2`.

```bash
make -C src
run=experiments/figure4a
python3 "$run/build_indexes.py" commands --datasets all --tools all --cores 1
python3 "$run/run_alignments.py" commands --datasets all --queries all --pi 85 90 95 --tools all --cores 8
```

The [index builder](../experiments/figure4a/build_indexes.py) builds 16 shared indexes.
The [alignment runner](../experiments/figure4a/run_alignments.py) produces 88 primary
alignment archives and their elapsed-minute files. Bowtie 2 and minimap2 each
reuse one alignment per pair at all three PI thresholds. PARMIK M=4, PARMIK M=7,
and BLAST each have separate alignments per PI. For the first Bowtie 2 pair,
the paper plot reads the timing and completion marker from the separate
`tools/bowtie2/SRR12432009/NC_045512/figure4a-8core-2.5.5-default-score-repeat1/`
directory. Its `repeat.slurm` records the repeat; the input archive includes
both required timing files. The primary Bowtie 2 alignment supplies the recall data.

**Baseline comparisons.** After alignments finish, choose the selections below.
Each command previews pending comparisons. Append `--submit` to the selected
command to run them. Existing complete reports are reused. The [runner](../experiments/figure4a/run_comparisons.py)
invokes PARMIK mode 4, implemented in [CompareWithBaseLine.h](../src/Includes/CompareWithBaseLine.h).
Reports go under `tools/comparison/<dataset>/<query>/<parameter_folder>/`.
The [threshold reader](../plot/FigurePlots/baseline_counts.py) validates the
reports, and the [shared plotting helpers](../plot/FigurePlots/plot_figures_4b_5.py)
resolve the matching experiment directories.

```bash
cmp=experiments/figure4a/run_comparisons.py

# Figure 3, also used by Figure 5. Figure 4A's selection includes these jobs.
python3 "$cmp" --datasets SRR12432009 --queries NC_045512 --pi 90 --tools parmik-m4 blast bowtie2 minimap2

# Figure 4A: eight pairs × three identity thresholds × five tool/settings combinations.
python3 "$cmp" --datasets all --queries all --pi 85 90 95 --tools all

# Figure 4B: add the polished IKT=5000 historical alignment for each pair.
python3 "$cmp" --datasets all --queries all --pi 90 --historical-parmik IKT5000_SC1

# Figure 5: all three historical variants, for the pilot pair only.
python3 "$cmp" --datasets SRR12432009 --queries NC_045512 --pi 90 \
    --historical-parmik IKT5000_SC1 IKT0_SC0 IKT5000_SC0
```

The last two commands read saved one-core `parmikAln.txt` or `parmikAln.txt.zst`
from `tools/parmik/IK_SSW_PF/<dataset>/<query>/<parameter_folder>/`.
`SC1` means polishing enabled, `SC0` disabled, and `IKT0` means all k-mers.
The [historical alignment jobs](../experiments/parmik/IK_SSW_PF/SRR12432009/NC_045512/)
document the parameters for producing these inputs. Figure 4C can be typeset
separately with `python3 plot/FigurePlots/plot_kmer_cluster.py`.

## Rerun the Figure 6 experiments

**Inputs.** Use the processed `SRR12432009_reads` FASTA and the 29,754
`NC_045512_queries` FASTA records. Their numeric ID suffixes identify the
reads and queries across tools. The [SHA-256 manifest](figure6/inputs.sha256)
identifies the exact files used. Full alignment runs require these FASTAs or
equivalent local copies. The repository includes the [read](../dataPrepare/readPrepare/sampleUniqueReads.py)
and [query](../dataPrepare/queryPrepare/kmerizingTheQueryFile.py) preparation scripts.
The manifest paths are relative to the project's `datasets/` directory.

**Indexes and alignments.** The four shared aligners use the same eight-core
runs as Figures 3–5. The [configuration](../experiments/figure4a/figure4a_config.py)
defines the input paths, binary locations, versions and Slurm CPU placement.
The recorded versions were PARMIK `e0ae366`, BLAST+ 2.17.0+, Bowtie 2 2.5.5,
and minimap2 2.31-r1302. Build PARMIK with `make -C src`.
For a new installation, set the project and binary paths, CPU model, nodes and
partition to match the site. Preview the actual commands with

```bash
python3 experiments/figure4a/build_indexes.py commands --datasets SRR12432009 \
    --tools parmik blast bowtie2 minimap2 --cores 1
python3 experiments/figure4a/run_alignments.py commands --datasets SRR12432009 \
    --queries NC_045512 --pi 90 --tools parmik-m4 blast bowtie2 minimap2 --cores 8
```

On the configured Slurm cluster, replace `commands` with `submit` in each
command, indexes first. The runners reuse completed jobs. Use separate project
storage for a fresh repeat. See the [index builder](../experiments/figure4a/build_indexes.py)
and [alignment runner](../experiments/figure4a/run_alignments.py).

**BWA.** Figure 6 also uses BWA-MEM 0.7.19 with `-t 8 -k 11`.
The experiment reused the BWA index of the processed reads. To build one on
a fresh system and run the same alignment, set the paths below.

```bash
project=/p/lava/parmik/partialMatcherProject
bwa=$(command -v bwa)  # BWA 0.7.19
reads="$project/datasets/metagenomicDB/SRR12432009/SRR12432009_reads"
queries="$project/datasets/queryFiles/covidQueryFiles/NC_045512_queries"
bwa_root="$project/tools/bwa/SRR12432009"
mkdir -p "$bwa_root/index"
# Run the next line only when building a fresh index.
"$bwa" index -p "$bwa_root/index/index" "$reads"
sbatch experiments/bwa/SRR12432009/NC_045512/align_bestmatchperquery.slurm \
    "$bwa" "$bwa_root/index/index" "$queries" "$bwa_root/NC_045512/figure6-bwa-0.7.19-seeds"
```

The [BWA runner](../experiments/bwa/SRR12432009/NC_045512/align_bestmatchperquery.slurm)
writes `bwa-k11.sam.zst`. The original production job was 7018026. Its
`run.slurm`, time log, and compressed output are in the destination shown above.

**Compute the counts and draw the figure.** After all five alignments finish,
run the commands below on the configured project storage. The [counting script](../plot/FigurePlots/plot_figure_6.py)
compiles the [C++ best-hit reader](../plot/FigurePlots/figure6_best_hits.cpp) and
streams the five archives through `zstd`. This step requires a C++20 compiler
and `zstd`. The [plotter](../plot/FigurePlots/plot_bestmatchperquery.py) reads the resulting TSV.

```bash
out=./reproduced-figures/bestmatch
python3 plot/FigurePlots/plot_figure_6.py --counts-only --output-dir "$out"
cmp "$out/figure_6_counts.tsv" figure-results/figure6/figure_6_counts.tsv
python3 plot/FigurePlots/plot_bestmatchperquery.py \
    --counts "$out/figure_6_counts.tsv" --output "$out/bestmatchperquery.pdf"
```

On another machine, add `--queries /path/to/NC_045512_queries --archive-dir /path/to/alignments`
to the counting command. Place or symlink these five files directly in that directory.

| Tool | Archive name | Production directory relative to `tools/` |
| --- | --- | --- |
| PARMIK M=4 | `parmikAln.txt.zst` | `parmik/IK_SSW_PF/SRR12432009/NC_045512/figure4a-8core-e0ae366/M4/` |
| BLAST | `blast.tsv.zst` | `blast/SRR12432009/NC_045512/figure4a-8core-2.17.0+/` |
| Bowtie 2 | `bowtie2.sam.zst` | `bowtie2/SRR12432009/NC_045512/figure4a-8core-2.5.5-default-score/` |
| minimap2 | `minimap2.sam.zst` | `minimap2/SRR12432009/NC_045512/figure4a-8core-2.31-r1302/` |
| BWA | `bwa-k11.sam.zst` | `bwa/SRR12432009/NC_045512/figure6-bwa-0.7.19-seeds/` |

Figure 6 compares each tool directly with PARMIK. It filters hits at 90%
identity, ranks them by length and then by fewer edits, and retains every
equally best read ID. A shared read means the two best-read sets intersect.
Panel A should total 29,754 queries for each tool. Panel C uses only queries
with hits from both tools, so its denominator varies by row.

## Recover the Figure 7 data from project storage

To reconstruct the input directory for the new Figure 7, start at the repository
root. The commands below aggregate the historical before/after report and copy
the three archived sensitivity tables and the original illustration. The
destination is separate from the saved paper figure.

```bash
pilot=/p/lava/parmik/partialMatcherProject/tools/parmik/IK_SSW_PF/SRR12432009/NC_045512
suffix=P_2484_1111_2444_2288_2848
data7=./reproduced-figures/figure7-inputs
mkdir -p "$data7"

LC_ALL=C awk -v OFS='\t' '{++n[$1,$2]} END {for (p in n) {split(p,v,SUBSEP); print v[1],v[2],n[p]}}' \
    "$pilot/IKT0_K11_PI90_M4_T1_SC0_${suffix}/SC_vs_NoSC.txt" \
    | LC_ALL=C sort -k1,1n -k2,2n > "$data7/polishing-lengths.tsv"
cp "$pilot/IKT0_K12_PI90_M5_T1_SC1_${suffix}/kmerLenSensitivity/kmerLenSensitivityAnalysis" "$data7/kmer-length.tsv"
cp "$pilot/IKT100000_K11_PI90_M4_T1_SC1_${suffix}/iktSensitivity/iktSensitivityAnalysis" "$data7/ikt.tsv"
cp "$pilot/IKT0_K11_PI90_M6_T1_SC1_${suffix}/minNoKmerSensitivity/minNoKmerSensitivityAnalysis" "$data7/shared-kmers.tsv"
cp figure-results/figure7/polishing-example.pdf "$data7/"
python3 plot/FigurePlots/plot_polishing_and_sensitivity.py --data-dir "$data7" \
    --output ./reproduced-figures/polishing_and_sensitivity.pdf
```

The [historical evaluator](../src/Includes/EvaluateSecondChance.h) produced
`SC_vs_NoSC.txt` by matching PARMIK alignments with polishing off and on.
Its [Slurm job](../experiments/parmik/IK_SSW_PF/SRR12432009/NC_045512/scEval_IKT0_K11_PI90_M4_T1_P_2484_1111_2444_2288_2848.slurm)
records both alignment paths and the argument order. It used a special build;
the call to `evaluateSecondChance` is commented out in the usual [main.cc](../src/main.cc).
For D–F, the historical three-column tables are available on disk. A script
assembling them from the individual false-negative reports and timing logs was
not located. For C, the plotting input is the PDF artwork itself.

## Additional notes on figure inputs

- **Figures 3–5.** The [plot input archive](plot-inputs.tar.gz) contains the
  original threshold tables, the Figure 5(d) length-difference histogram and
  the elapsed alignment times in minutes with their Slurm completion IDs.
  Paths inside the archive are relative to the project's `tools/` directory.
  Figure 4(a) uses the Bowtie 2 timing repeat (job 7007906) for the first pair.
  For fresh indexes and alignments use the shared runners above. For fresh
  counts use the [comparison runner](../experiments/figure4a/run_comparisons.py)
  and the matched Smith–Waterman baseline. The [experiment guide](../plot/FigurePlots/README.md)
  documents dataset selections, the historical PARMIK polishing variants and
  the recall definition.
- **Figure 7(a,b).** The two plotting scripts accept either the original
  `SC_vs_NoSC.txt` (one before/after length pair per alignment) or the bundled
  three-column table (before, after, frequency). The latter represents
  46,393,151 alignment pairs, of which 10,191,353 increased in length.
  See [scatter plot](../plot/polishingEval.py) and [heatmap](../plot/polishingHeatmap.py).
- **Figure 7(d–f).** Each historical input row gives the parameter value,
  normalized false-negative count and alignment time in minutes. The scripts
  plot the [k-mer length](../plot/kmerLenSensitivityAnalysis.py),
  [inexpensive k-mer threshold](../plot/iktSensitivityAnalysis.py) and
  [minimum shared k-mer count](../plot/minNoKmerSensitivityAnalysis.py).
  The Figure 7 caption identifies the reference settings as K = 9 in D, all
  k-mers in E (the last IKT row), and M = 2 in F. The saved count is zero at
  each reference setting. These times belong to the historical sensitivity experiments.
- **Figure 4(c).** The [aligned rows](figure4/kmer-cluster-aligned.txt) were
  transcribed from the [manuscript panel](figure4/kmer-cluster.pdf). Its base
  colors and printed characters independently identify the same 525 cells.
  The [plotter](../plot/FigurePlots/plot_kmer_cluster.py) typesets those rows
  in the published order. The original Clustal Omega run files were unavailable.
- **Figure 7(c).** Both layouts embed the [original manuscript illustration](figure7/polishing-example.pdf).
  The [themed plotter](../plot/FigurePlots/plot_polishing_and_sensitivity.py) places it
  in the upper-right cell of the two-row grid. In D–F, each left axis shows normalized
  false-negative counts (×10⁸ for D and F, ×10⁷ for E), and each right axis shows minutes.
