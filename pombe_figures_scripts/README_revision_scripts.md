# Scripts added for the revised manuscript

These scripts belong in `pombe_figures_scripts/`. They are stand-alone: unlike the shell and R scripts in this folder they
do not need the `fork_arrest` `config` files. Each is run as

```bash
python <script> /path/to/input_dir /path/to/output_dir
```

where `input_dir` holds the files downloaded from Zenodo (DOI 10.5281/zenodo.15365202) and `output_dir` receives the
tables and figures. Three of the Zenodo files are zip archives (`pause_sites-AW2224_assembly.zip`,
`pause_sites-rDNA.zip` and `brdU_positive_read_ids-ASM294v2.zip`): unpack them into `input_dir`, so that every file sits
directly in that folder. The input files of each script are listed, by their Zenodo file names, at the top of the script.
All files aligned to the AW2224 assembly must be in the coordinates of `reference_AW2224_assembly.fasta`.

| Table / figure | Script | What it does |
|---|---|---|
| Pause lists and pause tracks, unique genome | `apply_read_end_rule.py` | keeps the pauses more than 5 kb from both ends of the molecule and makes the pause-count tracks from them |
| Figure 3C, Supplementary Figure S6C | `Fig3C_Supp_Fig6C_rDNA_pause_tracks.py` | draws the normalised pause count per rDNA unit (leading, lagging, left fork, right fork) from the rDNA pause tracks |
| Supplementary Table S3A, S3B | `Supp_TableS3_step1_read_table_from_modbam.sh` | lists every aligned read of the three main datasets (needs samtools) |
| | `Supp_TableS3_step2_nuclear_read_counts_and_N50.py` | counts nuclear reads carrying BrdU, forks, initiations, terminations and pauses; N50 of each class |
| Supplementary Figure S3C, D | `Supp_Fig3C-D_S_phase_sampling.py` | share of pauses, initiations and terminations in each replication-time decile; draws panels C and D |
| Supplementary Figure S4 | `Supp_Fig4_initiation_termination_percentage.py` | initiation and termination events as a percentage of fork coverage; draws the figure |
| Supplementary Figure S6D-F | `Supp_Fig6D-F_rDNA_pause_cluster_fits.py` | fits Gaussian mixture models to rDNA pause positions across thresholds, bin sizes, bin phases and datasets |
| | `Supp_Fig6D-F_plot.py` | draws panels D-F from the fits |
| | `rdna_pause_mixture_model.py` | the mixture model (imported by the two scripts above; keep it in the same folder) |
| Supplementary Figure S7A, B | `Supp_Fig7A-B_pause_concordance.py` | correlation of pause counts between datasets; pause-enriched loci |
| Supplementary Figure S7D, E | `Supp_Fig7D-E_MPS1_pause_frequency.py` | pausing frequency at MPS1, observed and corrected for detectability; fork direction at MPS1 |
| Supplementary Figure S7A-E | `Supp_Fig7_plot.py` | draws the whole figure (panel C directly from the pause tracks) |
| Supplementary Figure S8A-D | `Supp_Fig8_centromere_tRNA_pausing.py` | pausing in centromeres and at centromeric tRNA genes, by encounter orientation; draws the figure |
| Figures 4B, C and 5B-E | `figure_redraws/` | redraw these panels inside the layout of the submitted figures (see "Figure redraws" below) |

## The read-end rule

For the unique genome, a pause is used only if it lies more than 5 kb from both alignment ends of the molecule (column
`keep_if_pause_not_close_to_end` of the pipeline table `pause_detect/pauseList_processed`). The two BrdU-density columns
of that table are not used for the unique genome; they are used for the rDNA, whose pause files are taken from the
pipeline as they are. `apply_read_end_rule.py` makes, for one dataset, the pause list `pauses-<ds>-R9-AW2224_assembly.tsv`
and the tracks `count_pauses_500bpwindow-`, `count_pauses_10kbwindow-`, `count_left_pauses-` and
`count_right_pauses-<ds>-R9-AW2224_assembly.bedgraph`:

```bash
python apply_read_end_rule.py <run>/pause_detect/pauseList_processed reference_AW2224_assembly.fasta IDS_65 $IN
```

The files on Zenodo are the output of this step, so it does not have to be repeated to run the other scripts.

## Order of running

```bash
IN=/path/to/input_dir; OUT=/path/to/output_dir
samtools index -M $IN/*.mod.bam

python Fig3C_Supp_Fig6C_rDNA_pause_tracks.py $IN $OUT

bash   Supp_TableS3_step1_read_table_from_modbam.sh $IN $OUT
python Supp_TableS3_step2_nuclear_read_counts_and_N50.py $IN $OUT

python Supp_Fig3C-D_S_phase_sampling.py $IN $OUT
python Supp_Fig4_initiation_termination_percentage.py $IN $OUT

python Supp_Fig6D-F_rDNA_pause_cluster_fits.py $IN $OUT      # about 500 model fits; optional third argument = number of processes
python Supp_Fig6D-F_plot.py $IN $OUT

python Supp_Fig7A-B_pause_concordance.py $IN $OUT
python Supp_Fig7D-E_MPS1_pause_frequency.py $IN $OUT
python Supp_Fig7_plot.py $IN $OUT

python Supp_Fig8_centromere_tRNA_pausing.py $IN $OUT
```

## Pause detection settings

Pauses were detected with `run_rDNA_detectSummary.sh` (in `fork_arrest_scripts/scripts/`). Its 12th and 13th arguments
set the window, in thymidines, and the minimum spacing between pauses on one read, in multiples of three windows:

| Data | window_T | peak_spacing | In the manuscript |
|---|---|---|---|
| rDNA, IDS_65 | 290 (default) | 5 (default) | window 3 x 290T, pauses at least 15 x 290T apart |
| Unique genome, IDS_52, IDS_65 and IDS_126 | 300 | 1 | window 3 x 300T, pauses at least 3 x 300T apart |
| rDNA, IDS_52 and IDS_126 | 300 | 1 | as for the unique genome |

## Requirements

Python 3.9 or later with numpy, pandas, scipy, statsmodels, matplotlib and pysam; samtools for step 1 of Table S3.
The scripts were run with numpy 2, pandas 3, scipy 1.17, statsmodels 0.15 and pysam 0.24. Random seeds are fixed, so
repeated runs give the same tables.

## Notes

- Panels A and B of Supplementary Figures S3 and S6 are produced by the existing scripts and pipelines; the scripts
  here draw only the panels named above.
- `Fig3C_Supp_Fig6C_rDNA_pause_tracks.py` stops if the four tracks of a dataset are not on one scale (leading + lagging
  must equal left + right in every window).
- `Supp_Fig3C-D_S_phase_sampling.py` reads the replication time of a window by its coordinate: 14 one-kb windows are
  absent from `replication_time_s_pombe.bed`, so reading by row number would shift later windows.
- `Supp_Fig7A-B_pause_concordance.py`: the two equal-depth subsets of a dataset are non-overlapping sets of whole
  molecules, because one molecule can carry several pauses.
- `Supp_Fig7_plot.py`: the gene names beside the enriched loci in panel B were assigned by hand (see the note at the
  top of the script).
- `Supp_Fig7D-E_MPS1_pause_frequency.py` reads only the reads across MPS1 from each mod.bam, so it needs the index
  files but not much memory or time. It repeats the pause test of the pause-detection pipeline with the settings used
  for all three datasets (a window of 3 x 300 thymidines either side of each position and a minimum spacing of
  3 x 300 thymidines between pauses on one read; `SETTINGS` near the top of the script) and applies the read-end rule
  to observed and simulated pauses.

## Figure redraws

`figure_redraws/Fig4_redraw.py` (with `Fig4_extract_reads.py`) and `figure_redraws/Fig5_redraw.py` redraw the data
panels of Figures 4 and 5 inside the layout of the submitted figures. Besides the Zenodo files they need the submitted
figure file (or a copy with the old panels removed) and the BrdU calls of the example molecules; their usage text
lists these. `Fig5_redraw.py` marks the pauses of panel B with diamonds, which were changed to triangles by hand in
the manuscript figure.
