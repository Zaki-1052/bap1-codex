<!-- investigations/nanopore/reproduce.md -->
# Reproducing the study

[Findings](README.md) · [Methods](methods.md) · [Source files and archive checks](inputs.md) · [Study history](history.md) · [Code bundle](provenance/code.tar.gz) · [Code hashes](provenance/code.tsv) · [Software](provenance/software.tsv) · [Execution logs and exit codes](provenance/runs.tsv) · [Retained inventory](provenance/work.tsv) · [Output hashes](provenance/outputs.tsv)

## Starting state

Use the dedicated research tree with the shared analysis inputs rebuilt or present. From the root containing `research`, `work` and `repos`, the study is under `research/investigations/nanopore`. If using a different location, set `ASTRA_ROOT`, `RESEARCH`, `WORK`, `REPOS`, `PY` and `MARINER` as necessary before invoking a script. [The study environment](activate.sh) sources [the shared environment](../../code/activate.sh) and relocates caches and temporary files to work/scratch/nanopore.

This is an extension of an existing analysis. A standalone download of these scripts doesn't contain the laboratory DNA counts or chromosome references. The compact starting points are as follows.

| Starting input | Location under work unless linked | Regeneration or audit |
|---|---|---|
| Exact mm10 reference and all 16 sample coordinates | reference_data/mm10.fa and retained/cg | [Core convention](../../code/core/README.md) · [Sequence identity](../masking/results/sequence.tsv) |
| Integer laboratory counts | retained/quant/P12 and retained/quant/adult | [Counts study](../counts/README.md) · [File checksums](../acquisition/results/tiles.tsv) |
| Tile list, signed marker screens, age labels, activity ranking | retained/acquisition/tiles, [window file](../acquisition/results/windows.parquet), [gene table](../progression/results/switch_genes.tsv.gz) | [Acquisition workflow](../acquisition/methods.md) |
| Context words, scores, shifted control, exact mm9 membership | retained/sequence | [Preference loader](../sequence/preferences.py) · [Grid](../sequence/grid.py) · [mm9 agreement](../sequence/cross_assembly.py) · [Published source files](../sequence/results/public_tables.tsv) |
| mm9 CpG arrays and reciprocal maps | retained/ring_dna/chr*_mm9.npy and chr*_align.tsv.gz | [Reference](../ring_dna/mm9.py) · [Transfer](../ring_dna/lift.R) |
| Li controls | retained/ring_dna/li | [Preparation](../ring_dna/li_cg.py) · [Laboratory audit](../valleys/methods.md#cortical-data) · [Eight selected libraries](results/li_inputs.tsv) |
| Earlier unmasked laboratory estimates for the check | [lab_effects.tsv.gz](../sequence/results/lab_effects.tsv.gz) | [Shared populations](../sequence/populations.py) · [Parent estimator](../sequence/slopes.py) |

The shared sample table and assay software also expect the laboratory repository copies in their original relative layout. The public-data steps use anonymous HTTPS to the official NCBI, UCSC, ENA, publisher, source-code and author endpoints. No credentials, model training or raw-read basecalling are needed. The archive-header diagnostic only requests 64 KiB on public signal files if available at run time. The scientific analysis uses the deposited processed tables.

## Commands

The new entry point runs the separate stages in dependency order. It does not install packages. It writes to the designated study paths, so rerun in a copy to preserve the original outputs. The original command logs are retained. Reproduction logs default to filenames with the repeat prefix.

```bash
cd /data2/codex
taskset --cpu-list 26,27 bash research/investigations/nanopore/reproduce.sh all
```

I used the indicated two CPUs on the EC2 instance. Change or omit that affinity list if the CPU numbers differ on another machine. During the original execution I ran independent steps concurrently, on the same two cores, and ran most analysis stages one core at a time. The table below gives the individual stage arguments to [the runner](reproduce.sh). They also document how to resume if the shared inputs are already present.

| Argument | Main steps | Prior stages |
|---|---|---|
| sources | GEO, ENA, SRA metadata, UCSC, supplementary files, aggregate commercial controls, ACE tables | Shared environment |
| counts | Build parser, verify assembly and masks, prepare counts, independent R and pandas checks, cache the laboratory grid, aggregate ACE | sources |
| core | Projection tests, two reference mice, lab estimates at the same positions, direct gaps, signs and calibration | counts |
| secondary | Lab before coverage restriction, then depth, masking, sequence and weighting variants | counts |
| orientation | Sequence match, independent reaggregation, heterogeneity, nested regressions, longer motifs, odds, rank check | counts |
| tissues | Shared ACE and nanopore sites, cortical directions and endpoint matching | counts |
| response | Within-tile Bap1 projections, chromosome-held-out predictions, exact context and absolute asymmetry checks, direct pairs | counts |
| report | Compact summaries, figures and final consistency checks | All earlier analysis stages |

For one program, work from the study directory. This example recomputes a summary from the saved sufficient statistics, then checks the resulting table. A separate log label protects the original run log.

```bash
cd /data2/codex/research/investigations/nanopore
LOGNAME_NANO=recheck_core bash run.sh summarize.py core
LOGNAME_NANO=recheck_estimates bash run.sh verify.py base
```

I ran the two sensitivity stages under [the bounded writer](bounded.py). When a chromosome log contains complete rows ending with count and index hashes, use `bash run.sh bounded.py support --verified-log logs/support_moments.log` to verify and reuse those completed chromosome matrices. The script regenerates all other chromosomes. Pass only logs from the same data and code state. The original support job used the initial 60 GiB free-space threshold. After the primary investigator authorized a 50 GiB floor for small calculations, I rechecked both files for each of the first four chromosomes and restarted at chromosome 5. [Initial log](logs/support_moments.log) · [Resume log](logs/support_resume.log).

## Reusing the counts

Each GSM subdirectory under `work/retained/nanopore` contains chr1.npz through chr19.npz. The count matrices follow the [shared 18,698,728-position grid](../sequence/results/grid.tsv). They have axes of mm10 dyad, mm10 strand (+ then −), and count type (H, M, C, deletion, confidence failure, different base, no call). The order of the four libraries is GSM8582102–05. The two technical rows for CBM2 precede both rows for CBM3. Coordinates in `map` include the zero-based plus C on both assemblies. A target of −1 and strand 0 means no complete sequence match. For an inverted mapping the stored strand axis is already reversed to follow mm10. A valid depth of zero means **unobserved**.

```bash
cd /data2/codex/research/investigations/nanopore
source activate.sh
"$PY" - <<'PY'
from data import get_map, counts
pos10, pos39, orientation, visible, full_visible = get_map("chr14")
raw = counts("chr14")
valid = raw[:, :, :, :3].sum(axis=3)
use = (valid.min(axis=(1, 2)) >= 5) & visible
print(len(pos10), use.sum(), ((orientation < 0) & use).sum())
PY
```

The [sampling aid](results/example_counts.tsv.gz) contains 7,200 strand-by-library records for 898 distinct CpGs in the first screen. A few sites qualify in more than one selection. I selected up to six examples per chromosome, group and orientation class with a fixed seed (85917), irrespective of measured signal. It is not a sample for estimating effect sizes. [Score table](results/biochemical_scores.tsv.gz) · [Extraction code](score_export.py)

The `ace` subdirectories use the same position and strand axes, with two count fields, nonconverted and coverage. `moments` holds chromosome sums of products and their indices, and `rank` holds the context-stratified aggregates for the affine measurement check. Intermediate per-chromosome laboratory panels and full mm39 sequence-mask tables are in `work/scratch/nanopore`. The coordinate-matched counts in retained are reusable without that scratch space. Raw processed GEO and UCSC files and the inspected publication material remain under `work/downloads/nanopore`. The [inventory](provenance/work.tsv) gives each location, regeneration step, size and digest. Output gzip and PDF files may receive different creation timestamps on a rerun. Compare table contents and coordinates, not just compressed byte identity.
