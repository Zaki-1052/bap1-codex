<!-- reviews/histone_overlap/reproduce.md -->
# Reproducing the audit

Start on the EC2 workspace or its equivalent with the research environment and original inputs. The archived scripts are under `/data2/rs_256/workdir/overlap/`. [Candidate manuscript and run files](sources/archive_sources.tsv), [earlier runs](earlier/inputs.tsv), [tested rows](comparisons/inputs.tsv), [assay labels](controls/inputs.tsv) and [archived results](comparisons/detail_inputs.tsv) have input manifests. The restored trees must preserve the source-version distinctions in [versions.md](versions.md). For the public library check, use the retained mapping outputs from [fragments](../../investigations/fragments/) and [masking](../../investigations/masking/). The tested peak and direct comparison stages can run without those remaps.

Use an independent copy with the scripts and reports and fresh destinations for `sources`, `comparisons`, `earlier`, `controls` and `figures`. Preserve the existing originals. `LAB_RS`, `REPOS`, `RESEARCH`, `WORK`, `MARINER` and `PY` are location settings. The sample sheets retain absolute laboratory BAM paths. The four public age and genotype groups are kept distinct.

```bash
source research/code/activate.sh
export POLARS_MAX_THREADS=1 JOBLIB_MULTIPROCESSING=0
export TMPDIR="$WORK/scratch/histone_overlap"
export XDG_CACHE_HOME="$TMPDIR/cache" MPLCONFIGDIR="$TMPDIR/mpl"
mkdir -p "$TMPDIR"
cd research/reviews/histone_overlap
set -euo pipefail
env -u R_LIBS_SITE -u R_LIBS_USER conda run --prefix /home/ubuntu/miniconda3/envs/R_env Rscript --vanilla archive.R >archive.log 2>&1
env -u R_LIBS_SITE -u R_LIBS_USER conda run --prefix /home/ubuntu/miniconda3/envs/R_env Rscript --vanilla older_genome.R >older_genome.log 2>&1
"$PY" -u source_check.py sources >source_check.log 2>&1
"$PY" -u versions.py earlier >versions.log 2>&1
"$PY" -u fixed.py comparisons >fixed.log 2>&1
"$PY" -u direct.py comparisons >direct.log 2>&1
"$PY" -u detail.py comparisons >detail.log 2>&1
"$PY" -u resolution.py comparisons >resolution.log 2>&1
"$PY" -u controls.py controls >controls.log 2>&1
"$PY" -u control_link.py controls >control_link.log 2>&1
"$PY" -u figures.py figures >figures.log 2>&1
"$PY" -u verify.py >verify.log 2>&1
```

All analytical stages ran individually. The two R object inspections use the recorded lab environment via conda. The older genome run's inspector was renamed after execution. `archive_initial.R` and its log are the earlier inspection without individual parameter slots. The eight-set and six-set claims were checked against the native data and candidate plot exports. The earlier comparison and the current reanalysis have deliberately different intervals and denominator definitions.

### Resolved diagnostics

* [First attempt](first_attempt/fixed.log) stopped when the dual-mark group's sparse chromosome-by-width strata gave no usable reference. A [second restriction](sparse_test/fixed.log) was too broad and removed a separate 77-pair summit sensitivity. I restricted the exclusion to the dual-mark context only. [Successful run](fixed_before_sparse_mask.log) recovered the earlier principal tables byte for byte. To avoid misleading odds on extremely sparse groups I then withheld all odds and intervals for the dual-mark group. [The final run](fixed.log) wrote to `$TMPDIR/final_fixed`. All six principal files compared byte-identical with the results in `comparisons/`. Only `context.tsv` required updating. Empty statistics there are intentional.
* [Control log before correcting the scale](controls_unfloored.log) found zero and subunit means. The two source groups with this issue had concentration zero at all four such values. Applying the log floor confirmed the match. An [existing empty output directory](controls_directory.log) blocked the first retry. I moved that empty directory to scratch before the [successful run](controls.log).
* Candidate art was inspected separately from the new figures. The [full-peak adult table](figures/adult.tsv) and [developmental table](figures/development.tsv) drive the plotted comparisons. I inspected both PNGs. The temporary raster copies of candidate PDFs, initial versions of the older export directory, plotting cache and duplicate verification output in `work/scratch/histone_overlap` are disposable.

[Final consistency check](verify.log) · [Review code](verify.py). Use `sha256sum -c SHA256SUMS` inside this folder to check the delivered files. All paths to shared data were read-only.
