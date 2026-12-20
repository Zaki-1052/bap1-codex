<!-- reviews/audit_contacts/reproduce.md -->
# Reproduction and scope

Work in a copy of the research directory. The scripts that generate a table directory require a **fresh** output directory. Paths below assume the original EC2 laboratory tree and the [research environment](../../code/activate.sh). All reported evidence here is from the EC2 runs. Relative links point into the downloaded research folder. The lab copies themselves remain unchanged.

### Tested commands

From `/data2/codex` run the shell setup below. Keep copies of the existing logs if comparing across runs. The scripts check inputs against the earlier retained investigations. The earlier 4G verification specifically reuses the original archive, so perform the snapshot before replacing anything with a newer source replay.

```bash
source research/code/activate.sh
cd research/reviews/audit_contacts
export TMPDIR="$WORK/scratch/audit_contacts" POLARS_MAX_THREADS=1
export XDG_CACHE_HOME="$TMPDIR/cache" MPLCONFIGDIR="$TMPDIR/mpl"
mkdir -p "$TMPDIR"
set -euo pipefail
```

Run these in a fresh working copy, preserving the scripts but starting without `live`, `checks`, `prefix_checks`, `tested`, `domain_checks`, `replacement`, `anchor_checks` or `abc_checks`. Each command is a separately executed stage. Logs use the names shown.

```bash
"$PY" -u snapshot.py live >snapshot.log 2>&1
bash test_replay.sh >test_replay.log 2>&1
env -u R_LIBS_SITE -u R_LIBS_USER conda run --prefix /home/ubuntu/miniconda3/envs/R_env Rscript --vanilla \
  -e 'cat(as.character(packageVersion("regioneR")),"\n"); print(regioneR::randomizeRegions)' >randomize_function.log
env -u R_LIBS_SITE -u R_LIBS_USER conda run --prefix /home/ubuntu/miniconda3/envs/R_env Rscript --vanilla \
  test_space.R test_space.tsv >test_space.log 2>&1
"$PY" -u overlap.py checks >overlap.log 2>&1
"$PY" -u closed.py tested >closed.log 2>&1
"$PY" -u domains.py domain_checks >domains.log 2>&1
"$PY" -u prefixes.py prefix_checks >prefixes.log 2>&1
"$PY" -u replacement.py replacement >replacement.log 2>&1
"$PY" -u plot.py replacement >plot.log 2>&1
"$PY" -u anchors.py anchor_checks >anchors.log 2>&1
"$PY" -u abc.py abc_checks >abc.log 2>&1
"$PY" -u verify_astra.py >verify_astra.log 2>&1
```

* [Snapshot](snapshot.py) uses [the frozen contact manifest](../../investigations/contacts/results/input_index.tsv), [the 171-interval comparison manifest](../../investigations/nuclear/results/panel_inputs.tsv), and their original lab sources. [An earlier run](snapshot_initial.log) counted all Path objects as unequal to their strings in the displayed relocation counter. The corrected rerun used strings for both. Both output trees compared exactly with `diff -r`. The historical [replay test](test_replay.sh) executed using the four hunks now saved as [original_four.patch](original_four.patch), then extracted [the three-file patch](replay.patch) for application because the parent already updated the nuclear path separately. The latter is the current replay check. It can also verify an already applied patch in the working copy. It never patches the shared laboratory tree.
* [Sampler test](test_space.R) reads only the verified BED loader function from the original R script, evaluates the original randomization in the shared R environment, and measures containment. [Prefix analysis](prefixes.py) verifies original counts for all three affected runs, both peak geometries and both cross-age spaces. See [software record](test_space.log), [diagnostic](test_space.tsv) and [analytic checks](prefixes.log).
* [Overlap](overlap.py), [tested sets](closed.py), [compartment masking](domains.py) and [reconstruction](replacement.py) are successive layers of the final panel audit. BEDTools 2.31.1 comes from the private mariner prefix. See [inputs](replacement/inputs.tsv) and the [panel report](panels.md). I inspected both rendered PNGs and the current 4G raster. The two display formats and the editable version come from the same plotting call.
* [ABC](abc.py) depends on the [historical pair corrections](../../investigations/contacts/results/abc_restored_pairs.tsv.gz). [Independent checks](verify_astra.py) use the retained [contact](../../investigations/contacts/README.md) and [nuclear](../../investigations/nuclear/reproduction.md) arrays and current downloaded result tables. The joblib warning recorded in the verification log refers to process creation under the sandbox. CPU computation was serial as intended.
* [Resolution comparison](loop_check.sh) needs raw laboratory maps for re-extraction. The permanent raw window sums in [loops](loops/) suffice for refitting without those files. The comparison also uses the downloaded `replacement/` tables. The wrapper replays the individually run commands in sequence. It uses new output and log paths. Pass a new directory after the filename, e.g. `bash loop_check.sh recheck`. No additional packages are installed.

The [project environment](../../environments/) records additional dependency details. For the individual audit the path overrides are `LAB_RS` (normally `/data2/rs_256`), `REPOS`, `WORK`, `RESEARCH`, `PY` and `MARINER`. The historical manifest check assumes original absolute paths for any size-only inputs. Genome assemblies, native gene annotation versions, sample identities and output units are inherited from the inputs named at each stage. Use `LAB_2` as well if relocating the nuclear panel test.

### Distinguishing old and newly regenerated summaries

The [old 4G summaries](archive/direction_summary.tsv), [original input hashes](archive/direction_files.tsv) and original manifests in [archive](archive/) are frozen separately. The snapshot now reads those copies, so a later full replay does not erase the baseline. [The new snapshot](new_snapshot.log) compared byte-for-byte with the earlier snapshot. [The current summary check](compare_replay.py) in `test_replay.sh` reads the actual CSV hash from each manifest. It requires the reversed convention only for the former digest, requires corrected labels for the revised digest and rejects an unknown digest. The other columns must equal the original values. [Verification](compare_replay.log) covered the unchanged archive and two separate scratch replays on the current source, including the primary investigator's patched replay. The original check used a direct before-versus-after inequality and would fail if both replays already had corrected source labels. Its [archived version](test_replay_initial.sh.txt) preserves that intent. The new assertion and patch state were checked separately without fitting the same models again.

The final downloaded-record check was run with `"$PY" -u check_delivery.py >delivery.log 2>&1`. The [loop workflow](loops/reproduction.md) gives the full list of loop commands. As with the rest of this record, the individual stages ran and the combined shell replay was syntax-checked. I did not run the combined wrapper as another all-stage execution.

[The first delivery pass](delivery_first.log) inferred a mixed dtype for the loop-only field on other assays. I explicitly declared that field nullable Boolean in the final check and reverified the panel numerators and denominators. All 60,000 resolution reassignments passed their summary checks. `sha256sum -c SHA256SUMS` verifies the files in this folder. The temporary C++ cache, native checkpoints and replay test directories under `work/scratch/audit_contacts` are disposable. The permanent counts, tested tables, code, hashes and logs are in the downloaded folder.
