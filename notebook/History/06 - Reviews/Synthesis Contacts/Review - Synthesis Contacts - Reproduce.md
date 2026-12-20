<!-- reviews/synthesis_contacts/reproduce.md -->
# Reproducing the contact comparison

## Check the downloadable record

From this directory, [a portable check](code/verify_portable.py) uses only the Python standard library. This reconstructs the primary log ratios from chromosome-block totals, recomputes six adult estimates for short loops and checks the within-library ratios across chromatin groups. [Verified run](logs/portable.log).

```bash
python3 -I code/verify_portable.py
```

The [biological account](README.md), [decisions before testing](design.md), [all primary and sensitivity estimates](results/contrasts.tsv), [sample-level results](results/by_library.tsv), [class definitions and common mask](data/grid.tsv.gz), [library checks](checks/), [lab version check](versions.md), [frozen inputs](data/lab/) and [figure source](code/figure.py) can be reviewed without EC2.

The [offline version checker](code/versions.py) uses archived laboratory extracts with the Phase 1 [full-width tables](../../paper/fullpeaks/) and [candidate graph](../audit_contacts/loops/). The implementation reads `--snapshot` only when asked to verify the live tree. That option checks input identities and stores the source files. For a new version use a separate copy and an empty input cache in that copy. The archived scripts with `.source.*.txt` suffixes are lab source records, not commands to execute.

## Rerun on the research host or in a relocated copy

Use an independent copy of the project. Outputs are relative to the scripts’ own directory. From the workspace root, source [the project environment](../../code/activate.sh), then run the stages below. The [wrapper](execute.bash) records the command, hashes, output and exit and refuses to reuse a log name. The variables `WORK`, `RESEARCH` and `REPOS` follow that environment. The live version checker accepts `LAB_2`. For a fresh recalculation on a new machine, keep original track locations or update `path` in a copy of the [track inventory](../../results/core/individual_tracks.tsv) to point at the same BigWigs. [Python package versions](logs/readout.log) and [Cooler check environment](logs/verify_count.log) describe the two interpreters. All calculations are deterministic. Sampling ten original BigWig values per track uses seed 45532. Synthetic tests use seed 137137.

```bash
source research/code/activate.sh
cd "$RESEARCH/reviews/synthesis_contacts"
bash execute.bash replay_lab "$PY" -u code/versions.py
bash execute.bash replay_toy "$PY" -u code/pair_model.py
bash execute.bash replay_grid "$PY" -u code/anchors.py
bash execute.bash replay_all "$PY" -u code/measure.py
bash execute.bash replay_contrasts "$PY" -u code/contrasts.py
bash execute.bash replay_loops "$PY" -u code/short_loops.py
bash execute.bash replay_differences "$PY" -u code/paired_questions.py
bash execute.bash replay_excess "$PY" -u code/excess.py
bash execute.bash replay_marks "$PY" -u code/mark_comparison.py
bash execute.bash replay_held "$PY" -u code/held_mark.py
bash execute.bash replay_readout "$PY" -u code/readout.py
bash execute.bash replay_figure "$PY" -u code/figure.py
bash execute.bash replay_verifier conda run --prefix /home/ubuntu/miniconda3/envs/cooler python -I -u code/independent.py
bash execute.bash replay_portable "$PY" -I code/verify_portable.py
```

The main measurements were originally run with [adult control M1](logs/adult_M1.log) followed by three separate serial invocations using [this Bash driver](code/batches.bash) and [these outcomes](logs/batches.log). The serial `measure.py` above includes all 12. The original [grid](logs/anchors_joint.log), [adult](logs/adult_sets.log), [P13 control](logs/early_ctrl.log), [P13 mutant](logs/early_mut.log), [contrasts](logs/contrasts.log), [short-loop](logs/short_loops.log), [direct differences](logs/direct.log), [alternative excess](logs/excess.log), [marks](logs/marks.log), [held dates](logs/held_marks.log), [figures](logs/figure.log) and [verification](logs/verify_count.log) logs preserve order by UTC timestamp. The PNG was visually inspected after revision. The first figure and final figure use the same data. The final caption clarifies the lack of a differential cutoff and the rank definition.

## Dependencies for individual stages

* Original coordinates use [mm10 core preparation](../../code/core/README.md). [Map and track hashes](checks/map_sources.tsv) and [histone inputs](checks/mark_sources.tsv) identify the specific files. To regenerate the grid use `work/retained/signal/*.h5` created by [bin_tracks.py](../../code/core/bin_tracks.py), the GENCODE gene record, the two original BED masks and the reference index. Original BigWig identifiers for selection are in [chromatin.tsv](checks/chromatin.tsv).
* For `measure.py` alone use the distributed grid, support and hash table with the 12 matching `work/retained/nuclear/lab25/*.cool` maps. The [Phase 1 preparation](../../investigations/nuclear/reproduction.md) describes regenerating these with hictk 2.2.0 from the [original 5 kb library sources](../../investigations/contacts/results/map_files.tsv). A fresh hictk build records new creation times in HDF5. If generated anew, first verify the content and update the [lab25 source table](../../investigations/nuclear/results/lab25.tsv) in the reproduction copy before running `anchors.py`. The distributed input digests are specific to the retained physical files.
* For short candidates and the independent verifier, the archived [5 kb upper diagonals](../../investigations/contacts/code/raw_maps.py) are in `work/retained/contacts/maps/*_chr*.npy`. Their original sources are the same 12 libraries. [Current paper input snapshots](checks/loop_sources.tsv) allow replay of the loop selection. The original command added `--snapshot` to `short_loops.py`. Omit that flag for a replay with the frozen version.
* `contrasts.py`, `paired_questions.py`, `excess.py`, `readout.py`, `figure.py` and `verify_portable.py` can each run from the supplied outputs of preceding stages. No original contact matrices or BigWigs are required for these summaries. For `versions.py` run without `--snapshot` to use only the downloadable record. See [source list](checks/lab_sources.tsv) and [replay](logs/lab_replay.log).
* For chromatin checks use `mark_comparison.py` with the per-library HDF5 tracks, the [date crosswalk](../../investigations/ub_composition/results/p99_other_marks.tsv) and the [core](../../results/core/) PC1 tables. The same raw sources are reused for `held_mark.py`.
* The independent verifier used Cooler 0.10.4 in a read-only lab environment via `conda run`. The alternative private mariner interpreter could not import its h5py because the system glibc lacks GLIBC_2.28. No library was changed. As in the [Opus verifier](../opus_audit/astra_trans/code/verify_cooler.py), the script substitutes a thread lock for the process semaphore created by Cooler at import. This is for a single-process read only.

## Failed attempts and revisions

1. The [first lab version check](logs/versions.log) attempted relative error where both input and recomputed p-values underflowed. [The corrected checker](code/versions.py) verifies that identical rows underflow and reports relative error only on the others. The [first source](checks/versions_underflow.source.py.txt) is retained. The [successful original snapshot](logs/versions_corrected.log) ended at 02:05:49 UTC, exit 0. Its first wrapper sent successful exits to the terminal instead of appending them to the file. The [replay](logs/lab_replay.log) records exit 0 in full.
2. [The first geometry pass](logs/anchors.log) ended at 02:07:19 UTC with exit 0, using the [original code](checks/anchors_original.source.py.txt). The [final grid](logs/anchors_joint.log) adds the common-opportunity 224-bin subset before any contact extraction.
3. [A toy model](logs/pair_model.log) missed its strict tolerance after 500 updates. I increased the iteration cap to 5,000 without loosening tolerance. The [tests passed](logs/pair_model_revised.log). No real fit required more than 99 updates. [Initial model](checks/short_iterations.source.py.txt).
4. [The first parallel launcher](logs/all_other_libraries.log) could not create multiprocess semaphores on a read-only filesystem. I ran three standard serial processes with distinct outputs instead. [Outcomes](logs/batches.log). No change to the numerical method.
5. The [earlier wrapper](checks/execute_initial.source.bash.txt) and [first figure code](checks/first_figure.source.py.txt) are retained. A solver tolerance, an input identity or an interval bound was never inferred from the process exit code.
