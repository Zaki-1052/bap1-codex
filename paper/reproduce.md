<!-- paper/reproduce.md -->
# Reproducing the Hi-C figure review

[Forwardable note](Hi-C-review.pdf) · [What to change](README.md) · [Per-cell data](comparisons.tsv) · [Workbook](Hi-C-comparisons.xlsx) · [Peak convention](../memory/fullpeaks.md).

## Verify the data from the downloaded directory

Use an output copy if writing tables or documents. From the parent of `research`, use the [research environment](../REPRODUCE.md). The two R commands below also run from a download with GenomicRanges, GenomeInfoDb, rtracklayer and regioneR installed. Use R 4.4.2 and regioneR 1.38.0 to compare the exact diagnostic draws.

~~~bash
source research/code/activate.sh
cd "$RESEARCH"
"$PY" -B paper/geometry.py
"$PY" -B paper/fullpeaks.py
"$PY" -B paper/check_full.py
"$PY" -B reviews/paper_supplement/verify.py
"$PY" -B paper/comparisons.py
env -u R_LIBS_SITE -u R_LIBS_USER conda run --prefix /home/ubuntu/miniconda3/envs/R_env Rscript --vanilla paper/check.R paper/sources
env -u R_LIBS_SITE -u R_LIBS_USER conda run --prefix /home/ubuntu/miniconda3/envs/R_env Rscript --vanilla paper/order.R paper/sources
~~~

The [five peak definitions](geometry.py) use the four workbook extracts, the extra DiffBind rows in [membership differences](evidence/membership_differences.tsv) and [target coordinates](evidence/paper_targets.parquet). The [uncapped comparison](fullpeaks.py) uses the [pre-mask labels](fullpeaks/inputs.parquet), [P13 bins](fullpeaks/early_bins.parquet) and [adult loop refits](../reviews/audit_contacts/loops/adult_refits.tsv.gz). [BEDTools validation](check_full.py) checks every exported BED label and independently recomputes masked memberships, overlaps and all 120 full-width comparisons, using BEDTools 2.31.1 in the private mariner environment. [Log](../logs/paper_checked_full.log). The [workbook builder](comparisons.py) reads the adult and early study summaries, checks the tables against the numbers quoted in the note and reads every generated data cell back. [Log](../logs/paper_comparisons_aligned.log). An [earlier merge](../logs/paper_comparisons.log) stopped on the differing name of the reference count.

The [small R diagnostic](check.R) reads only the BED files in [sources](sources/). It uses numerical chromosome order. It reconstructs the membership discrepancy, demonstrates where the unmodified library places the test intervals and computes the legal-placement expectations and conditional distribution. [Output](../logs/paper_spot_check.log). The [order test](order.R) also extracts only the historical BED importer from the archived R source. It reproduces both sets of draws. [Output](../logs/paper_order.log). The first simulation is a small diagnostic, not an attempt to reproduce all 10,000 randomizations. The [independent analytic checks](../reviews/paper_null_critique/README.md) use the full saved matrices.

## Return to the identified laboratory files

The [pre-rename manifest](sources/manifest.tsv) and [post-rename manifest](revision/manifest.tsv) record both input identities. Scientific data and code are distinguished from plot revisions. In the time between collection and delivery the paper directory was reorganized. `hic/cool/diffhic/diffhic_troubleshoot` became `hic/cool/edger_differential/loops_edger`. The table prefix changed from `diffhic_3x3_loops_` to `edger_3x3_loops_`. The older overlap run ID `261026_loops_diffhic3x3` is unchanged. The overlap CSVs, SVGs and the four loop tables are byte-identical across the relevant checks. The newer Methods document has the same enrichment text and Table Sx. The 4G CSV differs from the first corrected export by at most 4.45 × 10⁻¹⁶ in these numeric fields. All directions, coordinates and numbers of contributing peaks are identical.

Starting from the workspace root in a research output copy, run the following. The laboratory paths are read-only.

~~~bash
source research/code/activate.sh
P=/data2/rs_256/hic/cool/paper
mkdir -p "$WORK/scratch/paper_supplement"
"$PY" -B research/paper/record.py --save "$WORK/scratch/paper/recent"
"$PY" -B research/paper/live.py
"$PY" -B research/paper/read_sources.py
"$PY" -B research/paper/geometry.py --prepare
TMPDIR="$WORK/scratch/paper_supplement" "$PY" -B research/reviews/paper_supplement/extract.py "$P"
"$PY" -B research/paper/fullpeaks.py --prepare
"$PY" -B research/paper/check_full.py
"$PY" -B research/paper/comparisons.py
~~~

* [Source capture](record.py) used revision `9740d66` before the rename. The current program uses the renamed paths. [Original log](../logs/paper_versions_source.log) · [Second capture](../logs/paper_repeat_source.log). Use a new destination after substantive changes. The two headline plot input hashes are pinned intentionally to compare this version.
* [Staging replay](live.py) compares the post-rename sources against the captured files and checks 4G. It executes only explicitly identified, inspected copies of the two adult generators and supplementary S1 stage in temporary scratch. [Current scripts](revision/) · [Comparison](evidence/live_sources.tsv) · [Regenerated tables](evidence/restaged.tsv) · [Execution](../logs/paper_live_staging.log). The first check of the Word excerpt stopped on a final newline in the text export. [Diagnostic](../logs/paper_live.log). The second pass removed that newline and matched every table row. Staging replays a join to the saved null results. It cannot demonstrate that the underlying null is appropriate.
* [Adult workbook import](read_sources.py) reads the dated [source identities](evidence/workbook_inputs.tsv). The four workbook extracts are retained. [Adult extraction](../logs/paper_workbooks.log) · [Geometry audit](../logs/paper_geometry_widths.log) · [Full-width joint test](../logs/paper_fullpeaks.log). The P12 caches are generated by [the supplementary extractor](../reviews/paper_supplement/extract.py). Workbook and lab BED identities are checked in [the complete list](fullpeaks/bed_sources.tsv).
* For old workflow scripts in a **separate output copy** of this research directory, run `patch --batch --fuzz=0 -p1 < paper/current_paths.patch` from the copy root. This [path patch](current_paths.patch) targets research scripts, never the shared tree. It keeps the old overlap IDs and accepts the separately checked 4G CSV digest. [Generator](paths.py) · [Scratch replay](check_paths.sh). I ran `bash research/paper/check_paths.sh` from the original workspace root. The [first test](../logs/paper_new_paths.log) omitted a historical direction manifest in the temporary copy. The [repaired test](../logs/paper_paths_verified.log) recovered both structural input tables, all 26 path checks, the nuclear region comparisons, 4G and the edgeR fits at both ages with zero changed calls. This is not a complete replay of all past stages.
* [Version review](../reviews/paper_versions/README.md) · [Historical label and spatial tests](../reviews/audit_contacts/reproduce.md) · [S1 study](../reviews/paper_supplement/README.md) · [Statistical alternatives](../reviews/paper_null_critique/README.md). The S1 historical failure and patch tests require the earlier [stage source](sources/stage_s1_data.py.txt). The live script already has the repair. Use the current staging check above. For a new S1 statistical replay with those scripts unchanged, call `replay.R`, `extract.py`, `recount.py` and `verify.py` as in [the original driver](../reviews/paper_supplement/run.sh), skipping the historical failure fixture and patch. Original hashes describe that run only.

## Rebuild the document

The [Word and PDF renderer](render.py) reads [the same source note](Hi-C-review.md). The private [document dependencies](../environments/paper.sh) were installed separately under work. [Versions](../logs/paper_word_env.log). From the workspace root, after activation, use `PYTHONPATH="$WORK/environments/paper-docs" "$PY" -B research/paper/render.py`. I inspected both final PDF pages. The [program](../logs/paper_note_final.log) checked both PDF pages' text against the source and verified all 47 Word paragraphs and table cells after saving. Word pagination can vary with local fonts. The PDF fixes the two-page layout. Preceding render logs record developmental versions of the wording.
