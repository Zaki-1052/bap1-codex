<!-- investigations/evoc_strands/README.md -->
# Can the existing evoC data separate the two strands?

**The archived quant exports merge each CpG into a single frequency. The source format can preserve the separate strand measurements.** A cross-chemistry test could identify whether 5mCG, 5hmCG or both account for the adult [EM-seq result](../em_strands/plan.md), and whether that difference is already present at P12. [Predictions before receipt](predictions.md). At this checkpoint the local tests are complete on real controls and a vendor example. No genomic Bap1 strand estimates from evoC are claimed yet.

[Folder for Expanse](extract/README.md) · [Python extractor](extract/evoc_panel.py) · [Coordinates](extract/sites.tsv.gz) · [Checks expected from the previous analysis](extract/spec.json).

## What the source supports

1. The adult and P12 quant exports on EC2 show a single one-based C position with strand `.`. The instrument does not require the original genomic strands to have equal methylation. The [current modality documentation](https://software-docs.biomodal.com/projects/modality/en/latest/cli_tools.html) describes combining strand counts by default and explicitly describes retaining separate measurements. This documents a current product. I tested the stored arrays directly to check the data convention. I did not assume a newer command-line option was present in the previous installation.
2. The v1.5 lab control archive and bundled genomic example are both zipped Zarr v2 groups. Under `arrays` there is a sample vector, one value each for contig, strand and position per observation, and count arrays with dimensions positions by samples. Both stores have coordinate basis 0. In the lab control, all 346 pUC19 positions for each of eight samples agree with the [independently counted BAM tags](../assay_qc/README.md). In the genomic example the test selection contains 29,956 CpGs and recovers each of five counts on both strands for four samples. The E14 example filename says chromosome 19 but its own contig field is 1. The test uses that field. This example is never used for a biological comparison. [Test log](../../logs/evoc_panel_test.log).
3. I found only the control and example stores locally under the relevant synced and mounted directories. The previous exported count manifests point to the two Expanse locations in [spec.json](extract/spec.json). The extractor opens each file in read-only mode, checks the CG context and sample IDs, visits blocks and preserves only the original 211,420 positions, both strands and five counts. The [preparation](prepare.py) fixes a separate checksum for each sample of the merged counts at all target positions before this measurement. There is an exact integer reconciliation opportunity. Missing sites, duplicate strand records and unsuccessful extraction must be distinguished from a covered but unmodified cytosine.
4. The original and synthesized copy used in [duet evoC](https://biomodal.com/products/duet-evoc/) for base resolution do not supply a joint observation of both natural genomic strands. Comparing frequency estimates at two consecutive positions cannot identify which calls belong to one original genomic duplex.

## Reproduction on EC2

Install in a separate environment. The test uses the NumPy, Zarr and numcodecs versions recorded in the lab's modality environment file under `repos/mariner_hi-c/envs/modality.yml`. The local Python is 3.12.16, the original was 3.11.14. [Dependency list](../../environments/evoc-strand-packages.txt) · [Installation](../../logs/strand_zarr_install.log) · [Panel generation](../../logs/evoc_panel_inputs.log).

~~~bash
source research/code/activate.sh
d="$RESEARCH/investigations/evoc_strands"
"$PY" -m venv "$WORK/environments/evoc_strands"
z="$WORK/environments/evoc_strands/bin/python"
"$z" -m pip install -r "$RESEARCH/environments/evoc-strand-packages.txt"
"$PY" "$d/prepare.py"
"$z" "$d/check.py"
~~~

[The test](check.py) needs the [common count grids](../acquisition/reproduce.md), previously supplied [adult and P12 exports](../counts/versions.md), [pUC19 measurement](../assay_qc/puc19_cg.tsv.gz), the [EM-seq site panel](../direction/external_check/sites.tsv.gz) and the lab control and example archives named in the code. The final test uses an artificial split of the already known merged counts to check the whole export code. It includes alternate sample order, reversed rows, odd blocks that straddle dyad boundaries and both coordinate origins. It has no scientific meaning beyond this software test. The fixtures stay in temporary private scratch.
