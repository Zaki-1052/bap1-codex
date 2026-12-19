<!-- investigations/evoc_strands/extract/README.md -->
# Small evoC strand extraction on Expanse

**Question.** Is the newly confirmed EM-seq strand difference already present at P12? Does it come from 5mCG, 5hmCG or both? The ordinary quant export added the two strands. This script reads them separately for the same 211,420 CpGs as the EM-seq check.

Copy this directory to Expanse. Run in an allocated shell in a fresh writable directory, using the lab's existing `modality` environment (Zarr 2.x and NumPy). The second command reads the existing P12 and adult CG stores one block at a time and writes a single new panel. No other contexts or data files are needed. Allow about 2 GB of RAM.

~~~bash
conda activate modality
python -B evoc_panel.py --list
python -B evoc_panel.py
~~~

If successful, only `evoc_strands.zip` is useful back under `/data2/codex/repos/new/`. The software prints the output size, hash and the matching check for each library. The total counts occupy about 68 MB before compression. The script makes no network connections or changes to the original files.

The original paths are in `spec.json`, from both previous exports under `biomodal/evoC-run/output/`. To supply updated paths, pass `--adult /path/to/adult.zarrz` and/or `--early /path/to/P12.zarrz` to both commands. If only one is available, use `--stage adult` or `--stage P12`. To repeat use a fresh path with `--out another_name.zip`. Earlier or interrupted outputs will not be overwritten.

The script checks both DNA strands, all 16 sample identifiers and the exact count totals after adding the two strands at every target. If the final check reports a mismatch after saving, please keep the archive so I can trace the difference. There is no need to transfer an entire Zarr or BAM file.

The manifest describes a binary array per pool in site, strand (+ then −), field order. Positions in the panel are one-based reference Cs. It uses the coordinate basis and strand fields in the source. Each entry contains `num_mc`, `num_hmc`, `num_modc`, `num_c` and `num_total` as little-endian unsigned integers. Depth zero remains zero. Total modified can include untyped modified calls.
