<!-- investigations/direction/external_check/README.md -->
# Optional CpG strand check on Expanse

**Question.** Does a weaker difference between DNA strands in the four pilot animals recur in the eight deep adult EM-seq pools? The requested material is a small set of CG calls at defined positions. No CH data or new sequencing is needed.

This directory contains a Python standard-library script and a 211,420-site mm10 target panel. The source files stay on Expanse. The script reads eight CpG files, writes one new archive and needs no network or package installation. It makes one pass through each file in sequence. Allow 1 GB of RAM and use an allocated compute shell for the full scan.

## To run

Copy this directory to a writable location on Expanse. From that copy, in an environment with Python 3.8 or later, run

~~~bash
python3 -B extract.py --list
python3 -B extract.py
~~~

The first command checks the target and eight library names. The expected input folder is `/expanse/lustre/projects/csd940/zalibhai/emseq/em-seq_output/methylDackelExtracts`. If the files are elsewhere, pass `--source /path/to/methylDackelExtracts` to both commands. The names use the eight established prefixes and end in `_CpG.methylKit.gz` or the uncompressed equivalent.

If it works, only **cg_strands.zip** is useful on EC2, for example under `/data2/codex/repos/new/`. The packed values total 20.3 MB before compression. If the control check fails after saving the file, preserve the archive and error so I can check the difference. If the input format differs, a short description of the error is enough. There is no need to move whole source files.

## Contents of the archive

For each target C, the script keeps its row on the reference strand and the next base on the opposite strand. Each entry is the submitted coverage and C percentage in hundredths of a percent. Missing strands have zero coverage. No methylation percentages are substituted for missing measurements. The program also compares each library's pUC19 coverage and percentages with those in the small exports Zara provided earlier. A checksum, counts of sites in each direction and the source name and size are included. The archive contains a manifest and one binary array per pool.

The source is read-only. A temporary file ending in `.part` remains if extraction is interrupted. The script refuses to overwrite a result or that temporary file. Use `--out another_name.zip` if a new path is needed.

For audit in the main project, the sampling code is `investigations/direction/select_targets.py` and the test is `investigations/direction/test_export.py`. The test uses synthetic genomic rows and the eight supplied pUC19 tables. I cannot verify the full genomic filenames or contents from EC2.
