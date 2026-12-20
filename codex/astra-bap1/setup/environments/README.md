<!-- setup/environments/README.md -->
# Prepare a private mariner_env

The [local YAML](mariner_env.yml) records an older laptop copy of the
SDSC export. It pins R 4.4.2, contains the original Expanse prefix and
omits mariner. Keep this reference separate from the live capture.
Never point an EC2 installation at the prefix in that YAML.

## 1. Export from Expanse

From the Mac, stage only the preparation scripts in a dedicated directory.

```bash
/opt/homebrew/bin/rsync -rvi --ignore-existing /Users/zakiralibhai/early-modality/astra-bap1/setup/environments/ expanse:astra-mariner/
```

Use an existing interactive HPC allocation. Confirm the actual environment
and available storage before creating a large archive. These commands
use a fresh bundle under the home directory. If home quota is insufficient,
agree on a project scratch destination before capture.

```bash
cd "$HOME/astra-mariner"
set -o pipefail
conda activate mariner_env
conda env list
df -h .
```

Use the same R startup environment as the original pipeline. Review the
active prefix and the source R library paths after capture.

```bash
bash mariner.bash capture bundle 2>&1 | tee capture.txt
```

Capture writes the full Conda YAML, explicit package list, pip inventory,
R library and package tables, active runtime dependency locations,
session information, platform, glibc and checksums. It also archives
active R packages that resolve outside the Conda prefix. Inspect the
external list for site libraries and links before transfer. The test
loads imports from aggregate.R, extract_counts.R and edgeR.R and the
Python packages used by the HPC environment. It does no pipeline analysis.

Run the packing stage separately with conda-pack available on PATH.
Use [conda-pack](https://conda.github.io/conda-pack/) from a dedicated
tools environment if installation is needed. The source environment
should stay unchanged. Preserve any error about stale package caches,
modified files or editable installs. Do not ignore missing files.

```bash
bash mariner.bash pack bundle 2>&1 | tee pack.txt
```

Keep both representations. SHA256SUMS covers the capture, including any
external R archive. PACKSUM covers the Conda archive. A failed pack
does not invalidate a completed inventory. Do not distribute an
incomplete pack as a working environment.

## 2. Relay through the Mac

Check storage first. Keep the large bundle outside the preparation tree,
the input repositories and the research download. Use a new destination
for each export. The capture and pack logs are alongside the bundle.

```bash
/opt/homebrew/bin/rsync -rtiv --partial --exclude='scratch/' expanse:astra-mariner/ /Users/zakiralibhai/astra-mariner-transfer/ 2>&1 | tee /Users/zakiralibhai/early-modality/astra-bap1/setup/verification/mariner-download.txt
```

After the workspace directories exist on EC2, transfer from the Mac.

```bash
/opt/homebrew/bin/rsync -rtiv --partial /Users/zakiralibhai/astra-mariner-transfer/ ec2:/data2/codex/work/mariner-transfer/ 2>&1 | tee /Users/zakiralibhai/early-modality/astra-bap1/setup/verification/mariner-upload.txt
```

## 3. Install on EC2

In Bash, use the staged scripts from the setup directory. Verify the
platform and glibc outputs before treating a binary transfer as compatible.
Allow space for both archive and unpacked prefix and the 40–50 GB reserve.

```bash
cd /data2/codex
set -o pipefail
df -h /data2
cat work/mariner-transfer/bundle/platform.txt work/mariner-transfer/bundle/glibc.txt
uname -sm
getconf GNU_LIBC_VERSION
```

First install the packed copy at its final prefix. Run each command
separately. The install refuses an existing prefix. Retain failed
attempts for review. Do not relocate a prefix after conda-unpack.

```bash
bash setup/environments/mariner.bash unpack work/mariner-transfer/bundle /data2/codex/work/environments/mariner_env 2>&1 | tee -a research/logs/mariner-unpack.txt
```

```bash
bash setup/environments/mariner.bash verify work/mariner-transfer/bundle /data2/codex/work/environments/mariner_env packed 2>&1 | tee -a research/logs/mariner-verify.txt
```

### Optional YAML reconstruction

Use the installed packed copy for this investigation. Reserve the following
commands for a specific need to rebuild in a separate prefix.
Reconstruction may need packages installed manually inside the
source prefix. Consult R-packages.tsv and R-active.tsv before adding
a missing version. Preserve the output of the first attempt.

```bash
bash setup/environments/mariner.bash rebuild work/mariner-transfer/bundle /data2/codex/work/environments/mariner_rebuilt 2>&1 | tee -a research/logs/mariner-rebuild.txt
```

```bash
bash setup/environments/mariner.bash verify work/mariner-transfer/bundle /data2/codex/work/environments/mariner_rebuilt rebuilt 2>&1 | tee -a research/logs/mariner-rebuilt-verify.txt
```

Reports live under research/environments. For a rerun after a reviewed
change, pass a new report label. Verify successful R imports, source
versions, private library resolution, Python module versions and pip check.
An archive can retain HPC-specific binary dependencies or absolute paths.
Successful imports do not prove numerical parity or preserve an untracked
patch. Check representative pipeline outputs separately during authorized
research. See the [Conda export documentation](https://docs.conda.io/projects/conda/en/stable/commands/env/export.html).

## 4. Use the installed prefix

Use the same private R library for later runs. For example, check the
selected mariner package from the packed installation.

```bash
conda run --prefix /data2/codex/work/environments/mariner_env env R_LIBS_USER=/data2/codex/work/environments/mariner_env/astra-R R_LIBS_SITE=/data2/codex/work/environments/mariner_env/lib/R/library R_LIBS= Rscript --vanilla -e 'print(find.package("mariner")); print(packageVersion("mariner"))'
```

See [WORKSPACE.md section 7](../../WORKSPACE.md#7-software-and-analytical-environments)
for the accepted prefix, R version differences and Python checks to run as needed.
