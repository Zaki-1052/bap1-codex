# setup/environments/mariner.bash
# Run with Bash from the directory that should hold the export or import.
set -eo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
stage=${1:?Expected capture, pack, unpack, rebuild or verify}
bundle=${2:?Supply the bundle directory}
prefix=${3:-}
case "$stage" in
  capture)
    : "${CONDA_PREFIX:?Activate mariner_env on SDSC first}"
    [[ ${CONDA_PREFIX##*/} == mariner_env ]] || { echo "Expected active mariner_env" >&2; exit 1; }
    mkdir "$bundle"
    bundle=$(cd "$bundle" && pwd)
    mkdir "$bundle/scratch"
    export TMPDIR="$bundle/scratch" PYTHONDONTWRITEBYTECODE=1
    printf '%s\n' "$CONDA_PREFIX" > "$bundle/source-prefix.txt"
    uname -sm > "$bundle/platform.txt"
    getconf GNU_LIBC_VERSION > "$bundle/glibc.txt"
    conda env export --prefix "$CONDA_PREFIX" > "$bundle/mariner_env.yml"
    conda list --prefix "$CONDA_PREFIX" --explicit > "$bundle/explicit.txt"
    "$CONDA_PREFIX/bin/python" -m pip freeze > "$bundle/pip.txt"
    "$CONDA_PREFIX/bin/Rscript" "$here/inventory.R" "$bundle"
    "$CONDA_PREFIX/bin/python" "$here/check_python.py" "$CONDA_PREFIX" > "$bundle/python-imports.txt"
    cd "$bundle"
    # Use absolute source directories for packages outside the packed prefix.
    tar_args=()
    while IFS=$'\t' read -r package version path external; do
      if [[ $external == TRUE ]]; then
        [[ ${path##*/} == "$package" ]] || { echo "Unexpected R package path: $path" >&2; exit 1; }
        tar_args+=(-C "${path%/*}" "$package")
      fi
    done < R-active.tsv
    archives=(mariner_env.yml)
    if (( ${#tar_args[@]} )); then
      tar -czf external-R.tar.gz "${tar_args[@]}"
      archives+=(external-R.tar.gz)
    fi
    sha256sum "${archives[@]}" *.tsv *.txt > SHA256SUMS
    echo "Capture completed in $bundle"
    ;;
  pack)
    cd "$bundle"
    sha256sum --check SHA256SUMS
    original=$(cat source-prefix.txt)
    [[ ! -e PACKSUM && ! -e mariner.tar.gz ]] ||
      { echo "Use a fresh bundle for each packing attempt" >&2; exit 1; }
    export TMPDIR="$PWD/scratch"
    conda pack -p "$original" -o mariner.tar.gz
    sha256sum mariner.tar.gz > PACKSUM
    echo "Pack completed in $PWD"
    ;;
  unpack|rebuild|verify)
    bundle=$(cd "$bundle" && pwd)
    root=/data2/codex
    [[ $prefix == "$root/work/environments/mariner_env" || $prefix == "$root/work/environments/mariner_rebuilt" ]] ||
      { echo "Expected a dedicated EC2 mariner prefix" >&2; exit 1; }
    [[ $(realpath -m "$prefix") == "$prefix" ]] || { echo "Unexpected prefix link" >&2; exit 1; }
    export TMPDIR="$root/work/scratch" CONDA_PKGS_DIRS="$root/work/cache/conda"
    export PIP_CACHE_DIR="$root/work/cache/pip" PYTHONNOUSERSITE=1
    export R_LIBS_USER="$prefix/astra-R" R_LIBS_SITE="$prefix/lib/R/library"
    unset R_LIBS
    export R_ENVIRON_USER=/dev/null R_PROFILE_USER=/dev/null
    cd "$bundle"
    [[ $(uname -sm) == "$(cat platform.txt)" ]] || { echo "Platform mismatch" >&2; exit 1; }
    cat glibc.txt
    getconf GNU_LIBC_VERSION
    if [[ $stage == verify ]]; then
      tag=${4:?Supply a new report name}
      [[ $tag =~ ^[a-zA-Z0-9_-]+$ ]] || { echo "Invalid report name" >&2; exit 1; }
      report="$root/research/environments/${prefix##*/}-$tag"
      mkdir "$report"
      cp *.tsv *.txt mariner_env.yml SHA256SUMS "$report/"
      if [[ -f PACKSUM ]]; then cp PACKSUM "$report/"; fi
      mkdir "$report/ec2"
      conda run --prefix "$prefix" "$prefix/bin/Rscript" --vanilla "$here/inventory.R" "$report/ec2" "$bundle"
      conda run --prefix "$prefix" "$prefix/bin/python" "$here/check_python.py" "$prefix" > "$report/ec2/python-imports.txt"
      diff -u python-imports.txt "$report/ec2/python-imports.txt"
      conda run --prefix "$prefix" python -m pip check
      conda env export --prefix "$prefix" > "$report/ec2/environment.yml"
      echo "Verified imports and R versions. Report: $report"
      exit 0
    fi
    [[ ! -e $prefix && ! -L $prefix ]] || { echo "Prefix already exists: $prefix" >&2; exit 1; }
    sha256sum --check SHA256SUMS
    if [[ $stage == unpack ]]; then
      sha256sum --check PACKSUM
      mkdir "$prefix"
      tar -xzf mariner.tar.gz -C "$prefix"
      "$prefix/bin/python" "$prefix/bin/conda-unpack"
    else
      conda env create --prefix "$prefix" --file "$bundle/mariner_env.yml"
    fi
    mkdir "$R_LIBS_USER"
    if [[ -f external-R.tar.gz ]]; then
      tar -xzf external-R.tar.gz -C "$R_LIBS_USER"
    fi
    echo "Prepared $prefix. Run verify separately."
    ;;
  *) echo "Unknown stage: $stage" >&2; exit 2 ;;
esac
