# offline.sh
set -eux
export TMPDIR="$PWD/scratch"
mkdir wheel-source wheels
cp -R /data2/codex/work/cache/conda/packaging-26.4-pyhc364b38_0/site-packages/{packaging,packaging-26.4.dist-info} wheel-source/
/data2/codex/work/environments/astra/bin/python -B -m wheel pack wheel-source -d wheels
sha256sum wheels/*.whl
venv/bin/python -m pip --version
venv/bin/python -m pip --disable-pip-version-check install --no-index --find-links=wheels packaging==26.4
venv/bin/python -I - <<'PY'
import sys, packaging
from pathlib import Path
from packaging.version import Version
print(sys.executable, packaging.__version__, packaging.__file__)
assert Path(packaging.__file__).resolve().is_relative_to(Path('venv').resolve())
assert packaging.__version__ == '26.4'
assert Version("1.10") > Version("1.9")
print("Version comparison passed")
PY
