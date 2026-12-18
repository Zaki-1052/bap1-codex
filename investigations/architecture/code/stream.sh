# investigations/architecture/code/stream.sh
set -euo pipefail
source research/investigations/architecture/code/start.sh
gcc --version
gcc -Wall -O3 -shared -fPIC "$A/code/parse.c" -o "$T/parse.so"
"$PY" -u "$A/code/stream.py"
