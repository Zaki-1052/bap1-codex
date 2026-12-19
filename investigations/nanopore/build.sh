#!/usr/bin/env bash
# investigations/nanopore/build.sh
set -eo pipefail
source "$(dirname "$0")/activate.sh"
set -u
{
    set -x
    date -u
    g++ --version
    g++ -std=c++14 -O3 -Wall -Wextra -Wpedantic -o "$TMPDIR/decode" decode.cpp -lz
    sha256sum decode.cpp "$TMPDIR/decode"
} > "logs/${LOGNAME_NANO:-build}.log" 2>&1
