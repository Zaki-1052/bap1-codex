#!/usr/bin/env bash
# investigations/polycomb/code/product_control.sh
# Public vendor demonstration. It may not correspond to the lab lot.
set -euo pipefail
u=https://www.activemotif.com/images/product_details/61101_4.jpg
file="$PCWORK/downloads/literature/AM61101_dot.jpg"
echo "$u"
curl --silent --show-error --fail --location --retry 3 "$u" -o "$file"
sha256sum "$file"
file "$file"
