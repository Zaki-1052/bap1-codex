#!/usr/bin/env bash
# investigations/polycomb/code/fly_probe.sh
set -euo pipefail
for base in 'https://hgdownload.cse.ucsc.edu/goldenPath/dm6/bigZips' 'https://hgdownload.soe.ucsc.edu/goldenPath/dm6/bigZips' 'https://s3.amazonaws.com/ucsc-genome-data/dm6/bigZips' 'https://ucsc-genome-data.s3.amazonaws.com/dm6/bigZips' 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/215/ GCF_000001215.4_Release_6_plus_ISO1_MT'; do
  base="${base/ /}"
  if [[ "$base" == *ncbi* ]]; then path='md5checksums.txt'; else path='md5sum.txt'; fi
  echo "$base/$path"
  if curl --silent --show-error --fail --location --connect-timeout 10 --max-time 30 "$base/$path" | grep -E 'dm6.fa.gz|genomic.fna.gz' | head -3; then
    echo 'available'
  else echo 'absent or unsupported';fi
done
