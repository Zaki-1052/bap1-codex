#!/bin/bash
# research/reviews/opus_audit/snp_blocks/code/download_vcfs.sh
# Download Mouse Genomes Project REL-1505 (GRCm38) strain-specific SNP VCFs for candidate donor strains,
# verify md5 against the published .md5 files. Public reference data only.
# v2: the EBI server drops TLS connections mid-transfer; resume (-C -) in a loop until md5 matches, 2 at a time.
set -uo pipefail
OUT=/data2/codex/work/scratch/opus_audit/snp_blocks/vcf
BASE=https://ftp.ebi.ac.uk/pub/databases/mousegenomes/REL-1505-SNPs_Indels/strain_specific_vcfs
STRAINS="${STRAINS:-129S1_SvImJ 129P2_OlaHsd 129S5SvEvBrd C57BL_6NJ C57BL_10J FVB_NJ BALB_cJ DBA_2J CBA_J C3H_HeJ A_J AKR_J NOD_ShiLtJ}"
cd $OUT
fetch() {
  s=$1; f=$s.mgp.v5.snps.dbSNP142.vcf.gz
  for t in $(seq 1 60); do
    [ -s $f.md5 ] || curl --fail -sS --connect-timeout 30 -o $f.md5 $BASE/$f.md5 || { sleep 10; continue; }
    want=$(awk '{print $1}' $f.md5)
    if [ -s $f ] && [ "$(md5sum $f | awk '{print $1}')" = "$want" ]; then
      echo "$(date -u +%FT%TZ) $f OK $want $(stat -c %s $f) attempts=$t"; return 0; fi
    curl --fail -sS --connect-timeout 30 --speed-time 60 --speed-limit 1000 -C - -o $f $BASE/$f
    rc=$?
    # 33 = range not satisfiable (complete or corrupt); restart from zero if md5 fails after a full file
    if [ $rc -eq 33 ] || { [ $rc -eq 0 ] && [ "$(md5sum $f | awk '{print $1}')" != "$want" ]; }; then
      echo "$(date -u +%FT%TZ) $f rc=$rc md5 mismatch after transfer; restarting from zero"; : > $f; fi
    sleep 5
  done
  echo "$(date -u +%FT%TZ) $f FAILED after 60 attempts"; return 1
}
export -f fetch; export BASE
echo "$(date -u +%FT%TZ) start df: $(df -h /data2/codex | tail -1)"
printf "%s\n" $STRAINS | xargs -P 2 -I{} bash -c 'fetch {}'
echo "$(date -u +%FT%TZ) done df: $(df -h /data2/codex | tail -1)"
