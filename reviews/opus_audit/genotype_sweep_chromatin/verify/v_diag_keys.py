# research/reviews/opus_audit/genotype_sweep_chromatin/verify/v_diag_keys.py
"""Diagnose why the verifier's RING1B collapsed counts exceed the auditor's: count Bap1
flank-A + core fragments under alternative filters and duplicate keys.
Usage: python v_diag_keys.py name=path [...]"""
import sys
import pysam

LO, HI = 31243400, 31267400


def main():
    for arg in sys.argv[1:]:
        name, path = arg.split("=", 1)
        bam = pysam.AlignmentFile(path)
        r1 = [r for r in bam.fetch("chr14", LO - 2500, HI + 2500)
              if r.is_read1 and not (r.flag & 0x904) and r.mapping_quality >= 30]
        stats = {}
        def mid_ok(st, tl):
            m = st + tl // 2
            return LO <= m < HI
        # auditor-like: proper pair, mate MQ>=30 when tag present
        a = [r for r in r1 if r.is_proper_pair and r.next_reference_id == r.reference_id
             and (not r.has_tag("MQ") or r.get_tag("MQ") >= 30) and 0 < abs(r.template_length) <= 2000]
        a = [r for r in a if mid_ok(min(r.reference_start, r.next_reference_start), abs(r.template_length))]
        stats["aud_raw"] = len(a)
        stats["aud_key_start_tlen"] = len({(min(r.reference_start, r.next_reference_start), abs(r.template_length)) for r in a})
        stats["key_start_tlen_strand"] = len({(min(r.reference_start, r.next_reference_start), abs(r.template_length), r.is_reverse) for r in a})
        stats["n_not_proper"] = sum(1 for r in r1 if not r.is_proper_pair)
        stats["has_MQ_tag"] = sum(1 for r in r1 if r.has_tag("MQ"))
        stats["n_r1"] = len(r1)
        # how many read1 have TLEN==0 or mate on other chrom
        stats["tlen0"] = sum(1 for r in r1 if r.template_length == 0)
        print(name, stats, flush=True)


if __name__ == "__main__":
    main()
