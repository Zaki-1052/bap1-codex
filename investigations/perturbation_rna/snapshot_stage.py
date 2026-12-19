#!/usr/bin/env python
# research/investigations/perturbation_rna/snapshot_stage.py
"""Preserve stage summaries before later completed libraries supersede them."""
from pathlib import Path
import argparse
import hashlib
import json
import shutil

OUT = Path(__file__).resolve().parent / "results"
PATTERNS = ("full_*.tsv*", "raw_fans_*.tsv*", "public_candidate*.tsv",
            "published_fingerprint*.tsv*", "orientation.tsv", "public_alignment_qc.tsv",
            "public_contrast_membership.tsv", "body_count_qc.tsv", "raw_trap_*.tsv*",
            "trap_normal_background_fingerprints.tsv", "nominal_pair_*.tsv", "provisional_etv1_*.tsv*",
            "provisional_exact_intronic_*.tsv*", "provisional_nominal_block_agreement.tsv", "control_panel_*.tsv*",
            "published_fingerprint_summary*_pre_slc.tsv", "public_contrast_membership_pre_slc.tsv",
            "gradient_control_*.tsv", "raw_*_robust_*.tsv", "core_pooled_normal_*.tsv",
            "core_library_scores.tsv", "core_leaveone_library_*.tsv", "eomes_core_*.tsv",
            "continuous_chromatin_*_raw.tsv*")


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def capture(label, required):
    sources = sorted({path for pattern in PATTERNS for path in OUT.glob(pattern) if path.is_file()})
    assert required.keys() <= {path.name for path in sources}
    for name, checksum in required.items():
        assert digest(OUT / name) == checksum, f"Changed required result before snapshot: {name}"
    destination = OUT / "stages" / label
    destination.mkdir(parents=True, exist_ok=True)
    manifest = {}
    for source in sources:
        target = destination / source.name
        shutil.copy2(source, target)
        checksum = digest(target)
        assert checksum == digest(source)
        manifest[source.name] = checksum
    pending = destination / "sha256.partial"
    pending.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    pending.replace(destination / "sha256.json")
    return str(destination.relative_to(OUT))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("label", choices=["fans_provisional", "fans_confirmed", "TRAP_KD", "TRAP_CD1", "TRAP_background"])
    args = parser.parse_args()
    marker = OUT / f"{args.label}_analysis_complete.json"
    data = json.loads(marker.read_text())
    required = data["result_sha256"] | {
        "public_contrast_membership.tsv": data["membership_sha256"]}
    data["snapshot"] = capture(args.label, required)
    pending = marker.with_suffix(".partial")
    pending.write_text(json.dumps(data, indent=2) + "\n")
    pending.replace(marker)


if __name__ == "__main__":
    main()
