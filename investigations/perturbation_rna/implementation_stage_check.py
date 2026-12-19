#!/usr/bin/env python
# research/investigations/perturbation_rna/implementation_stage_check.py
"""Exercise the fitting and gradient interfaces on a deliberately incomplete smoke-test subset."""
import os
from pathlib import Path
import subprocess
import sys

import pandas as pd

import assemble_body
import assemble_counts
import body_gradients
import full_effects
import full_enrichment
import raw_gradient_bap1_compare

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "results"
CHECK = Path(os.environ["WORK"]) / "scratch/perturbation_rna/implementation_stage_check"
OUT = CHECK / "results"
CONTROLS = ["SRR39685817", "SRR39685816"]
PERTURBED = ["SRR39685811", "SRR39685810"]


def link(source, target):
    if not target.exists():
        target.symlink_to(source, target_is_directory=source.is_dir())
    assert target.resolve() == source.resolve()


def run_module(module, args=()):
    module.OUT = OUT
    sys.argv = [str(module.__file__), *args]
    module.main()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    print("Implementation smoke test only. No valid scientific contrast is produced.", flush=True)
    for name in ("sample_manifest.tsv", "published_transcript_crosswalk.tsv.gz",
                 "coverage_gene_annotation.tsv.gz", "published_gene_sets_verified.tsv"):
        link(SOURCE / name, OUT / name)
    for label in ("star", "body_counts"):
        (OUT / label).mkdir(exist_ok=True)
        for accession in CONTROLS + PERTURBED:
            path = SOURCE / label / accession
            assert (path / "complete.json").is_file()
            link(path, OUT / label / accession)
    membership = pd.DataFrame({"contrast": "etv1_provisional",
                               "condition": ["control"] * 2 + ["perturbed"] * 2,
                               "run_accession": CONTROLS + PERTURBED})
    membership.to_csv(OUT / "public_contrast_membership.tsv", sep="\t", index=False)
    run_module(assemble_body)
    run_module(assemble_counts)
    for measure in ("exon", "body", "introns"):
        subprocess.run(["/home/ubuntu/miniconda3/bin/conda", "run", "--no-capture-output",
                        "--prefix", os.environ["MARINER"], "Rscript", str(HERE / "fit_public.R"),
                        str(CHECK), "all", measure], check=True)
        run_module(full_effects, ("--measure", measure))
        run_module(full_enrichment, ("--measure", measure))
    run_module(body_gradients, ("--variant", "sense"))
    run_module(body_gradients, ("--variant", "noclip"))
    run_module(raw_gradient_bap1_compare)
    for name in ("full_exon_bap1_correlations.tsv", "full_body_bap1_correlations.tsv",
                 "full_introns_bap1_correlations.tsv", "raw_fans_gene_gradients.tsv.gz",
                 "raw_fans_bap1_gradient_correlations.tsv"):
        result = pd.read_table(OUT / name)
        assert len(result) > 0
        print(name, len(result), "rows", flush=True)
    print("Complete. Smoke-test outputs are isolated under", CHECK, flush=True)


if __name__ == "__main__":
    main()
