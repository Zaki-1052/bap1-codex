<!-- research/memory/pi_notes.md -->
# PI notes: Cole Ferguson's answers to the Opus questions

Relayed by Zara in the primary Claude Code conversation at about 19:25 UTC, December 19, 2026. Zara introduced the first block as "what cole said in answer to your slack"; the 9:36 and 9:39 AM (Pacific, = 17:36 and 17:39 UTC) messages carry Cole Ferguson's name. Text verbatim, as pasted. The questions were the Opus Slack messages of 10:53 and 12:51 UTC ([opus_instructions.md](opus_instructions.md); [OPUS_HANDOFF.md](../OPUS_HANDOFF.md)).

> the ring1b from 260810 are good (3 control-mutant pairs) and can be used, ignore all the other ring1b data.
>
> Interesting about the normalization. i am not surprised that the e. coli reads are variable. they probably were not spiked in, but i could check. I do believe the same enzyme lot was used for all of them. For 1j and 1m they are derived from all the same 6 replicates of H2AK119ub CUT&RUN data using the method outlined in parmar et a. 2025. H2AK119ubLateCtrl3 is a cre positive, bap1 intact control.
>
> Attached some IgG negative control bigwigs. [IgGnegCtrl1.bw, IgGnegCtrl2.bw; placed by Zara in `repos/new/igv/`]
>
> [9:23 AM] normalzation is an incredibly thorny issue
>
> Cole Ferguson [9:36 AM] we did count the number of cells before inputting them into the CUT&RUN reaction. but unfortunately the neuronal nuclei lyse during the course of the experiment, so there is some sample loss, which is inevitably uneven across samples. you spike in the e. coli DNA at the very end of the experiment, so it does not compensate for sample loss. I was able to convince my claude that this made it okay to do the normalization the way we do. And the differential analysis with diffbind does not use spike-in normalization. there is a better way to do it which we will adopt soon in which you quantify the DNA remaining at the end of the experiment and calibrate the spike in based upon that, but that is definitely not what is in the manufacturer's protocol.
>
> [9:39 AM] might be interesting to present these issues to astra and ask it to come up with a better approach to data-driven normalization of CUT&RUN experiment.

Zara's note with it: "might be a good idea to save these as a memory doc somewhere as a PI note and to integrate the normalization/finding a better approach into a stretch goal, though as always your choice!"

## How Opus uses these notes

| Point | Use | Tension with data |
|---|---|---|
| RING1B: use only the three 260810 pairs; ignore the 260430 pair | Restate RING1B results on the 260810 pairs, with the 260430 pair as a sensitivity | None. An apparent conflict reported to Zara at about 19:35 UTC was an error: duplicate reads made the genomic test look decisive. Deduplicated, it cannot determine the RING1B genotypes; withdrawn at 19:58 ([settle_ctrl3](../reviews/opus_audit/settle_ctrl3/README.md)). |
| H2AK119ubLateCtrl3 is Cre-positive, Bap1-intact | Treat as an intact control | Its Bap1 core retention (0.51, exact 95% interval 0.28–0.85) was the lowest of about 30 control libraries tested; with that many tests, one such value is not enough to overrule the record. The "probably heterozygous" reading is withdrawn. The Cre marker agrees with Cre-positive. |
| Figure 1J and 1M: same 6 v 6 H2AK119ub replicates, method of Parmar et al. 2025 | Check that paper's normalization and quantitation method against the percentile-offset finding | Checked ([parmar_method](../reviews/opus_audit/parmar_method/README.md)): the method sums percentile-normalized tracks, so 1J/1M inherit the offset (inferred; notebook not on disk). On equal totals down calls and effect sizes halve; the sign is not identified by these data. |
| E. coli: probably not spiked; if spiked, added at the end; same enzyme lot | Confirms E. coli reads cannot calibrate per-nucleus amounts | None |
| Nuclei counted before the reaction, but neuronal nuclei lyse unevenly during it | Explains why spike-in added at the end cannot correct input; any per-nucleus scale needs the number of genomes remaining | None |
| Better approach planned: quantify DNA remaining at the end and calibrate the spike-in to it | Basis for the normalization stretch goal | None |
| DiffBind differential analysis does not use spike-in normalization | Consistent with the trace (library-size scale) | None |
| IgG negative-control bigwigs | Redo the O5 background-shape analysis with them | They are byte-identical to the 2023 tracks already used in O5; both are Bap1-intact and female, probably young CDH1-colony libraries ([igg_new](../reviews/opus_audit/igg_new/README.md)). They give background shape, not amount. |

Stretch goal adopted (Opus's choice, as Zara offered): develop and evaluate a data-driven normalization approach for these CUT&RUN data, stating which per-nucleus assumption each method makes and how the IgG controls, cross-mark comparisons and Cole's proposed DNA-quantified spike-in could test it. Plan in [reviews/opus_audit/README.md](../reviews/opus_audit/README.md).
