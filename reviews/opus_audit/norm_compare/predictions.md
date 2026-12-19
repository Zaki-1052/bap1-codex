# Predictions recorded before any method's ESC or adult outcome was inspected

Written 2026-12-19 19:52 UTC. At this time I had seen: the ESC class-share table and calibrated values in
`investigations/ub_composition/esc_control/README.md`, the adult depth-scale class effects and the lab
offset (−0.276) from Opus O1, and the lab-rule p99 values printed by `lab_percentile.py` (ESC p99 = 3 or 4
fragments in every library; adult 12–34). I had not seen any method's genotype offset S for any system.

Reasoning. Every method below rescales whole libraries, so for each method S is the offset added to every
class's share effect. Methods that anchor on a region set X and assume it unchanged return
S ≈ −(share effect of X). In the ESC benchmark the share effects run from −0.48 (domains) to +0.77
(active) while the calibrated global change is +1.43 and +1.72. So any method that anchors on a fixed
region set cannot reach the calibrated value: the most it can return is about +0.48 (anchoring on
domains, the class that rises least in calibrated terms).

| Method | Expected ESC S (pair 1, pair 2) | Expected to recover +1.4 to +1.7? |
|---|---|---|
| M1 depth | 0 | no |
| M2b lab rule on fragments | degenerate: p99 = 3 in all four libraries, so S = log2(N_KO/N_WT) ≈ +0.06 | no |
| M3 TMM on consensus peaks | between −0.3 and +0.3 (peak log ratios mix domains −0.48, ub_other −0.25, active +0.77) | no |
| M4a TMM all 10 kb bins, M5 median of ratios | ≈ 0 (bins are mostly quiet, quiet share −0.05/0.00) | no |
| M4b TMM peak-free bins, M6 far-unmarked | +0.05 to +0.16 (deep quiet share −0.16/−0.05) | no |
| M9a control-stable high-signal bins | near +0.3 to +0.45 (domain-like bins) | no |
| M9b genotype-stable bins | ≈ median ratio, near 0 | no |
| M7 ChIPseqSpikeInFree | uncertain; ESC depth (1 fragment = 0.69 CPM per kb) may make turning points degenerate | possibly, but I expect not |
| M8 background bound with input shape | near 0: the KO quiet share relative to input is flat, so the low tail of share/input should barely move | no |

Adult expectations: composition methods spread between the lab scale (−0.28) and the far-quiet anchor
(about +0.29, from O1's −0.29 quiet share beyond 500 kb); M8 with IgG shape behaves like M6 because the
IgG tracks are close to territory-shaped.

Consequence if these hold: no retrospective method validated by the ESC benchmark, and the adult scale
stays unidentified. A method would be recommendable only if it recovered the ESC calibrated change at
ESC depth and at a cerebellar-like depth.
