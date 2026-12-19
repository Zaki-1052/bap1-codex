# research/reviews/opus_audit/align_filters/verify/code/libsize_from_harness.py
# AF-6 verifier: DiffBind's own library sizes (reads) at mapQCth 15 and 0 from the real-DiffBind harness logs
# -> per-library fraction of reads failing MAPQ>=15, pooled by genotype, and the shift in the
# mutant/control library-size ratio (log2) caused by dropping the MAPQ filter.
import re, sys, math
def libs(path):
    for line in open(path):
        if "library sizes:" in line:
            return dict((k, int(v)) for k, v in re.findall(r"(\w+)=(\d+)", line.split("library sizes:")[1]))
    raise SystemExit("no library sizes in " + path)
q15, q0 = libs(sys.argv[1]), libs(sys.argv[2])
for k in q15:
    print(f"{k}\tq0={q0[k]}\tq15={q15[k]}\tfail_q15={1 - q15[k] / q0[k]:.4%}")
g = lambda d, p: sum(v for k, v in d.items() if k.startswith(p))
for p in ("ctrl", "mut"):
    print(f"pooled {p}: fail {1 - g(q15, p) / g(q0, p):.4%}; mean of libraries {sum(1 - q15[k]/q0[k] for k in q15 if k.startswith(p)) / 4:.4%}")
shift = math.log2((g(q0, 'mut') / g(q0, 'ctrl')) / (g(q15, 'mut') / g(q15, 'ctrl')))
print(f"log2 shift of mut/ctrl mean library size, Q0 vs Q15: {shift:+.4f}")
