# research/reviews/opus_audit/diffbind_runs/code/svg_fingerprints.py
# Count plotted points in the DiffBind default plots (cairo SVG from R svg()).
#  volcano (ggplot2): each site is a filled path; pink #EC008C = FDR<=0.05,
#     indigo #2E008B = FDR>0.05. Each colour also draws one legend key (-1).
#     Down/up: x of point relative to log2FC=0, located as the x of the lowest
#     (largest SVG y) FDR>0.05 point.
#  MA (base graphics + smoothScatter): significant sites are pink points (no
#     legend); 100 indigo outlier points come from smoothScatter(nrpoints=100).
#     Up/down: y relative to the dodgerblue abline at log fold change 0.
#  PCA (lattice): one filled symbol per sample per colour plus one legend
#     rectangle per colour (-1). Colour order mut/ctrl is read from the PNG key.
import glob, os, re, sys, datetime as dt
import pandas as pd

PINK = "rgb(92.54902%, 0%, 54.901961%)"
INDIGO = "rgb(18.039216%, 0%, 54.509804%)"
DODGER = "rgb(11.764706%, 56.470588%, 100%)"

def log(m):
    print(f"[{dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%d %H:%M:%S')} UTC] {m}", flush=True)

path_re = re.compile(r'<path ([^>]*)/>')
def paths(svg):
    for m in path_re.finditer(svg):
        attrs = m.group(1)
        fill = re.search(r'fill="([^"]*)"', attrs)
        stroke = re.search(r' stroke="([^"]*)"', attrs)
        d = re.search(r' d="M ([-0-9.]+) ([-0-9.]+)', attrs)
        yield (fill.group(1) if fill else None, stroke.group(1) if stroke else None,
               (float(d.group(1)), float(d.group(2))) if d else None, attrs)

def volcano(svg):
    pts = [(f, xy) for f, s, xy, a in paths(svg) if f in (PINK, INDIGO) and xy and " C " in a]
    pink = [xy for f, xy in pts if f == PINK]; ind = [xy for f, xy in pts if f == INDIGO]
    # legend keys sit right of the panel: the right-most point of each colour
    pink_l = max(pink, key=lambda p: p[0]) if pink else None
    ind_l = max(ind, key=lambda p: p[0]) if ind else None
    pink_d = [p for p in pink if p is not pink_l]; ind_d = [p for p in ind if p is not ind_l]
    x0 = max(ind_d, key=lambda p: p[1])[0] if ind_d else None
    down = sum(1 for p in pink_d if x0 is not None and p[0] < x0)
    return dict(points_sig=len(pink_d), points_nonsig=len(ind_d), points_total=len(pink_d) + len(ind_d),
                sig_left_of_zero=down, sig_right_of_zero=len(pink_d) - down)

def ma(svg):
    pink = [xy for f, s, xy, a in paths(svg) if f == PINK and xy]
    ind = [xy for f, s, xy, a in paths(svg) if s == INDIGO and xy]
    y0 = None
    for f, s, xy, a in paths(svg):
        if s == DODGER and xy:
            y0 = xy[1]
    up = sum(1 for p in pink if y0 is not None and p[1] < y0)
    return dict(points_sig=len(pink), outlier_points=len(ind), sig_above_zero=up, sig_below_zero=len(pink) - up,
                zero_line_found=y0 is not None)

def pca(svg):
    pink = [xy for f, s, xy, a in paths(svg) if f == PINK and xy]
    ind = [xy for f, s, xy, a in paths(svg) if f == INDIGO and xy]
    return dict(pink_symbols_minus_key=max(0, len(pink) - 1), indigo_symbols_minus_key=max(0, len(ind) - 1),
                svg_bytes=len(svg))

DIRS = sys.argv[2:]
rows = []
for d in DIRS:
    for f in sorted(glob.glob(os.path.join(d, "*.svg"))):
        kind = "volcano" if "volcano" in f else "MA" if "_MA_" in f else "PCA" if "PCA" in f else None
        if kind is None:
            continue
        svg = open(f, errors="replace").read()
        if len(svg) < 1000:
            r = dict(empty_svg=True, svg_bytes=len(svg))
        else:
            r = {"volcano": volcano, "MA": ma, "PCA": pca}[kind](svg)
        r.update(run_dir=os.path.basename(d.rstrip("/")), plot=kind, file=f)
        rows.append(r); log(str({k: v for k, v in r.items() if k != "file"}))
pd.DataFrame(rows).to_csv(sys.argv[1], sep="\t", index=False)
log(f"wrote {sys.argv[1]}")
