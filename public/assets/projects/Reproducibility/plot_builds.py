"""Chart: same code, same P = 1, different builds. Usage: python3 plot_builds.py builds_divergence.csv outdir"""
import sys, os, csv
_here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [_here]
from svgchart import *

src, out = sys.argv[1], sys.argv[2]
set_out(out)
rows = list(csv.DictReader(open(src)))
# "no FMA" (-ffp-contract=off) and "generic x86-64 -O2" are bit-for-bit identical: one curve
curves = [("out_D_nofma", "no FMA (also generic x86-64 -O2: identical)", SER[1]),
          ("out_B_fastmath", "-ffast-math", SER[2])]
c = Chart(820, 440, "Difference from the default build (relative L2 norm of the vorticity, 1 process)", 0, 80, 1e-17, 3, R=40, T=92, ylog=True)
c.axes([0, 10, 20, 30, 40, 50, 60, 70, 80], [1e-16, 1e-12, 1e-8, 1e-4, 1], "time", "relative difference (log)", fy=LOGF)
for key, lab, col in curves:
    d = [(float(r["t"]), float(r[key])) for r in rows if float(r["t"]) > 0 and float(r[key]) > 0]
    c.line([x for x, _ in d], [max(y, 1e-17) for _, y in d], col, w=1.8)
lx = c.X(0)
for key, lab, col in curves:
    c.label(lx, 48, lab, col); lx += 30 + 7.4 * len(lab)
save("builds_divergence.svg", 820, 440, [c])
print("ok")
