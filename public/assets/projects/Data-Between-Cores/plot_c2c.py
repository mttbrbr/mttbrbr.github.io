"""Heatmap of core-to-core latency, dark theme, no dependencies.
Usage: python3 plot_c2c.py c2c.csv c2c_latency.svg
Logical CPUs are reordered so that the two hyperthreads of a physical core sit together
(on the i7-1165G7: core k = logical CPUs k and k+4).
"""
import csv, sys

src, dst = sys.argv[1], sys.argv[2]
FG, MUTED, BG = "#e6e6e6", "#8a8f94", "#08090a"
FONT = 'font-family="ui-monospace, SFMono-Regular, Menlo, monospace" font-size="12"'

d = {(int(r["cpu_a"]), int(r["cpu_b"])): float(r["ns"]) for r in csv.DictReader(open(src))}
n = max(a for a, _ in d) + 1
half = n // 2
order = [c for k in range(half) for c in (k, k + half)]      # 0,4,1,5,2,6,3,7

lo, hi = 0.0, max(d.values())
def color(v):                                                  # dark -> orange, sequential
    t = (v - lo) / (hi - lo)
    a, b = (0x1c, 0x20, 0x24), (0xff, 0x7a, 0x1a)
    return "#" + "".join(f"{round(x + (y - x) * t):02x}" for x, y in zip(a, b))

C, L, T = 64, 120, 70
W, H = L + n * C + 40, T + n * C + 70
o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" {FONT}>',
     f'<rect width="{W}" height="{H}" fill="{BG}"/>',
     f'<text x="20" y="26" fill="{FG}" font-size="14">One-way latency of a cache line between two logical CPUs (ns)</text>']
for i, a in enumerate(order):
    lab = f"core {a % half} · cpu {a}"
    o.append(f'<text x="{L-8}" y="{T+i*C+C/2+4}" fill="{MUTED}" text-anchor="end">{lab}</text>')
    o.append(f'<text x="{L+i*C+C/2}" y="{T-10}" fill="{MUTED}" text-anchor="middle">cpu {a}</text>')
    for j, b in enumerate(order):
        x, y = L + j * C, T + i * C
        if a == b:
            o.append(f'<rect x="{x}" y="{y}" width="{C-2}" height="{C-2}" fill="{BG}" stroke="#23272b"/>')
            continue
        v = d[(a, b)]
        o.append(f'<rect x="{x}" y="{y}" width="{C-2}" height="{C-2}" fill="{color(v)}"/>')
        tc = BG if v > 0.55 * hi else FG
        o.append(f'<text x="{x+C/2-1}" y="{y+C/2+4}" fill="{tc}" text-anchor="middle">{v:.0f}</text>')
for k in range(half):                                          # outline the physical cores
    o.append(f'<rect x="{L+2*k*C-1}" y="{T+2*k*C-1}" width="{2*C}" height="{2*C}" fill="none" stroke="{FG}" stroke-width="1.5"/>')
o.append(f'<text x="20" y="{H-24}" fill="{MUTED}">framed squares: the two hyperthreads of one physical core (shared L1/L2)</text>')
o.append("</svg>")
open(dst, "w").write("\n".join(o))
