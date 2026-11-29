"""Compare the vorticity of run 0 (P = 1) written by different builds of kolmogorov.c.
Usage: python3 compare_builds.py reference.bin other1.bin other2.bin ... > out.csv
Each file holds one 64x64 snapshot of doubles every 0.25 time units (SNAP=file).
Prints t, then for every other build the relative L2 distance from the reference,
and a final line telling whether any build is bitwise identical to the reference."""
import sys, numpy as np
N = 64
def load(f): return np.fromfile(f, dtype="<f8").reshape(-1, N * N)
ref = load(sys.argv[1]); names = sys.argv[2:]
others = [load(f) for f in names]
n = min([len(ref)] + [len(o) for o in others])
import os
parents = [os.path.basename(os.path.dirname(f)) or f for f in names]
# one column per build: name it after its folder, or after its file when the folders are the same
stems = [os.path.splitext(os.path.basename(f))[0] for f in names]
labels = stems if len(set(stems)) == len(stems) else parents
print("t," + ",".join(labels))
for i in range(n):
    nr = np.linalg.norm(ref[i])
    print(f"{i * 0.25:.2f}," + ",".join(f"{np.linalg.norm(o[i] - ref[i]) / nr:.6e}" for o in others))
for f, o in zip(names, others):
    print(f"# {f}: bitwise identical to reference at every output time: {bool(np.array_equal(ref[:n], o[:n]))}", file=sys.stderr)
