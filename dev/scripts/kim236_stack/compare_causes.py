"""KIM-236: diff two directories causes.jl wrote (old stack, new stack), value by value.

    python3 compare_causes.py <old_dir> <new_dir>
"""
import sys, os
import numpy as np

def load(path):
    with open(path, "rb") as f:
        nd = int(np.frombuffer(f.read(8), np.int64)[0])
        dims = np.frombuffer(f.read(8 * nd), np.int64)
        data = np.frombuffer(f.read(), np.float64)
    return data.reshape(tuple(dims[::-1])).transpose()  # Julia is column-major

old, new = sys.argv[1:3]
for name in sorted(os.listdir(old)):
    if not name.endswith(".bin") or not os.path.exists(os.path.join(new, name)):
        continue
    a, b = load(os.path.join(old, name)), load(os.path.join(new, name))
    if a.shape != b.shape:
        n = min(a.size, b.size)
        fa, fb = a.ravel(order="F")[:n], b.ravel(order="F")[:n]
        d = np.nonzero(fa != fb)[0]
        print(f"{name}: shape {a.shape} vs {b.shape}; first differing of the common "
              f"{n} at {d[0] if len(d) else '-'}")
        continue
    diff = a != b
    nd = int(diff.sum())
    if nd == 0:
        print(f"{name}: shape {a.shape}, identical")
        continue
    rel = np.abs(a - b) / np.maximum(np.abs(a), np.finfo(float).tiny)
    first = np.argwhere(diff.ravel(order="F"))[0][0]
    print(f"{name}: shape {a.shape}, differ {nd}/{a.size}, max|d| {np.abs(a-b).max():.3e}, "
          f"max rel {rel.max():.3e}, median rel of differing {np.median(rel[diff]):.3e}, "
          f"first differing (column-major) {first}: old {a.ravel(order='F')[first]!r} "
          f"new {b.ravel(order='F')[first]!r}")
