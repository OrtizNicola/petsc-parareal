import re
import sys

import numpy as np


def read_petsc_vec(path):
    with open(path, "rb") as fp:
        header = np.fromfile(fp, dtype=">i4", count=2)
        return np.fromfile(fp, dtype=">f8", count=header[1])


petsc_log, braid_log, petsc_sol, braid_sol, ref_sol = sys.argv[1:6]

rp = [float(x) for x in re.findall(r"residual norm (\S+)", open(petsc_log).read())]
rb = [float(x) for x in re.findall(r"\|\| r_\d+ \|\| = (\S+),", open(braid_log).read())]

print(f"{'it':>3} {'PETSc':>14} {'XBraid':>14} {'rel diff':>10}")
for k, (a, b) in enumerate(zip(rp, rb)):
    d = abs(a - b) / max(abs(b), 1e-300)
    print(f"{k:>3} {a:14.6e} {b:14.6e} {d:10.1e}")
if len(rp) != len(rb):
    print(f"Different number of iterations: PETSc {len(rp)}, XBraid {len(rb)}")

up = read_petsc_vec(petsc_sol)
ub = np.fromfile(braid_sol, dtype=np.float64)
ur = read_petsc_vec(ref_sol)
print()
print(f"|PETSc  - serial| / |serial| = {np.linalg.norm(up - ur) / np.linalg.norm(ur):.2e}")
print(f"|XBraid - serial| / |serial| = {np.linalg.norm(ub - ur) / np.linalg.norm(ur):.2e}")
print(f"|PETSc  - XBraid| / |serial| = {np.linalg.norm(up - ub) / np.linalg.norm(ur):.2e}")
