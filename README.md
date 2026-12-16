# Parareal with PETSc

This is a PETSc implementation of the Parareal algorithm that solves the 1D heat equation and that will hopefully be a PETSc example. I use backward Euler as my coarse and fine propagator but this could easily be changed by changing the `TS` object from Petsc.
To verify the implementation I also implemented the same problem using XBraid, using two levels and an F-relaxation (this is equivalente to Parareal and should give the same results).

The code can be run by following these line commands:

```
mpiexec -n 4 ./ex54
mpiexec -n 8 ./ex54 -m 20 -tf 1 -fine_ts_monitor
./compare.sh 16 -n 199 -m 8 -tf 0.5
```

`compare.sh` also runs `ex54` on one interval to get the serial solution.

## Results on Shaheen III

`./compare.sh 64 -n 999 -m 20 -tf 0.5` (64 coarse intervals, 1280 fine backward Euler steps, 999 grid points). Raw output in [`results/shaheen_np64.txt`](results/shaheen_np64.txt).

PETSc and XBraid give the same residual at every iteration; both converge to `tol = 1e-10` in 15 iterations:

![Convergence of PETSc Parareal vs XBraid](figures/convergence.png)

Both final solutions agree with the serial fine solve to well within the tolerance. PETSc ends closer to the serial solution, likely because `ex54` applies one more coarse correction after the last residual check:

![Final solution difference vs serial](figures/final_error.png)

The figures are generated with `python3 plot_results.py results/shaheen_np64.txt figures` (needs `matplotlib`).
