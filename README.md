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
