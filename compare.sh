#!/bin/bash
# Usage: ./compare.sh <np> [ex54 options]
# Runs the serial fine solution, the PETSc Parareal solver, and the XBraid solver, then compares them.
set -eo pipefail
NP=${1:-4}
shift || true
OPTS="$@"
MPIEXEC=${MPIEXEC:-mpiexec}

# Remove outputs of previous runs so a failed run can't be compared against stale files
rm -f ref_sol.bin petsc_sol.bin xbraid_sol.bin petsc.log xbraid.log

# serial fine solution
M=$(echo "$OPTS" | sed -nE 's/.*-m ([0-9]+).*/\1/p')
M=${M:-10}
REF_OPTS=$(echo "$OPTS" | sed -E 's/-m [0-9]+//')
$MPIEXEC -n 1 ./ex54 $REF_OPTS -m $((NP * M)) -sol_view binary:ref_sol.bin > /dev/null

# both implementations
$MPIEXEC -n $NP ./ex54 $OPTS -sol_view binary:petsc_sol.bin | tee petsc.log
$MPIEXEC -n $NP ./xbraid_heat -nc $NP $OPTS | tee xbraid.log
echo
${PYTHON:-python3} compare.py petsc.log xbraid.log petsc_sol.bin xbraid_sol.bin ref_sol.bin
