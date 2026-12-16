static char help[] = "Parareal for the 1D heat equation u_t = u_xx on (0,1) with u = 0 on the boundary.\n\
Each MPI process owns one coarse time interval. The fine and coarse propagators\n\
are TS objects that use the options prefixes -fine_ and -coarse_.\n\
Options:\n\
  -n <n>          number of interior grid points\n\
  -tf <tf>        final time\n\
  -m <m>          fine steps per coarse interval\n\
  -max_it <it>    maximum number of Parareal iterations\n\
  -tol <tol>      tolerance for the residual norm\n\
  -sol_view       view the solution at the final time\n\n";

/*
  Parareal iteration for the value U_j at the start of interval j:

    U_{j+1}^{k+1} = G(U_j^{k+1}) + F(U_j^k) - G(U_j^k)

  F is the fine propagator (m steps of size dt) and G is the coarse propagator (one step of size m*dt).
  The residual is sqrt(sum_j |F(U_j^k) - U_{j+1}^k|^2). This is the residual reported by XBraid
  with two levels, F-relaxation, and coarsening factor m.
*/

#include <petscts.h>

/* Second difference matrix for u_xx */
static PetscErrorCode CreateLaplacian(PetscInt n, Mat *A)
{
  PetscReal h = 1.0 / (n + 1);

  PetscFunctionBeginUser;
  PetscCall(MatCreateSeqAIJ(PETSC_COMM_SELF, n, n, 3, NULL, A));
  for (PetscInt i = 0; i < n; i++) {
    PetscInt    col[3] = {i - 1, i, i + 1};
    PetscScalar v[3]   = {1.0 / (h * h), -2.0 / (h * h), 1.0 / (h * h)};

    if (i == 0) PetscCall(MatSetValues(*A, 1, &i, 2, col + 1, v + 1, INSERT_VALUES));
    else if (i == n - 1) PetscCall(MatSetValues(*A, 1, &i, 2, col, v, INSERT_VALUES));
    else PetscCall(MatSetValues(*A, 1, &i, 3, col, v, INSERT_VALUES));
  }
  PetscCall(MatAssemblyBegin(*A, MAT_FINAL_ASSEMBLY));
  PetscCall(MatAssemblyEnd(*A, MAT_FINAL_ASSEMBLY));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Backward Euler for u_t = A u, solved with LU by default */
static PetscErrorCode CreatePropagator(Mat A, PetscReal dt, const char prefix[], TS *ts)
{
  Mat  J;
  SNES snes;
  KSP  ksp;
  PC   pc;

  PetscFunctionBeginUser;
  PetscCall(MatDuplicate(A, MAT_COPY_VALUES, &J));
  PetscCall(TSCreate(PETSC_COMM_SELF, ts));
  PetscCall(TSSetOptionsPrefix(*ts, prefix));
  PetscCall(TSSetProblemType(*ts, TS_LINEAR));
  PetscCall(TSSetType(*ts, TSBEULER));
  PetscCall(TSSetRHSFunction(*ts, NULL, TSComputeRHSFunctionLinear, NULL));
  PetscCall(TSSetRHSJacobian(*ts, J, J, TSComputeRHSJacobianConstant, NULL));
  PetscCall(TSSetTimeStep(*ts, dt));
  PetscCall(TSSetExactFinalTime(*ts, TS_EXACTFINALTIME_MATCHSTEP));
  PetscCall(TSGetSNES(*ts, &snes));
  PetscCall(SNESGetKSP(snes, &ksp));
  PetscCall(KSPSetType(ksp, KSPPREONLY));
  PetscCall(KSPGetPC(ksp, &pc));
  PetscCall(PCSetType(pc, PCLU));
  PetscCall(TSSetFromOptions(*ts));
  PetscCall(MatDestroy(&J));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Integrate x from t0 to t1 */
static PetscErrorCode Propagate(TS ts, PetscReal dt, PetscReal t0, PetscReal t1, Vec x)
{
  PetscFunctionBeginUser;
  PetscCall(TSSetTime(ts, t0));
  PetscCall(TSSetStepNumber(ts, 0));
  PetscCall(TSSetTimeStep(ts, dt));
  PetscCall(TSSetMaxTime(ts, t1));
  PetscCall(TSSolve(ts, x));
  PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode SendVec(Vec x, PetscMPIInt dest)
{
  const PetscScalar *a;
  PetscInt           n;
  PetscMPIInt        cnt;

  PetscFunctionBeginUser;
  PetscCall(VecGetLocalSize(x, &n));
  PetscCall(PetscMPIIntCast(n, &cnt));
  PetscCall(VecGetArrayRead(x, &a));
  PetscCallMPI(MPI_Send(a, cnt, MPIU_SCALAR, dest, 0, PETSC_COMM_WORLD));
  PetscCall(VecRestoreArrayRead(x, &a));
  PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode RecvVec(Vec x, PetscMPIInt src)
{
  PetscScalar *a;
  PetscInt     n;
  PetscMPIInt  cnt;

  PetscFunctionBeginUser;
  PetscCall(VecGetLocalSize(x, &n));
  PetscCall(PetscMPIIntCast(n, &cnt));
  PetscCall(VecGetArrayWrite(x, &a));
  PetscCallMPI(MPI_Recv(a, cnt, MPIU_SCALAR, src, 0, PETSC_COMM_WORLD, MPI_STATUS_IGNORE));
  PetscCall(VecRestoreArrayWrite(x, &a));
  PetscFunctionReturn(PETSC_SUCCESS);
}

int main(int argc, char **argv)
{
  TS          fine, coarse;
  Mat         A;
  Vec         u, unext, f, g, gold;
  PetscMPIInt rank, size;
  PetscInt    n = 99, m = 10, maxit = 20, it;
  PetscReal   tf = 0.1, tol = 1e-10, H, t0, t1, res = PETSC_MAX_REAL;

  PetscFunctionBeginUser;
  PetscCall(PetscInitialize(&argc, &argv, NULL, help));
  PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD, &rank));
  PetscCallMPI(MPI_Comm_size(PETSC_COMM_WORLD, &size));
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-n", &n, NULL));
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-m", &m, NULL));
  PetscCall(PetscOptionsGetInt(NULL, NULL, "-max_it", &maxit, NULL));
  PetscCall(PetscOptionsGetReal(NULL, NULL, "-tf", &tf, NULL));
  PetscCall(PetscOptionsGetReal(NULL, NULL, "-tol", &tol, NULL));

  /* This process owns the interval [t0, t1] */
  H  = tf / size;
  t0 = rank * H;
  t1 = (rank + 1) * H;

  PetscCall(CreateLaplacian(n, &A));
  PetscCall(CreatePropagator(A, H / m, "fine_", &fine));
  PetscCall(CreatePropagator(A, H, "coarse_", &coarse));
  PetscCall(MatCreateVecs(A, &u, NULL));
  PetscCall(VecDuplicate(u, &unext));
  PetscCall(VecDuplicate(u, &f));
  PetscCall(VecDuplicate(u, &g));
  PetscCall(VecDuplicate(u, &gold));

  /* Initial condition u(x,0) = x(1-x) */
  if (rank == 0) {
    PetscScalar *a;

    PetscCall(VecGetArrayWrite(u, &a));
    for (PetscInt i = 0; i < n; i++) {
      PetscReal x = (i + 1.0) / (n + 1);

      a[i] = x * (1.0 - x);
    }
    PetscCall(VecRestoreArrayWrite(u, &a));
  }

  /* Initial guess from one sequential coarse sweep */
  if (rank > 0) PetscCall(RecvVec(u, rank - 1));
  PetscCall(VecCopy(u, gold));
  PetscCall(Propagate(coarse, H, t0, t1, gold));
  PetscCall(VecCopy(gold, unext));
  if (rank < size - 1) PetscCall(SendVec(unext, rank + 1));

  for (it = 0; it < maxit; it++) {
    /* Fine propagation, in parallel */
    PetscCall(VecCopy(u, f));
    PetscCall(Propagate(fine, H / m, t0, t1, f));

    PetscCall(VecWAXPY(g, -1.0, unext, f));
    PetscCall(VecNorm(g, NORM_2, &res));
    res = res * res;
    PetscCallMPI(MPIU_Allreduce(MPI_IN_PLACE, &res, 1, MPIU_REAL, MPIU_SUM, PETSC_COMM_WORLD));
    res = PetscSqrtReal(res);
    PetscCall(PetscPrintf(PETSC_COMM_WORLD, "Parareal iteration %" PetscInt_FMT " residual norm %g\n", it, (double)res));

    /* Coarse correction, sequential */
    if (rank > 0) PetscCall(RecvVec(u, rank - 1));
    PetscCall(VecCopy(u, g));
    PetscCall(Propagate(coarse, H, t0, t1, g));
    PetscCall(VecWAXPY(unext, -1.0, gold, f));
    PetscCall(VecAXPY(unext, 1.0, g));
    PetscCall(VecCopy(g, gold));
    if (rank < size - 1) PetscCall(SendVec(unext, rank + 1));
    if (res < tol) break;
  }
  PetscCall(PetscPrintf(PETSC_COMM_WORLD, "Parareal %s, %" PetscInt_FMT " iterations\n", res < tol ? "converged" : "did not converge", PetscMin(it + 1, maxit)));

  /* Move the solution at the final time to rank 0 */
  if (size > 1 && rank == size - 1) PetscCall(SendVec(unext, 0));
  if (size > 1 && rank == 0) PetscCall(RecvVec(unext, size - 1));
  if (rank == 0) PetscCall(VecViewFromOptions(unext, NULL, "-sol_view"));

  PetscCall(TSDestroy(&fine));
  PetscCall(TSDestroy(&coarse));
  PetscCall(MatDestroy(&A));
  PetscCall(VecDestroy(&u));
  PetscCall(VecDestroy(&unext));
  PetscCall(VecDestroy(&f));
  PetscCall(VecDestroy(&g));
  PetscCall(VecDestroy(&gold));
  PetscCall(PetscFinalize());
  return 0;
}