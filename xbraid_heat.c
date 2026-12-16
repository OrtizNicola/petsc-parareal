/*
  XBraid version of ex54.c, used to check the PETSc Parareal example.
  
  Two levels, F-relaxation, and coarsening factor m 

  Options: -n <n> -tf <tf> -nc <coarse intervals> -m <m> -max_it <it> -tol <tol> -skip <0|1>
*/

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "braid.h"

typedef struct _braid_App_struct {
  int    n;
  double tf;
} my_App;

typedef struct _braid_Vector_struct {
  double *v;
} my_Vector;

static my_Vector *NewVector(int n)
{
  my_Vector *u = malloc(sizeof(my_Vector));
  u->v         = malloc(n * sizeof(double));
  return u;
}

// Backward Euler step
int my_Step(braid_App app, braid_Vector ustop, braid_Vector fstop, braid_Vector u, braid_StepStatus status)
{
  int     n = app->n;
  double  tstart, tstop, h = 1.0 / (n + 1), dt, a, b;
  double *x = u->v, *c = malloc(n * sizeof(double));

  braid_StepStatusGetTstartTstop(status, &tstart, &tstop);
  dt = tstop - tstart;
  a  = -dt / (h * h);
  b  = 1.0 + 2.0 * dt / (h * h);

  c[0] = a / b;
  x[0] = x[0] / b;
  for (int i = 1; i < n; i++) {
    double d = b - a * c[i - 1];
    c[i]     = a / d;
    x[i]     = (x[i] - a * x[i - 1]) / d;
  }
  for (int i = n - 2; i >= 0; i--) x[i] -= c[i] * x[i + 1];
  free(c);
  return 0;
}

int my_Init(braid_App app, double t, braid_Vector *u_ptr)
{
  int        n = app->n;
  my_Vector *u = NewVector(n);

  for (int i = 0; i < n; i++) {
    double x = (i + 1.0) / (n + 1);
    u->v[i]  = (t == 0.0) ? x * (1.0 - x) : 0.0;
  }
  *u_ptr = u;
  return 0;
}

int my_Clone(braid_App app, braid_Vector u, braid_Vector *v_ptr)
{
  my_Vector *v = NewVector(app->n);
  memcpy(v->v, u->v, app->n * sizeof(double));
  *v_ptr = v;
  return 0;
}

int my_Free(braid_App app, braid_Vector u)
{
  free(u->v);
  free(u);
  return 0;
}

int my_Sum(braid_App app, double alpha, braid_Vector x, double beta, braid_Vector y)
{
  for (int i = 0; i < app->n; i++) y->v[i] = alpha * x->v[i] + beta * y->v[i];
  return 0;
}

int my_SpatialNorm(braid_App app, braid_Vector u, double *norm_ptr)
{
  double s = 0.0;
  for (int i = 0; i < app->n; i++) s += u->v[i] * u->v[i];
  *norm_ptr = sqrt(s);
  return 0;
}

/* Write the solution at the final time */
int my_Access(braid_App app, braid_Vector u, braid_AccessStatus astatus)
{
  double t;

  braid_AccessStatusGetT(astatus, &t);
  if (fabs(t - app->tf) < 1e-12) {
    FILE *fp = fopen("xbraid_sol.bin", "wb");
    fwrite(u->v, sizeof(double), app->n, fp);
    fclose(fp);
  }
  return 0;
}

int my_BufSize(braid_App app, int *size_ptr, braid_BufferStatus bstatus)
{
  *size_ptr = app->n * sizeof(double);
  return 0;
}

int my_BufPack(braid_App app, braid_Vector u, void *buffer, braid_BufferStatus bstatus)
{
  memcpy(buffer, u->v, app->n * sizeof(double));
  braid_BufferStatusSetSize(bstatus, app->n * sizeof(double));
  return 0;
}

int my_BufUnpack(braid_App app, void *buffer, braid_Vector *u_ptr, braid_BufferStatus bstatus)
{
  my_Vector *u = NewVector(app->n);
  memcpy(u->v, buffer, app->n * sizeof(double));
  *u_ptr = u;
  return 0;
}

int main(int argc, char *argv[])
{
  braid_Core core;
  my_App     app;
  int        nc = 4, m = 10, maxit = 20, skip = 1;
  double     tol = 1e-10;

  app.n  = 99;
  app.tf = 0.1;
  for (int i = 1; i < argc - 1; i += 2) {
    if (!strcmp(argv[i], "-n")) app.n = atoi(argv[i + 1]);
    else if (!strcmp(argv[i], "-tf")) app.tf = atof(argv[i + 1]);
    else if (!strcmp(argv[i], "-nc")) nc = atoi(argv[i + 1]);
    else if (!strcmp(argv[i], "-m")) m = atoi(argv[i + 1]);
    else if (!strcmp(argv[i], "-max_it")) maxit = atoi(argv[i + 1]);
    else if (!strcmp(argv[i], "-tol")) tol = atof(argv[i + 1]);
    else if (!strcmp(argv[i], "-skip")) skip = atoi(argv[i + 1]);
  }

  MPI_Init(&argc, &argv);
  braid_Init(MPI_COMM_WORLD, MPI_COMM_WORLD, 0.0, app.tf, nc * m, &app, my_Step, my_Init, my_Clone, my_Free, my_Sum, my_SpatialNorm, my_Access, my_BufSize, my_BufPack, my_BufUnpack, &core);
  braid_SetMaxLevels(core, 2);
  braid_SetCFactor(core, -1, m);
  braid_SetNRelax(core, -1, 0);
  braid_SetAbsTol(core, tol);
  braid_SetMaxIter(core, maxit + 1);
  braid_SetSkip(core, skip);
  braid_SetPrintLevel(core, 1);
  braid_Drive(core);
  braid_Destroy(core);
  MPI_Finalize();
  return 0;
}
