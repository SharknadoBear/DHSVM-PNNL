/* Wall time of the integrated hydrology loop, in seconds per rank.
 * Reduce net durations, never timestamps or differences of global maxima. */
#ifndef DHSVM_WALL_H
#define DHSVM_WALL_H

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>

typedef struct {
  int steps;
  double start, spin, excluded;
} DHSVMClock;

static inline void dhsvm_flush_output(void)
{
  if (fflush(NULL)) {
    fprintf(stderr, "DHSVM model output flush failed\n");
    MPI_Abort(MPI_COMM_WORLD, 1);
    abort();
  }
}

/* Start on the first step. A continuous spin-up starts a fresh measurement
 * at the comparison boundary without reinitializing any model state. */
static inline void dhsvm_clock_begin(DHSVMClock *timer)
{
  dhsvm_flush_output();
  MPI_Barrier(MPI_COMM_WORLD);
  double now = MPI_Wtime();
  if (timer->steps)
    timer->spin = now - timer->start - timer->excluded;
  timer->start = now;
  timer->excluded = 0;
  timer->steps = 0;
}

static inline double dhsvm_audit_begin(void)
{
  /* Count stragglers in the preceding model phase before pausing. */
  MPI_Barrier(MPI_COMM_WORLD);
  return MPI_Wtime();
}

static inline void dhsvm_audit_end(DHSVMClock *timer, double begin)
{
  MPI_Barrier(MPI_COMM_WORLD);
  timer->excluded += MPI_Wtime() - begin;
}

static inline void dhsvm_clock_finish(const DHSVMClock *timer, int rank)
{
  dhsvm_flush_output();
  double local[3] = {MPI_Wtime() - timer->start - timer->excluded,
                     timer->spin, timer->excluded};
  double maximum[3];
  MPI_Reduce(local, maximum, 3, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
  if (rank == 0) {
    printf("DHSVM_WALL steps=%d spin=%.9f seconds=%.9f excluded=%.9f\n",
           timer->steps, maximum[1], maximum[0], maximum[2]);
    fflush(stdout);
  }
}

#endif
