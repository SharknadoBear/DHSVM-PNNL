/* Optional elapsed time by phase. No collectives inside model phases. */
#ifndef DHSVM_STAGES_H
#define DHSVM_STAGES_H
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { PH_INIT, PH_VERTICAL, PH_SUBSURFACE, PH_NETWORK_ROUTE, PH_OVERLAND, PH_OUTPUT_PHASE, PH_NPHASES };
static double phase_start, phase_totals[PH_NPHASES];
static void phase_reset(void) { memset(phase_totals,0,sizeof(phase_totals)); }
static void phase_begin(void) { phase_start=MPI_Wtime(); }
static void phase_end(int phase) { phase_totals[phase]+=MPI_Wtime()-phase_start; }

static void phase_report(void) {
  const char *names[]={"step_init","vertical","subsurface","channel","surface","output"};
  double lo[PH_NPHASES], hi[PH_NPHASES], sum[PH_NPHASES];
  int rank, size;
  MPI_Comm_rank(MPI_COMM_WORLD,&rank);
  MPI_Comm_size(MPI_COMM_WORLD,&size);
  MPI_Reduce(phase_totals,lo,PH_NPHASES,MPI_DOUBLE,MPI_MIN,0,MPI_COMM_WORLD);
  MPI_Reduce(phase_totals,hi,PH_NPHASES,MPI_DOUBLE,MPI_MAX,0,MPI_COMM_WORLD);
  MPI_Reduce(phase_totals,sum,PH_NPHASES,MPI_DOUBLE,MPI_SUM,0,MPI_COMM_WORLD);
  if (!rank) for (int i=0; i<PH_NPHASES; ++i)
    printf("DHSVM_PHASE %s min=%.9f mean=%.9f max=%.9f\n",
           names[i],lo[i],sum[i]/size,hi[i]);
  /* Optional training data. Gather after closing the measured interval. */
  const char *request = getenv("DHSVM_RANK_PROFILE");
  int enabled = request && !strcmp(request, "1");
  MPI_Bcast(&enabled,1,MPI_INT,0,MPI_COMM_WORLD);
  if (enabled) {
    double *ranks = rank ? NULL : calloc((size_t)size*PH_NPHASES,sizeof(double));
    if (!rank && !ranks) MPI_Abort(MPI_COMM_WORLD,1);
    MPI_Gather(phase_totals,PH_NPHASES,MPI_DOUBLE,ranks,PH_NPHASES,MPI_DOUBLE,0,MPI_COMM_WORLD);
    if (!rank) {
      FILE *f = fopen("RankTimings.csv","wx");
      if (!f) MPI_Abort(MPI_COMM_WORLD,1);
      fprintf(f,"rank");
      for (int i=0; i<PH_NPHASES; ++i) fprintf(f,",%s",names[i]);
      fprintf(f,"\n");
      for (int r=0; r<size; ++r) {
        fprintf(f,"%d",r);
        for (int i=0; i<PH_NPHASES; ++i)
          fprintf(f,",%.12g",ranks[r*PH_NPHASES+i]);
        fprintf(f,"\n");
      }
      if (ferror(f) || fclose(f)) MPI_Abort(MPI_COMM_WORLD,1);
      free(ranks);
    }
  }
}
#endif
