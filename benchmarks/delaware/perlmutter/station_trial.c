/* Diagnostic only. Link with --wrap=InitInterpolationWeights, outside the model.
 * Both arms derive the same VARCRESS weights using the production initializer. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <mpi.h>
#include "settings.h"
#include "data.h"
#include "DHSVMerror.h"
#include "functions.h"
#include "constants.h"
#include "ParallelDHSVM.h"

void __real_InitInterpolationWeights(MAPSIZE *, OPTIONSTRUCT *, TOPOPIX **,
                                     METWEIGHTS *, METLOCATION *, int);

static void require_trial(int ok)
{
  if (!ok) {
    fprintf(stderr, "Invalid weather traversal experiment\n");
    MPI_Abort(MPI_COMM_WORLD, 1);
    abort();
  }
}

void __wrap_InitInterpolationWeights(MAPSIZE *map, OPTIONSTRUCT *opt, TOPOPIX **topo,
                                     METWEIGHTS *weights, METLOCATION *stats, int n)
{
  const char *mode = getenv("DHSVM_TRIAL_STORAGE");
  int x, y, rank;
  __real_InitInterpolationWeights(map, opt, topo, weights, stats, n);
  require_trial(mode && (!strcmp(mode, "dense") || !strcmp(mode, "sparse")));
  require_trial(opt->Interpolation == VARCRESS && weights->offset &&
                weights->entry && !weights->dense && n == 885);
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  if (rank == 0)
    printf("DHSVM_TRIAL_STORAGE %s\n", mode);
  if (!strcmp(mode, "sparse"))
    return;

  weights->dense = calloc(map->NY, sizeof(*weights->dense));
  require_trial(weights->dense != NULL);
  for (y = 0; y < map->NY; ++y) {
    weights->dense[y] = calloc(map->NX, sizeof(*weights->dense[y]));
    require_trial(weights->dense[y] != NULL);
    for (x = 0; x < map->NX; ++x) {
      size_t p, cell = (size_t)y * map->NX + x;
      uchar *w = weights->dense[y][x] = calloc(n, sizeof(uchar));
      require_trial(w != NULL);
      for (p = weights->offset[cell]; p < weights->offset[cell + 1]; ++p) {
        METCONTRIB item = weights->entry[p];
        require_trial(item.station >= 0 && item.station < n && item.weight > 0 &&
                      w[item.station] == 0);
        w[item.station] = item.weight;
      }
    }
  }
  free(weights->offset);
  free(weights->entry);
  weights->offset = NULL;
  weights->entry = NULL;
}
