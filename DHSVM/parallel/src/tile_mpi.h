#ifndef DHSVM_TILE_MPI_H
#define DHSVM_TILE_MPI_H
#include "ParallelDHSVM.h"

void tile_domain(MAPSIZE *global, MAPSIZE *tmp, MAPSIZE *local,
                 unsigned char *mask, int type);
void tile_drain(int x, int y, float excess);
void tile_elevation(MAPSIZE *map, GA_Patch *patch);
void tile_accumulate(MAPSIZE *map, GA_Patch *patch, int surface);
void tile_release(void);
#endif
