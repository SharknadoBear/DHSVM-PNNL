/* Active columns in raster order. Water transfers still use the full local
   rectangular patch, so cells next to a hole retain their original neighbors. */
#ifndef DHSVM_CELL_RUNS_H
#define DHSVM_CELL_RUNS_H
typedef struct {
    int *begin;        /* start and one-past-end in column[] for each row */
    int *column;
} CellIndex;
extern CellIndex basin_index;
#endif
