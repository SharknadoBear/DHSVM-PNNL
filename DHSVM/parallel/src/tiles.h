#ifndef DHSVM_TILES_H
#define DHSVM_TILES_H
/* Half-open intervals in global, zero-based grid coordinates. */
typedef struct { int x0, y0, x1, y1, cells; } Tile;
int partition(const unsigned char *mask, int nx, int ny, int ranks, Tile *tiles);
/* Optional row-major work estimates. Null selects unit cost per active cell.
   Otherwise cost is zero exactly where the mask is zero. */
int partition_weighted(const unsigned char *mask, const unsigned char *cost,
                       int nx, int ny, int ranks, Tile *tiles);
#endif
