/* Recursive, mask-weighted bisection. No MPI or DHSVM dependencies. */
#include "tiles.h"
#include <limits.h>
#include <stdlib.h>

typedef struct { int cells; long long weight; } Bin;

static int split(const unsigned char *mask, const unsigned char *cost, int nx,
                 Tile t, int n, Tile *out, Bin *cols, Bin *rows) {
    int x, y, xmin=t.x1, xmax=t.x0, ymin=t.y1, ymax=t.y0;
    long long total=0;
    for (x=t.x0; x<t.x1; ++x) cols[x]=(Bin){0,0};
    for (y=t.y0; y<t.y1; ++y) rows[y]=(Bin){0,0};
    t.cells=0;
    for (y=t.y0; y<t.y1; ++y) {
        for (x=t.x0; x<t.x1; ++x) {
            if (!mask[y*nx+x]) continue;
            int weight=cost ? cost[y*nx+x] : 1;
            total+=weight;
            ++t.cells;
            ++rows[y].cells; rows[y].weight+=weight;
            ++cols[x].cells; cols[x].weight+=weight;
            if (x<xmin) xmin=x;
            if (x>xmax) xmax=x;
            if (y<ymin) ymin=y;
            if (y>ymax) ymax=y;
        }
    }
    if (t.cells<n) return 0;
    if (n==1) { *out=t; return 1; }

    /* Prefer a compact occupied footprint. If the longer axis cannot
       supply enough cells on each side, try the other direction. */
    int left=n/2;
    /* A later prefix b>a improves on a iff a+b < 2*total*left/n.
       Since left=floor(n/2), the ceiling of that threshold is given
       below without multiplying the work sum by the number of ranks.
       Keep the first cut on a tie, including across empty columns. */
    long long threshold=total-(n%2 ? total/n : 0);
    int vertical=xmax-xmin >= ymax-ymin;
    int cut=-1;
    for (int pass=0; pass<2; ++pass) {
        if (pass) vertical=!vertical;
        Bin *counts=vertical ? cols : rows;
        int lo=vertical ? xmin : ymin, hi=vertical ? xmax : ymax;
        long long best=0, weight=0;
        int cells=0;
        for (int i=lo; i<hi; ++i) {
            cells+=counts[i].cells;
            weight+=counts[i].weight;
            if (cells<left || t.cells-cells<n-left) continue;
            if (cut<0 || (weight>best && weight+best<threshold)) {
                best=weight;
                cut=i+1;
            }
        }
        if (cut>=0) break;
    }
    if (cut<0) {
        /* With near one rank per cell a fixed rank split may be
           impossible. Peel off the first occupied row or column. */
        vertical=xmax>xmin;
        cut=1+(vertical ? xmin : ymin);
        left=vertical ? cols[xmin].cells : rows[ymin].cells;
        if (left>=n) left=n-1;
    }
    Tile a=t, b=t;
    if (vertical) a.x1=b.x0=cut;
    else a.y1=b.y0=cut;
    return split(mask,cost,nx,a,left,out,cols,rows) &&
           split(mask,cost,nx,b,n-left,out+left,cols,rows);
}

int partition(const unsigned char *mask, int nx, int ny, int n, Tile *out) {
    return partition_weighted(mask,NULL,nx,ny,n,out);
}

int partition_weighted(const unsigned char *mask, const unsigned char *cost,
                       int nx, int ny, int n, Tile *out) {
    if (!mask || !out || nx<=0 || ny<=0 || n<=0 || nx>INT_MAX/ny) return 0;
    if (n>nx*ny) return 0;
    if (cost) for (int i=0; i<nx*ny; ++i)
        if (!!cost[i]!=!!mask[i]) return 0;
    Bin *cols=calloc(nx,sizeof(Bin)), *rows=calloc(ny,sizeof(Bin));
    Tile all={0,0,nx,ny,0};
    int ok=cols && rows && split(mask,cost,nx,all,n,out,cols,rows);
    free(cols);
    free(rows);
    return ok;
}
