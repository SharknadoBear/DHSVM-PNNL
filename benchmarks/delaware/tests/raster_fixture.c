/* Replay root payloads for each simulated rank, then compare every output
   row against an independent slice of the input. MPI metadata are in bytes. */
#undef NDEBUG
#include <assert.h>
#include <stdlib.h>
#include <string.h>
#include "raster_scatter.h"

/* Four-byte pixels exceed a single 16 MiB packing block by a few rows. */
enum { MAX_RANKS = 4, BLOCKS = 8, WIDTH = 4097, HEIGHT = 1025 };
static int rank, ranks, blocks, iteration, broadcasts, decision[2];
static int layout[MAX_RANKS][RFIELDS];
static int lengths[BLOCKS][MAX_RANKS];
static unsigned char *payload[BLOCKS][MAX_RANKS];

int MPI_Comm_rank(MPI_Comm comm, int *me) { *me = rank; return 0; }
int MPI_Comm_size(MPI_Comm comm, int *n) { *n = ranks; return 0; }

int MPI_Bcast(void *p, int count, int type, int root, MPI_Comm comm)
{
    assert(broadcasts < 2 && count == 1 && type == MPI_INT && !root);
    if (!rank) decision[broadcasts] = *(int *)p;
    else *(int *)p = decision[broadcasts];
    ++broadcasts;
    return 0;
}

int MPI_Gather(const void *p, int count, int type, void *dest, int n,
               int datatype, int root, MPI_Comm comm)
{
    assert(!root && count == RFIELDS && count == n && type == MPI_INT && type == datatype);
    assert(!memcmp(p,layout[rank],sizeof(layout[rank])));
    if (!rank) memcpy(dest,layout,ranks*sizeof(layout[0]));
    return 0;
}

int MPI_Scatterv(const void *p, const int *counts, const int *offsets, int type,
                 void *dest, int bytes, int datatype, int root, MPI_Comm comm)
{
    assert(!root && type == MPI_BYTE && datatype == MPI_BYTE && iteration < BLOCKS);
    if (!rank) {
        for (int r=0; r<ranks; ++r) {
            int n = counts[r];
            assert(n >= 0 && offsets[r] >= 0);
            lengths[iteration][r] = n;
            if (!n) continue;
            payload[iteration][r] = malloc(n);
            assert(payload[iteration][r]);
            memcpy(payload[iteration][r],(const unsigned char *)p+offsets[r],n);
        }
        ++blocks;
    } else assert(iteration < blocks);
    assert(bytes == lengths[iteration][rank]);
    if (bytes) {
        memcpy(dest,payload[iteration][rank],bytes);
        free(payload[iteration][rank]);
    }
    ++iteration;
    return 0;
}

static void run(int bytes, int accepted, int expected_blocks)
{
    size_t size = (size_t)WIDTH*HEIGHT*bytes;
    unsigned char *image = malloc(size);
    assert(image);
    for (size_t i=0; i<size; ++i) image[i]=(unsigned char)(i*107 + (i>>8) + (i>>16));
    blocks = 0;
    for (rank=0; rank<ranks; ++rank) {
        int *d = layout[rank];
        MAPSIZE m = {0};
        m.gNX=d[RGW]; m.gNY=d[RGH];
        m.OffsetX=d[RX]; m.OffsetY=d[RY]; m.NX=d[RW]; m.NY=d[RH];
        size_t width = (size_t)m.NX*bytes;
        unsigned char *local = calloc(width,m.NY);
        assert(local);
        iteration = broadcasts = 0;
        int fast = raster_scatter(&m,d[RTYPE],bytes,d[RMIRROR],rank ? NULL : image,local,0);
        assert(fast == accepted && iteration == expected_blocks);
        if (fast) {
            for (int y=0; y<m.NY; ++y) {
                size_t start = (size_t)(y+m.OffsetY)*WIDTH+m.OffsetX;
                assert(!memcmp(local+y*width,image+start*bytes,width));
            }
        }
        free(local);
    }
    free(image);
}

int main(void)
{
    /* Full-width strips in reverse order, including a single-row strip. */
    int stripes[][RFIELDS] = {
        {0,1,WIDTH,HEIGHT-1,WIDTH,HEIGHT,6,0},
        {0,0,WIDTH,1,WIDTH,HEIGHT,6,0}
    };
    ranks=2;
    memcpy(layout,stripes,sizeof(stripes));
    run(8,1,1);
    /* Nonuniform, staggered cuts and non-spatial rank order. */
    int tiles[][RFIELDS] = {
        {417,690,WIDTH-417,HEIGHT-690,WIDTH,HEIGHT,5,0},
        {0,0,417,291,WIDTH,HEIGHT,5,0},
        {417,0,WIDTH-417,690,WIDTH,HEIGHT,5,0},
        {0,291,417,HEIGHT-291,WIDTH,HEIGHT,5,0}
    };
    ranks=4;
    memcpy(layout,tiles,sizeof(tiles));
    run(1,1,1);
    run(2,1,1);
    run(4,1,2);
    run(8,1,3);
    layout[1][RMIRROR]=1;
    run(1,0,0);
    layout[1][RMIRROR]=0;
    layout[3][RX]=1; /* equal total area with both a hole and an overlap */
    run(1,0,0);
    layout[3][RX]=0;
    --layout[3][RW];
    run(1,0,0);
    ++layout[3][RW];
    layout[2][RTYPE]=6;
    run(1,0,0);
    layout[2][RTYPE]=5;
    layout[2][RGW]=WIDTH+1;
    run(1,0,0);
    layout[2][RGW]=WIDTH;
    layout[2][RY]=-1;
    run(1,0,0);
    return 0;
}
