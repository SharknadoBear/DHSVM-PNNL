/* Replace MainDHSVM.c.o with this translation unit in the prepared MPI build.
   Use the model's C flags, include paths, objects and link libraries. Run with
   1, 3, 4 and 8 ranks to cover self, distant, corner and staggered exchanges.
   The integer-valued inputs and all intermediate sums fit exactly in float. */
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <mpi.h>
#include <ga.h>
#include <ga-mpi.h>
#include "constants.h"
#include "tile_mpi.h"
#include "tiles.h"
#include "cell_runs.h"

/* Globals otherwise provided by MainDHSVM.c, including --active-cells. */
CellIndex basin_index;
char *version = "MPI transport test";
char commandline[BUFSIZE + 1], fileext[BUFSIZ + 1], errorstr[BUFSIZ + 1];

enum { W = 64, H = 48, CELLS = W*H, STEPS = 4, LIMIT = 32 };
enum { BALANCED, STRIPES, CORNERS, STAGGERED, LAYOUTS };
static const char *names[] = {"balanced", "stripes", "corners", "staggered"};

static void die(const char *message)
{
    fprintf(stderr, "transport rank %d: %s\n", ParallelRank(), message);
    MPI_Abort(GA_MPI_Comm(), 1);
    abort();
}

static int active(int layout, int x, int y)
{
    if (x < 0 || y < 0 || x >= W || y >= H) return 0;
    if (layout != BALANCED || !x || !y || x == W-1 || y == H-1) return 1;
    return (x < W/2 || y < H/3) && (x + 3*y) % 11 != 3;
}

static MAPSIZE make_map(int layout, MAPSIZE *global, MAPSIZE *regular)
{
    int rank = ParallelRank(), n = ParallelSize();
    MAPSIZE m = *regular;
    if (layout == BALANCED) {
        /* Use the actual distributed mask collection and tile scatter.
           Zero is a valid in-basin value for this nonzero outside sentinel. */
        unsigned char local[CELLS], full[CELLS];
        Tile tiles[LIMIT];
        for (int y = 0; y < H; ++y)
            for (int x = 0; x < W; ++x)
                full[y*W+x] = active(layout,x,y);
        for (int y = 0; y < regular->NY; ++y)
            for (int x = 0; x < regular->NX; ++x)
                local[y*regular->NX+x] =
                    full[(regular->OffsetY+y)*W+regular->OffsetX+x] ? 0 : OUTSIDEBASIN;
        tile_domain(global, regular, &m, local, NC_BYTE);
        if (!partition(full,W,H,n,tiles)) die("serial mask partition");
        Tile t = tiles[rank];
        if (m.OffsetX != t.x0 || m.OffsetY != t.y0 ||
            m.NX != t.x1-t.x0 || m.NY != t.y1-t.y0 ||
            m.Xorig != global->Xorig+t.x0*global->DX ||
            m.Yorig != global->Yorig-t.y0*global->DY)
            die("distributed mask partition differs from serial");
    } else if (n > 1 && layout == STRIPES) {
        /* Reverse ownership and give the westernmost rank one column. */
        int k = n-1-rank;
        m.OffsetX = k ? 1+(k-1)*(W-1)/(n-1) : 0;
        m.NX = 1+k*(W-1)/(n-1)-m.OffsetX;
        m.OffsetY = 0;
        m.NY = H;
    } else if (n > 1) {
        /* Four ranks yield either a four-way crossing, or a T-junction.
           Odd rank counts put unequal numbers of patches on the two sides. */
        int right = rank >= n/2, first = right ? n/2 : 0;
        int count = right ? n-n/2 : n/2, k = rank-first;
        int shift = layout == STAGGERED && right;
        m.OffsetX = right ? W/2 : 0;
        m.NX = W/2;
        m.OffsetY = k*H/count + (k ? shift : 0);
        m.NY = (k+1)*H/count + (k+1 < count ? shift : 0) - m.OffsetY;
    }
    if (m.NX < 1 || m.NY < 1 || m.OffsetX < 0 || m.OffsetY < 0 ||
        m.OffsetX+m.NX > W || m.OffsetY+m.NY > H || m.gNX != W || m.gNY != H)
        die("invalid local bounds");
    int owned[CELLS] = {0}, coverage[CELLS];
    for (int y = 0; y < m.NY; ++y)
        for (int x = 0; x < m.NX; ++x)
            owned[(y+m.OffsetY)*W+x+m.OffsetX] = 1;
    MPI_Allreduce(owned,coverage,CELLS,MPI_INT,MPI_SUM,GA_MPI_Comm());
    for (int c = 0; c < CELLS; ++c)
        if (coverage[c] != 1) die("gap or overlap");
    return m;
}

/* Include holes in the drain source mask, repeated destinations on each
   rank, same-cell drains and direct corner-to-corner deliveries. On stripes,
   the first and last columns are on non-neighbor ranks for n >= 3. */
static int drain_to(int x, int y)
{
    if (x == W-1) return 0;
    if (x >= W/3) return -1;
    if (x == 2) return y*W+x;
    return (x+y)%3 == 1 ? 0 : CELLS-1;
}

static void terrain(MAPSIZE *m, int layout)
{
    GA_Patch patch;
    GA_Alloc_patch_ghost(m->dist,m,&patch);
    for (int y=0; y<m->NY; ++y) for (int x=0; x<m->NX; ++x) {
        int gx=m->OffsetX+x, gy=m->OffsetY+y;
        patch.patch[y+patch.iyoff][x+patch.ixoff] =
            active(layout,gx,gy) ? 1000+gy*W+gx : OUTSIDEBASIN;
    }
    tile_elevation(m,&patch);
    for (int y=0; y<patch.NY; ++y) for (int x=0; x<patch.NX; ++x) {
        int gx=m->OffsetX+x-patch.ixoff, gy=m->OffsetY+y-patch.iyoff;
        float expected=active(layout,gx,gy) ? 1000+gy*W+gx : OUTSIDEBASIN;
        if (patch.patch[y][x]!=expected) die("terrain ghost mismatch");
    }
    GA_Free_patch(&patch);
}

static int exchange(MAPSIZE *m, int layout, int step, int surface)
{
    int expected[CELLS] = {0};
    int active_count = 0;
    /* The second step is completely dry but uses the same schedules. */
    int scale = step == 1 ? 0 : step+1;
    int budget = surface ? 256*scale : 0;
    int ga = m->dist;
    GA_Patch patch, reference;
    GA_Alloc_patch_ghost(ga,m,&patch);
    GA_Alloc_patch_ghost(ga,m,&reference);
    GA_Zero(ga);

    /* Independent whole-domain ledger. No decomposition or ghost indexing. */
    for (int y = 0; y < H; ++y) for (int x = 0; x < W; ++x) {
        if (!active(layout,x,y)) continue;
        int c = y*W+x;
        ++active_count;
        expected[c] += budget;
        for (int j = y-1; j <= y+1; ++j) for (int i = x-1; i <= x+1; ++i) {
            if ((i == x && j == y) || !active(layout,i,j)) continue;
            int q = scale*(1+(7*x+11*y+3*(i-x+1)+5*(j-y+1)+step+surface)%17);
            expected[c] -= q;
            expected[j*W+i] += q;
        }
        int dst = drain_to(x,y);
        if (surface && dst >= 0) {
            int q = scale*(1+(c+step)%23);
            expected[c] -= q;
            expected[dst] += q;
        }
    }

    /* Build the local raster exactly once. The original GA accumulation
       receives an identical patch and the same point deliveries. */
    for (int y = 0; y < m->NY; ++y) for (int x = 0; x < m->NX; ++x) {
        int gx = x+m->OffsetX, gy = y+m->OffsetY;
        if (!active(layout,gx,gy)) continue;
        int px = x+patch.ixoff, py = y+patch.iyoff, remaining = budget;
        for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
            if ((!dx && !dy) || !active(layout,gx+dx,gy+dy)) continue;
            int q = scale*(1+(7*gx+11*gy+3*(dx+1)+5*(dy+1)+step+surface)%17);
            patch.patch[py+dy][px+dx] += q;
            remaining -= q;
        }
        int dst = drain_to(gx,gy);
        if (surface && dst >= 0) {
            int q = scale*(1+(gy*W+gx+step)%23);
            float amount = q, one = 1.0f;
            GA_Acc_one_global(ga,m,dst%W,dst/W,&amount,&one);
            tile_drain(dst%W,dst/W,amount);
            remaining -= q;
        }
        patch.patch[py][px] += remaining;
    }
    GA_Acc_patch(ga,m,&patch);
    ParallelBarrier();
    GA_Get_patch(ga,m,&reference);
    tile_accumulate(m,&patch,surface);

    double subtotal = 0, total;
    for (int y = 0; y < m->NY; ++y) for (int x = 0; x < m->NX; ++x) {
        int gx = x+m->OffsetX, gy = y+m->OffsetY;
        int want = expected[gy*W+gx];
        float got = patch.patch[y+patch.iyoff][x+patch.ixoff];
        float old = reference.patch[y+reference.iyoff][x+reference.ixoff];
        if (got != want || old != want) {
            fprintf(stderr, "%s step=%d surface=%d global=(%d,%d) MPI=%g GA=%g expected=%d\n",
                    names[layout],step,surface,gx,gy,got,old,want);
            die("flux mismatch");
        }
        subtotal += got;
    }
    MPI_Allreduce(&subtotal,&total,1,MPI_DOUBLE,MPI_SUM,GA_MPI_Comm());
    if (total != active_count*budget) die("mass mismatch");
    GA_Free_patch(&reference);
    GA_Free_patch(&patch);
    return (int)total;
}

/* --screen invokes the original PNNL decomposition on the actual grid.
   Rebuild SIMPLE for each masked call because MaskedDomainDecomposition
   destroys the input GA. This path stops before any terrain calculations. */
static int dimension(const char *text)
{
    char *end;
    long n = strtol(text,&end,10);
    if (end == text || *end || n <= 0 || n > INT_MAX) die("invalid grid dimension");
    return (int)n;
}

static int report_map(const char *mode, MAPSIZE *m, int nx, int ny,
                      const unsigned char *mask, int expected)
{
    int me = ParallelRank(), n = ParallelSize();
    int info[5] = {m->OffsetX,m->OffsetY,m->NX,m->NY,0};
    int *all = me ? NULL : calloc((size_t)n*5,sizeof(int));
    if (!me && !all) die("no memory for rank report");
    if (m->NX > 0 && m->NY > 0 && m->OffsetX >= 0 && m->OffsetY >= 0 &&
        m->OffsetX <= nx-m->NX && m->OffsetY <= ny-m->NY) {
        for (int y = 0; y < m->NY; ++y)
            for (int x = 0; x < m->NX; ++x)
                info[4] += mask[(y+m->OffsetY)*nx+x+m->OffsetX] != 0;
    }
    MPI_Gather(info,5,MPI_INT,all,5,MPI_INT,0,GA_MPI_Comm());
    int valid = 1;
    if (!me) {
        int empty = 0, low = INT_MAX, high = 0;
        long long area = 0, total = 0;
        for (int r = 0; r < n; ++r) {
            const int *p = all+5*r;
            printf("SCREEN_TILE mode=%s ranks=%d rank=%d x0=%d y0=%d nx=%d ny=%d active=%d\n",
                   mode,n,r,p[0],p[1],p[2],p[3],p[4]);
            total += p[4];
            empty += p[4] == 0;
            if (low > p[4]) low = p[4];
            if (high < p[4]) high = p[4];
            /* Distinguish a legal tile with zero active pixels from a
               missing, invalid or overlapping rectangular allocation. */
            if (p[0] < 0 || p[1] < 0 || p[2] <= 0 || p[3] <= 0 ||
                p[0] > nx-p[2] || p[1] > ny-p[3]) {
                valid = 0;
                continue;
            }
            area += (long long)p[2]*p[3];
            for (int s = 0; s < r; ++s) {
                const int *q = all+5*s;
                if ((long long)p[0] < (long long)q[0]+q[2] &&
                    (long long)q[0] < (long long)p[0]+p[2] &&
                    (long long)p[1] < (long long)q[1]+q[3] &&
                    (long long)q[1] < (long long)p[1]+p[3]) valid = 0;
            }
        }
        valid = valid && area == (long long)nx*ny && total == expected;
        printf("SCREEN mode=%s ranks=%d active=%lld empty=%d min=%d max=%d max_mean=%.6f coverage_ok=%d\n",
               mode,n,total,empty,low,high,(double)high*n/expected,valid);
        fflush(stdout);
        free(all);
    }
    MPI_Bcast(&valid,1,MPI_INT,0,GA_MPI_Comm());
    return valid;
}

static int screen(const char *path, int nx, int ny)
{
    if (nx > INT_MAX/ny) die("grid too large for MPI mask count");
    int length = nx*ny, expected = 0, valid = 1;
    unsigned char *mask = malloc((size_t)length);
    if (!mask) die("cannot allocate screen mask");
    if (!ParallelRank()) {
        FILE *f = fopen(path,"rb");
        if (!f || fread(mask,1,length,f) != (size_t)length || fgetc(f) != EOF || ferror(f))
            die("expected a raw row-major uint8 mask with exactly NX*NY bytes");
        fclose(f);
        for (int c = 0; c < length; ++c) expected += mask[c] != 0;
        if (!expected) die("empty basin mask");
    }
    MPI_Bcast(&expected,1,MPI_INT,0,GA_MPI_Comm());
    MPI_Bcast(mask,length,MPI_UNSIGNED_CHAR,0,GA_MPI_Comm());
    OUTSIDEBASIN = 0;
    for (int striped = 0; striped <= 1; ++striped) {
        MAPSIZE global = {0}, regular = {0}, adjusted = {0};
        global.NX = global.gNX = nx;
        global.NY = global.gNY = ny;
        global.DX = global.DY = 90;
        SimpleDomainDecomposition(&global,&regular);
        if (!striped)
            valid &= report_map("SIMPLE",&regular,nx,ny,mask,expected);
        if (regular.NX <= 0 || regular.NY <= 0 || regular.OffsetX < 0 || regular.OffsetY < 0 ||
            regular.OffsetX > nx-regular.NX || regular.OffsetY > ny-regular.NY)
            die("invalid SIMPLE tile");
        unsigned char *local = malloc((size_t)regular.NX*regular.NY);
        if (!local) die("cannot allocate local screen patch");
        for (int y = 0; y < regular.NY; ++y)
            memcpy(local+y*regular.NX,mask+(y+regular.OffsetY)*nx+regular.OffsetX,regular.NX);
        MaskedDomainDecomposition(&global,&regular,&adjusted,striped,local);
        free(local);
        valid &= report_map(striped ? "STRIPED" : "MASKED",&adjusted,nx,ny,mask,expected);
        GA_Destroy(global.dist);
    }
    free(mask);
    return valid ? 0 : 1;
}

int main(int argc, char **argv)
{
    MAPSIZE global = {0}, regular = {0};
    ParallelInitialize(&argc,&argv);
    if (argc == 5 && !strcmp(argv[1],"--screen")) {
        int status = screen(argv[2],dimension(argv[3]),dimension(argv[4]));
        ParallelFinalize();
        return status;
    }
    if (argc != 1) die("usage: transport [--screen mask.bin NX NY]");
    int n = ParallelSize(), me = ParallelRank();
    if (n < 1 || n > LIMIT) die("use 1 to 32 MPI ranks");
    global.NX = global.gNX = W;
    global.NY = global.gNY = H;
    global.Xorig = 300000;
    global.Yorig = 4700000;
    global.DX = global.DY = 90;
    OUTSIDEBASIN = 255;
    SimpleDomainDecomposition(&global,&regular);
    for (int layout = 0; layout < LAYOUTS; ++layout) {
        MAPSIZE local = make_map(layout,&global,&regular);
        terrain(&local,layout);
        int surface_total = 0;
        for (int step = 0; step < STEPS; ++step) {
            exchange(&local,layout,step,0);
            surface_total += exchange(&local,layout,step,1);
        }
        if (!me) printf("TRANSPORT layout=%s ranks=%d exchanges=%d subsurface=0 surface=%d PASS\n",
                        names[layout],n,2*STEPS,surface_total);
        tile_release();  /* next layout must rebuild both schedules */
    }
    GA_Destroy(global.dist);
    ParallelFinalize();
    return 0;
}
