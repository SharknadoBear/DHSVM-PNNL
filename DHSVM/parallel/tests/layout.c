/* Build with cc -std=c99 -O2 -Isrc src/tiles.c tests/layout.c -o layout */
#include "tiles.h"
#undef NDEBUG
#include <assert.h>
#include <errno.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void check(const unsigned char *mask, const unsigned char *cost,
                  int nx, int ny, int n, int report) {
    Tile *tiles=calloc(n,sizeof(Tile));
    unsigned char *seen=calloc((size_t)nx*ny,1);
    assert(seen && tiles);
    assert(cost ? partition_weighted(mask,cost,nx,ny,n,tiles) : partition(mask,nx,ny,n,tiles));
    for (int r=0; r<n; ++r) {
        Tile t=tiles[r];
        assert(0<=t.x0 && t.x0<t.x1 && t.x1<=nx);
        assert(0<=t.y0 && t.y0<t.y1 && t.y1<=ny);
        int cells=0;
        for (int y=t.y0; y<t.y1; ++y)
            for (int x=t.x0; x<t.x1; ++x) {
                assert(!seen[y*nx+x]);
                seen[y*nx+x]=1;
                cells+=!!mask[y*nx+x];
            }
        assert(cells>0 && t.cells==cells);
        if (report) printf("%d,%d,%d,%d,%d,%d,%d\n",n,r,t.x0,t.y0,t.x1,t.y1,cells);
    }
    for (int i=0; i<nx*ny; ++i) assert(seen[i]);
    free(seen);
    free(tiles);
}

/* Exhaustive first-cut oracle for odd ranks, gaps, ties and byte extremes. */
static void weighted_lines(void) {
    const unsigned char values[]={0,1,2,255};
    unsigned char mask[5], cost[5], uniform[5];
    Tile tiles[5], reference[5];
    for (int bits=0; bits<1024; ++bits) {
        int cells=0, total=0;
        for (int i=0; i<5; ++i) {
            cost[i]=values[(bits>>(2*i))&3];
            mask[i]=cost[i] ? 7 : 0;
            uniform[i]=cost[i] ? 255 : 0;
            cells+=!!mask[i];
            total+=cost[i];
        }
        for (int n=1; n<=cells; ++n) {
            assert(partition(mask,5,1,n,reference));
            assert(partition_weighted(mask,uniform,5,1,n,tiles));
            for (int i=0; i<n; ++i)
                assert(tiles[i].x0==reference[i].x0 && tiles[i].x1==reference[i].x1 &&
                       tiles[i].cells==reference[i].cells);
            assert(partition_weighted(mask,cost,5,1,n,tiles));
            if (n==1) {
                assert(tiles[0].cells==cells && tiles[0].x0==0 && tiles[0].x1==5);
                continue;
            }
            int left=n/2, best=INT_MAX, cut=-1, count=0, sum=0;
            for (int i=0; i<4; ++i) {
                count+=!!mask[i];
                sum+=cost[i];
                if (count<left || cells-count<n-left) continue;
                int err=abs(sum*n-total*left);
                if (err<best) { best=err; cut=i+1; }
            }
            assert(cut>0 && tiles[left-1].x1==cut && tiles[left].x0==cut);
        }
    }
    unsigned char m[]={1,0}, bad_inside[]={0,0}, bad_outside[]={1,1};
    assert(!partition_weighted(m,bad_inside,2,1,1,tiles));
    assert(!partition_weighted(m,bad_outside,2,1,1,tiles));
    assert(!partition_weighted(m,m,INT_MAX,2,1,tiles));
    assert(!partition_weighted(m,m,2,1,0,tiles));
}

static int dimension(const char *s) {
    char *end;
    errno=0;
    long n=strtol(s,&end,10);
    if (errno || end==s || *end || n<=0 || n>INT_MAX) exit(2);
    return (int)n;
}

static unsigned char *read_grid(const char *path, size_t size) {
    FILE *f=fopen(path,"rb");
    unsigned char *data=malloc(size);
    if (!f || !data || fread(data,1,size,f)!=size || fgetc(f)!=EOF || ferror(f)) {
        fprintf(stderr,"expected %zu bytes in %s\n",size,path);
        exit(2);
    }
    fclose(f);
    return data;
}

int main(int argc, char **argv) {
    unsigned char a[12], weights[12];
    Tile tiles[13];
    weighted_lines();
    for (int bits=0; bits<4096; ++bits) {
        int cells=0;
        for (int k=0; k<12; ++k) {
            cells+=(a[k]=(bits>>k)&1);
            weights[k]=a[k] ? 1+(79*k)%255 : 0;
        }
        for (int n=1; n<=cells; ++n) {
            check(a,NULL,4,3,n,0);
            check(a,weights,4,3,n,0);
        }
        assert(!partition(a,4,3,cells+1,tiles));
    }
    if (argc==1) return 0;
    if (argc!=4 && argc!=5) {
        fprintf(stderr,"usage: layout mask.bin NX NY [cost.bin]\n");
        return 2;
    }
    int nx=dimension(argv[2]), ny=dimension(argv[3]), active=0;
    if (nx>INT_MAX/ny) return 2;
    unsigned char *mask=read_grid(argv[1],(size_t)nx*ny);
    unsigned char *cost=argc==5 ? read_grid(argv[4],(size_t)nx*ny) : NULL;
    for (int i=0; i<nx*ny; ++i) {
        if (cost && !!mask[i]!=!!cost[i]) {
            fprintf(stderr,"mask/cost support mismatch at cell %d\n",i);
            return 2;
        }
        active+=!!mask[i];
    }
    if (!active) return 2;
    puts("ranks,rank,x0,y0,x1,y1,active");
    for (int n=1; n<=512 && n<=active; n*=2) check(mask,cost,nx,ny,n,1);
    free(cost);
    free(mask);
    return 0;
}
