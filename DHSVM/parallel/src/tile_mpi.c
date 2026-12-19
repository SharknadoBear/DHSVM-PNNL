/* Transport of additive D8 fluxes and point-to-channel drainage.
   A reusable schedule contains each border destination exactly once per
   sending patch. Drain targets can be arbitrarily far from the source. */
#include <mpi.h>
#include <ga.h>
#include <ga-mpi.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "constants.h"
#include "tile_mpi.h"
#include "tiles.h"

static void fail(const char *why) {
    fprintf(stderr,"DHSVM tiles on rank %d: %s\n",ParallelRank(),why);
    MPI_Abort(GA_MPI_Comm(),70);
    abort();
}
static void *allocate(int n, size_t size) {
    void *p=calloc(n ? n : 1,size);
    if (!p) fail("out of memory");
    return p;
}

/* Reuse the output tile array for the preliminary decomposition. Rank
   order need not follow the raster. All counts are bytes and nx*ny fits int. */
static unsigned char *gather_mask(const MAPSIZE *m, unsigned char *mask,
                                  int nx, int ny, int n, int rank, Tile *tiles) {
    MPI_Comm comm=GA_MPI_Comm();
    if (!mask || m->gNX!=nx || m->gNY!=ny || m->NX<=0 || m->NY<=0 ||
        m->OffsetX<0 || m->OffsetY<0 || m->OffsetX>nx-m->NX || m->OffsetY>ny-m->NY)
        fail("invalid initial mask rectangle");
    Tile part={m->OffsetX,m->OffsetY,m->OffsetX+m->NX,m->OffsetY+m->NY,m->NX*m->NY};
    if (MPI_Gather(&part,sizeof(Tile),MPI_BYTE,tiles,sizeof(Tile),MPI_BYTE,0,comm)!=MPI_SUCCESS)
        fail("cannot gather mask rectangles");
    int *counts=NULL, *offsets=NULL;
    unsigned char *packed=NULL, *full=NULL;
    if (!rank) {
        counts=allocate(n,sizeof(int));
        offsets=allocate(n,sizeof(int));
        int total=0;
        for (int r=0; r<n; ++r) {
            Tile t=tiles[r];
            if (t.cells>nx*ny-total) fail("excess initial mask coverage");
            for (int i=0; i<r; ++i) {
                Tile u=tiles[i];
                if (t.x0<u.x1 && u.x0<t.x1 && t.y0<u.y1 && u.y0<t.y1)
                    fail("overlapping initial mask rectangles");
            }
            offsets[r]=total;
            counts[r]=t.cells;
            total+=t.cells;
        }
        if (total!=nx*ny) fail("incomplete initial mask coverage");
        packed=allocate(total,1);
    }
    if (MPI_Gatherv(mask,part.cells,MPI_BYTE,packed,counts,offsets,MPI_BYTE,0,comm)!=MPI_SUCCESS)
        fail("cannot gather initial basin mask");
    if (!rank) {
        full=allocate(nx*ny,1);
        for (int r=0; r<n; ++r) {
            Tile t=tiles[r];
            int width=t.x1-t.x0;
            for (int y=t.y0; y<t.y1; ++y)
                memcpy(full+y*nx+t.x0,packed+offsets[r]+(y-t.y0)*width,width);
        }
        free(packed); free(counts); free(offsets);
    }
    return full;
}

void tile_domain(MAPSIZE *global, MAPSIZE *tmp, MAPSIZE *local,
                 unsigned char *mask, int type) {
    const int n=ParallelSize(), rank=ParallelRank();
    const int nx=global->NX, ny=global->NY;
    if (nx<=0 || ny<=0 || nx>INT_MAX/ny || n<=0 || n>nx*ny)
        fail("invalid grid size or rank count");
    if (type!=NC_BYTE && type!=NC_CHAR) fail("expected a byte basin mask");
    Tile *tiles=allocate(n,sizeof(Tile));
    unsigned char *full=gather_mask(tmp,mask,nx,ny,n,rank,tiles);
    if (rank==0) {
        for (int i=0; i<nx*ny; ++i) full[i]=INBASIN(full[i]);
        const char *path=getenv("DHSVM_TILE_COST_FILE");
        unsigned char *cost=NULL;
        if (path && *path) {
            FILE *file=fopen(path,"rb");
            if (!file) fail("cannot open DHSVM_TILE_COST_FILE");
            cost=allocate(nx*ny,1);
            size_t size=(size_t)nx*ny;
            if (fread(cost,1,size,file)!=size || fgetc(file)!=EOF || ferror(file))
                fail("DHSVM_TILE_COST_FILE must contain exactly NX*NY bytes");
            fclose(file);
        }
        if (!partition_weighted(full,cost,nx,ny,n,tiles))
            fail(cost ? "cannot partition: require costs 1..255 inside, 0 outside, and enough active cells"
                      : "cannot make nonempty tiles");
        for (int k=0; k<n; ++k) {
            Tile t=tiles[k];
            printf("TILE %d %d %d %d %d %d\n",k,t.x0,t.y0,t.x1,t.y1,t.cells);
            if (cost) {
                long long sum=0;
                for (int y=t.y0; y<t.y1; ++y)
                    for (int x=t.x0; x<t.x1; ++x) sum+=cost[y*nx+x];
                printf("TILE_COST %d %lld\n",k,sum);
            }
        }
        free(cost);
        free(full);
    }
    Tile t;
    MPI_Scatter(tiles,sizeof(Tile),MPI_BYTE,&t,sizeof(Tile),MPI_BYTE,0,GA_MPI_Comm());
    free(tiles);
    /* Keep the regular GA as the backing store for bulk input, output
       and initialization. Those functions already use global offsets. */
    *local=*tmp;
    local->OffsetX=t.x0;
    local->OffsetY=t.y0;
    local->NX=t.x1-t.x0;
    local->NY=t.y1-t.y0;
    local->Xorig=global->Xorig+t.x0*global->DX;
    local->Yorig=global->Yorig-t.y0*global->DY;
}

typedef struct { int x,y; float q; } Drain;
typedef struct { int rank, count, offset; } Peer;
typedef struct {
    int nsend, nrecv, nout, nin;
    Peer *out, *in;
    int *src, *dst;
    float *send, *recv;
    MPI_Request *requests;
    int profile, remote_messages, remote_values, cross_drains, self_drains;
    unsigned long long calls;
    double wait;
} Plan;
static Plan halo[2];
static Drain *drains;
static int used, capacity, fixed_count;

/* Called in fixed local raster order, including cells with zero excess. */
void tile_drain(int x, int y, float excess) {
    if (halo[1].out && used>=fixed_count) fail("additional drain after initialization");
    if (used==capacity) {
        capacity=capacity ? 2*capacity : 256;
        drains=realloc(drains,(size_t)capacity*sizeof(Drain));
        if (!drains) fail("cannot store drain list");
    }
    if (halo[1].out && (drains[used].x!=x || drains[used].y!=y))
        fail("drain order changed during simulation");
    drains[used++]=(Drain){x,y,excess};
}

static int owner(Tile *tiles, int n, int x, int y) {
    for (int r=0; r<n; ++r) {
        Tile t=tiles[r];
        if (x>=t.x0 && x<t.x1 && y>=t.y0 && y<t.y1) return r;
    }
    fail("destination outside grid");
    return -1;
}

static void setup(Plan *p, MAPSIZE *m, GA_Patch *g, int surface) {
    const int n=ParallelSize(), nx=g->NX, ny=g->NY;
    const int rank=ParallelRank();
    if (rank==0) {
        const char *value=getenv("DHSVM_COMM_PROFILE");
        p->profile=value && strcmp(value,"1")==0;
    }
    /* Agree once, including when the launcher's environment differs by rank. */
    MPI_Bcast(&p->profile,1,MPI_INT,0,GA_MPI_Comm());
    const int x0=m->OffsetX-g->ixoff, y0=m->OffsetY-g->iyoff;
    Tile t={m->OffsetX,m->OffsetY,m->OffsetX+m->NX,m->OffsetY+m->NY,0};
    Tile *tiles=allocate(n,sizeof(Tile));
    MPI_Allgather(&t,sizeof(Tile),MPI_BYTE,tiles,sizeof(Tile),MPI_BYTE,GA_MPI_Comm());
    int *sc=allocate(n,sizeof(int)), *rc=allocate(n,sizeof(int));
    int *sd=allocate(n,sizeof(int)), *rd=allocate(n,sizeof(int));
    int total=nx*ny-m->NX*m->NY+(surface ? used : 0);
    int *raw=allocate(total,sizeof(int)), *coord=allocate(total,sizeof(int));
    int *peer=allocate(total,sizeof(int));
    int k=0;
    for (int j=0; j<ny; ++j) for (int i=0; i<nx; ++i) {
        int x=x0+i, y=y0+j;
        if (x>=t.x0 && x<t.x1 && y>=t.y0 && y<t.y1) continue;
        raw[k]=j*nx+i;
        peer[k]=owner(tiles,n,x,y);
        coord[k++]=y*m->gNX+x;
    }
    if (surface) fixed_count=used;
    if (surface) for (int a=0; a<used; ++a) {
        int x=drains[a].x, y=drains[a].y;
        raw[k]=-1-a;
        peer[k]=owner(tiles,n,x,y);
        coord[k++]=y*m->gNX+x;
    }
    if (k!=total) fail("incorrect ghost bounds");
    for (k=0; k<total; ++k) sc[peer[k]]++;
    MPI_Alltoall(sc,1,MPI_INT,rc,1,MPI_INT,GA_MPI_Comm());
    for (int r=0; r<n; ++r) {
        sd[r]=p->nsend; p->nsend+=sc[r];
        rd[r]=p->nrecv; p->nrecv+=rc[r];
        p->nout+=sc[r]>0;
        p->nin+=rc[r]>0;
    }
    p->out=allocate(p->nout,sizeof(Peer));
    p->in=allocate(p->nin,sizeof(Peer));
    p->requests=allocate(p->nout+p->nin,sizeof(MPI_Request));
    /* Preserve the original posting order, including self and zero fluxes. */
    for (int r=0, i=0, j=0; r<n; ++r) {
        if (sc[r]) p->out[i++]=(Peer){r,sc[r],sd[r]};
        if (rc[r]) p->in[j++]=(Peer){r,rc[r],rd[r]};
    }
    if (p->profile) {
        /* Every ghost is outside this tile. Only drains can target self. */
        p->remote_messages=p->nout-(sc[rank]>0);
        p->remote_values=p->nsend-sc[rank];
        p->self_drains=sc[rank];
        p->cross_drains=surface ? used-sc[rank] : 0;
    }
    p->src=allocate(total,sizeof(int));
    p->dst=allocate(p->nrecv,sizeof(int));
    p->send=allocate(total,sizeof(float));
    p->recv=allocate(p->nrecv,sizeof(float));
    int *next=allocate(n,sizeof(int)), *send_id=allocate(total,sizeof(int));
    for (k=0; k<total; ++k) {
        int r=peer[k], a=sd[r]+next[r]++;
        p->src[a]=raw[k];
        send_id[a]=coord[k];
    }
    MPI_Alltoallv(send_id,sc,sd,MPI_INT,p->dst,rc,rd,MPI_INT,GA_MPI_Comm());
    free(sc); free(rc); free(sd); free(rd);
    for (k=0; k<p->nrecv; ++k) {
        int x=p->dst[k]%m->gNX, y=p->dst[k]/m->gNX;
        if (x<t.x0 || x>=t.x1 || y<t.y0 || y>=t.y1) fail("incorrect owner");
        p->dst[k]=(y-y0)*nx+(x-x0);
    }
    free(send_id); free(next); free(raw); free(coord); free(peer); free(tiles);
}

/* At startup each ghost needs the value held by its owner. Reverse the
   subsurface delivery schedule, including diagonal and T-junction peers.
   The timed flux exchanges reuse this schedule in the forward direction. */
void tile_elevation(MAPSIZE *m, GA_Patch *g) {
    const int tag=1712, nx=g->NX;
    Plan *p=&halo[0];
    if (!p->out) setup(p,m,g,0);
    int q=0;
    for (int i=0; i<p->nout; ++i) {
        const Peer *r=p->out+i;
        MPI_Irecv(p->send+r->offset,r->count,MPI_FLOAT,r->rank,tag,GA_MPI_Comm(),p->requests+q++);
    }
    for (int k=0; k<p->nrecv; ++k) {
        int a=p->dst[k];
        p->recv[k]=g->patch[a/nx][a%nx];
    }
    for (int i=0; i<p->nin; ++i) {
        const Peer *r=p->in+i;
        MPI_Isend(p->recv+r->offset,r->count,MPI_FLOAT,r->rank,tag,GA_MPI_Comm(),p->requests+q++);
    }
    MPI_Waitall(q,p->requests,MPI_STATUSES_IGNORE);
    for (int k=0; k<p->nsend; ++k) {
        int a=p->src[k];
        g->patch[a/nx][a%nx]=p->send[k];
    }
}

void tile_accumulate(MAPSIZE *m, GA_Patch *g, int surface) {
    const int tag=1710+surface, nx=g->NX;
    Plan *p=&halo[surface];
    if (!p->out) setup(p,m,g,surface);
    if (p->nsend!=nx*g->NY-m->NX*m->NY+(surface ? used : 0))
        fail("changed drainage or tile topology");
    int q=0;
    for (int i=0; i<p->nin; ++i) {
        const Peer *r=p->in+i;
        MPI_Irecv(p->recv+r->offset,r->count,MPI_FLOAT,r->rank,tag,GA_MPI_Comm(),p->requests+q++);
    }
    for (int k=0; k<p->nsend; ++k) {
        int a=p->src[k];
        p->send[k]=a<0 ? drains[-a-1].q : g->patch[a/nx][a%nx];
    }
    for (int i=0; i<p->nout; ++i) {
        const Peer *r=p->out+i;
        MPI_Isend(p->send+r->offset,r->count,MPI_FLOAT,r->rank,tag,GA_MPI_Comm(),p->requests+q++);
    }
    if (p->profile) {
        double start=MPI_Wtime();
        MPI_Waitall(q,p->requests,MPI_STATUSES_IGNORE);
        p->wait+=MPI_Wtime()-start;
        ++p->calls;
    } else {
        MPI_Waitall(q,p->requests,MPI_STATUSES_IGNORE);
    }
    /* No timing-dependent arithmetic. Process peers in ascending rank order. */
    for (int k=0; k<p->nrecv; ++k) {
        int a=p->dst[k];
        g->patch[a/nx][a%nx]+=p->recv[k];
    }
    if (surface) used=0;
}

/* Count each off-rank payload once at its sender. Include dry time steps.
   Wait times are per-rank accumulated seconds inside MPI_Waitall only. */
static void report_plan(const Plan *p, int surface) {
    MPI_Comm comm=GA_MPI_Comm();
    unsigned long long sent[4]={p->calls*p->remote_messages,p->calls*p->remote_values,
                                p->calls*p->cross_drains,p->calls*p->self_drains};
    unsigned long long totals[4];
    double wait=p->wait, low, sum, high;
    MPI_Reduce(sent,totals,4,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,comm);
    MPI_Reduce(&wait,&low,1,MPI_DOUBLE,MPI_MIN,0,comm);
    MPI_Reduce(&wait,&sum,1,MPI_DOUBLE,MPI_SUM,0,comm);
    MPI_Reduce(&wait,&high,1,MPI_DOUBLE,MPI_MAX,0,comm);
    if (ParallelRank()==0) {
        int ranks=ParallelSize();
        printf("DHSVM_COMM type=%s ranks=%d calls=%llu offrank_messages=%llu "
               "offrank_floats=%llu offrank_bytes=%llu cross_drains=%llu self_drains=%llu "
               "wait_min_s=%.9f wait_mean_s=%.9f wait_max_s=%.9f\n",
               surface ? "surface" : "subsurface",ranks,p->calls,totals[0],
               totals[1],totals[1]*sizeof(float),totals[2],totals[3],low,sum/ranks,high);
        fflush(stdout);
    }
}

void tile_release(void) {
    for (int i=0; i<2; ++i) {
        Plan *p=&halo[i];
        if (p->profile) report_plan(p,i);
        free(p->out); free(p->in);
        free(p->src); free(p->dst); free(p->send); free(p->recv); free(p->requests);
        memset(p,0,sizeof(*p));
    }
    free(drains); drains=NULL; used=capacity=fixed_count=0;
}
