/* Use actual model types, discontiguous local rows and a deterministic reader. */
#include <assert.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "DHSVM/sourcecode/data.h"

#define NC_BYTE 1
#define BIN 2
#define NETCDF 3
#define OUTSIDEBASIN 0
#define LAI_WATER_MULTIPLIER 1.0f
#define ParallelRank() 1
#define ReportError(...) abort()
#define Global2Local(...) 0
#define GA_Fgop(...) ((void)0)
#define evalexpint(...) 0
#define GetVarName(id, layer, name) strcpy(name, "Shade.Factor")
#define GetVarNumberType(id, type) (*(type) = NC_BYTE)

static int reads, indices[96], live, month;
static void (*cleanup)(void);
static const char *fault;
static void Read2DMatrixData(const char *file, unsigned char *data, int type,
                             MAPSIZE *map, int index, const char *var, int record)
{
  char expected[64];
  sprintf(expected, "shadow.%02d.bin", month);
  assert(!strcmp(expected, file) && !strcmp(var, "Shade.Factor") && type == NC_BYTE);
  assert(index == record && reads < 96);
  indices[reads++] = index;
  for (int i = 0; i < map->NX * map->NY; ++i)
    data[i] = (unsigned char)(month * 87 + index * 19 + i * 57);
}
#define Read2DMatrix(f, a, t, m, i, v, r) (Read2DMatrixData(f, (unsigned char *)(a), t, m, i, v, r), 0)
#define InitNewMonth stock
#include "before.inc"
#undef InitNewMonth

static void *allocate(size_t count, size_t bytes)
{
  if (!strcmp(fault, "allocation")) return NULL;
  ++live;
  return calloc(count, bytes);
}
static void release(void *p)
{
  if (p) --live;
  free(p);
}
static int register_cleanup(void (*fn)(void))
{
  assert(!cleanup);
  cleanup = fn;
  return !strcmp(fault, "cleanup");
}
#define atexit register_cleanup
#define calloc allocate
#define free release
#include "after.inc"

int main(int argc, char **argv)
{
  int steps = atoi(argv[1]), reference_indices[96];
  fault = argc > 2 ? argv[2] : "";
  TIMESTRUCT time = {0};
  MAPSIZE map = {0};
  OPTIONSTRUCT options = {0};
  TOPOPIX top[3][5] = {0}, *topo[] = {top[0], top[1], top[2]};
  float lai = 0, maxint = 0, fraction = 1, monthly[12], *months = monthly;
  VEGPIX cell = {0}, *vegrow = &cell, **veg = &vegrow;
  VEGTABLE type = {0};
  unsigned char bytes[96][3][8], reference[96][3][8], *rows[96][3], **planes[96];
  for (int i = 0; i < steps; ++i) {
    planes[i] = rows[i];
    for (int j = 0; j < 3; ++j) rows[i][j] = bytes[i][j];
  }
  map.NX = 5; map.NY = 3; map.OffsetX = 90; map.OffsetY = 12;
  time.NDaySteps = steps; time.Dt = 86400 / steps;
  strcpy(options.ShadingDataPath, "shadow");
  strcpy(options.ShadingDataExt, "bin");
  top[0][0].Mask = 1;
  cell.Veg = 1; cell.LAI = &lai; cell.MaxInt = &maxint;
  cell.Fract = &fraction; cell.LAIMonthly = &months;
  type.NVegLayers = 1;
#define RUN(fn) fn(&time, &options, &map, topo, NULL, planes, NULL, 0, &type, 0, NULL, NULL, &veg)
  time.Current.Month = 1;
  monthly[0] = 12;
  RUN(InitNewMonth);
  assert(!reads && !live && !cleanup && lai == 12);
  options.Shading = TRUE;
  if (!strcmp(fault, "size")) map.NX = INT_MAX;
  if (!strcmp(fault, "month")) time.Current.Month = 13;
  if (map.NX != 5 || time.Current.Month != 1) {
    RUN(InitNewMonth);
    return 2;
  }
  /* Startup and first step revisit April, then two full calendar cycles. */
  for (int visit = 0; visit <= 24; ++visit) {
    month = 1 + ((visit ? visit - 1 : 0) + 3) % 12;
    time.Current.Month = month;
    monthly[month - 1] = (float)(visit + 1);
    reads = 0;
    memset(bytes, 0xcc, sizeof(bytes));
    RUN(stock);
    assert(reads == steps);
    memcpy(reference_indices, indices, sizeof(indices));
    memcpy(reference, bytes, sizeof(bytes));
    reads = 0;
    memset(bytes, 0xcc, sizeof(bytes));
    lai = maxint = 0;
    if (visit == 1) {
      if (!strcmp(fault, "offset")) ++map.OffsetX;
      if (!strcmp(fault, "path")) options.ShadingDataPath[0] = 'X';
      if (!strcmp(fault, "timestep")) ++time.Dt;
    }
    RUN(InitNewMonth);
    int first = visit == 0 || (visit >= 2 && visit <= 12);
    assert(reads == (first ? steps : 0));
    assert(!memcmp(indices, reference_indices, reads * sizeof(int)));
    assert(!memcmp(reference, bytes, sizeof(bytes)));
    assert(lai == visit + 1 && maxint == lai);
    assert(live == (visit == 0 ? 1 : visit < 12 ? visit : 12));
  }
  assert(cleanup);
  cleanup();
  assert(live == 0);
  return 0;
}
