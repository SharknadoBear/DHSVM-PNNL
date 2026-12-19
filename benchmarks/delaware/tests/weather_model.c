/* Compile once with PNNL and once with weather.patch. The harness substitutes
   a single GA rank and records weights and physical fields in binary. */
#undef NDEBUG
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include "constants.h"
#include "functions.h"
#include "ParallelDHSVM.h"
#include "rad.h"

#define NX_TEST 9
#define NY_TEST 7
#define NS_TEST 13
unsigned char OUTSIDEBASIN = 0;
float MINELEV = 0;
static int elevations, file_checks;

int ParallelRank(void) { return 0; }
void ParallelBarrier(void) {}
void GA_Fgop(float *values, int n, char *op) { ++elevations; }
void GA_Igop(int *values, int n, char *op) { ++file_checks; }
void Local2Global(MAPSIZE *m, int x, int y, int *gx, int *gy) {
  *gx = x + m->OffsetX;
  *gy = y + m->OffsetY;
}
int Global2Local(MAPSIZE *m, int gx, int gy, int *x, int *y) {
  *x = gx - m->OffsetX;
  *y = gy - m->OffsetY;
  return *x >= 0 && *x < m->NX && *y >= 0 && *y < m->NY;
}
void ReportError(const char *message, int code) {
  fprintf(stderr, "%d %s\n", code, message);
  exit(code);
}
float SatVaporPressure(float t) { return 600 + t; }
float CalcSnowAlbedo(float t, unsigned short last, SNOWPIX *snow, int steps) {
  abort(); /* This test has no pre-existing snow. */
}
void SeparateRadiation(float total, float index, float *beam, float *diffuse) {
  abort(); /* Station interpolation already has direct and diffuse fields. */
}

static void example(FILE *f, int mode, int k, int empty)
{
  int locations[NS_TEST][2] = {{0,0}, {2,0}, {0,2}, {2,2}, {5,4}, {5,4}, {5,6},
                                {7,4}, {7,6}, {11,0}, {-4,0}, {40,40}, {0,6}};
  static METLOCATION stations[NS_TEST];
  static TOPOPIX cells[NY_TEST][NX_TEST];
  TOPOPIX *topo[NY_TEST];
  float factors[NY_TEST][NX_TEST], *rows[NY_TEST], **wind[] = {rows};
  int i, x, y, pass;
  OPTIONSTRUCT opt = {0};
  MAPSIZE map = {0};
#ifdef SPARSE_TEST
  METWEIGHTS weights = {0};
#else
  uchar ***weights = NULL;
#endif
  memset(stations, 0, sizeof(stations));
  map.NX = NX_TEST;
  map.NY = NY_TEST;
  map.gNX = map.gNY = 100;
  map.OffsetX = 15;
  map.OffsetY = 10;
  opt.Interpolation = mode;
  opt.GRIDMET = TRUE;
  opt.CressStations = k;
  opt.CressRadius = 4;
  opt.PrecipType = STATION;
  for (y = 0; y < map.NY; ++y) {
    topo[y] = cells[y];
    rows[y] = factors[y];
    for (x = 0; x < map.NX; ++x) {
      topo[y][x].Mask = !empty && (x + y) % 5 != 4;
      topo[y][x].Dem = 40 + 10 * y + x;
      rows[y][x] = 2 + x * 0.1f + y * 0.3f;
    }
  }
  for (i = 0; i < NS_TEST; ++i) {
    METLOCATION *s = &stations[i];
    Local2Global(&map, locations[i][0], locations[i][1], &s->Loc.E, &s->Loc.N);
    strcpy(s->MetFile.FileName, "sample.met");
    s->IsWindModelLocation = i == 0;
    s->PrismCurrent = 1 + i;
    s->Data.Tair = 0.7f * i - 2.5f;
    s->Data.TempLapse = -0.0065f;
    s->Data.Rh = 30.4f + 2 * i;
    s->Data.Wind = 0.2f * (1 + i);
    s->Data.WindDirection = 1;
    s->Data.Lin = 20.3f + i;
    s->Data.Sin = 32.1f + i;
    s->Data.SinBeamObs = 21.7f + i;
    s->Data.SinDiffuseObs = 10.4f;
    s->Data.Precip = 0.0031f * (i + 1);
    s->Data.PrecipLapse = 0.001f;
    s->Data.Snow = 0.002f * i;
    s->Data.Rain = s->Data.Precip - s->Data.Snow;
  }

  elevations = file_checks = 0;
  InitInterpolationWeights(&map, &opt, topo, &weights, stations, NS_TEST);
#ifdef SPARSE_TEST
  assert(elevations == 1);
  assert(file_checks == (mode == VARCRESS));
  assert((weights.offset != NULL) == (mode == VARCRESS));
  if (weights.offset) assert(weights.offset[0] == 0);
#endif
  for (i = 0; i < NS_TEST; ++i) {
    METLOCATION *s = &stations[i];
    fwrite(&s->localuse, sizeof(s->localuse), 1, f);
    fwrite(&s->Elev, sizeof(s->Elev), 1, f);
#ifdef SPARSE_TEST
    if (weights.offset) assert((s->MetFile.FilePtr != NULL) == s->localuse);
#endif
    if (s->MetFile.FilePtr) fclose(s->MetFile.FilePtr);
  }
  if (!empty) assert(stations[0].localuse);

  for (y = 0; y < map.NY; ++y) {
    for (x = 0; x < map.NX; ++x) {
#ifdef SPARSE_TEST
      uchar expanded[NS_TEST] = {0};
      const METWEIGHTS *query = &weights;
      if (weights.offset) {
        size_t c = (size_t)y * map.NX + x;
        size_t start = weights.offset[c], end = weights.offset[c+1];
        assert(end >= start && end - start <= (size_t)k);
        assert((end > start) == (topo[y][x].Mask != 0));
        for (; start < end; ++start) {
          METCONTRIB item = weights.entry[start];
          assert(item.station >= 0 && item.station < NS_TEST && item.weight);
          assert(!expanded[item.station]);
          expanded[item.station] = item.weight;
        }
      } else memcpy(expanded, weights.dense[y][x], sizeof(expanded));
      fwrite(expanded, 1, NS_TEST, f);
#else
      uchar *query = weights[y][x];
      fwrite(query, 1, NS_TEST, f);
#endif
      if (!topo[y][x].Mask) continue;
      for (pass = 0; pass < 3; ++pass) {
        PIXRAD rad = {0};
        PRECIPPIX p = {0};
        VEGPIX veg = {0};
        SNOWPIX snow = {0};
        PIXMET met;
        snow.Ts = 2;
        snow.Tr = -1;
        opt.WindSource = pass == 1 ? MODEL : STATION;
        opt.PrecipSepr = pass == 1;
        opt.Prism = pass == 2;
        opt.Shading = pass == 2;
        met = MakeLocalMetData(y, x, &map, 0, 24, &opt, NS_TEST, stations,
                               query, cells[y][x].Dem, &rad, &p, NULL, NULL, rows,
                               &snow, NULL, &veg, NULL, wind, NULL, NULL,
                               0.0f, 0, 4, 0.75f, 45, 100, 0.5f);
        fwrite(&met, sizeof(met), 1, f);
        fwrite(&p.Precip, sizeof(float), 1, f);
        fwrite(&p.RainFall, sizeof(float), 1, f);
        fwrite(&p.SnowFall, sizeof(float), 1, f);
      }
    }
  }
#ifdef SPARSE_TEST
  free(weights.offset);
  free(weights.entry);
  uchar ***dense = weights.dense;
#else
  uchar ***dense = weights;
#endif
  if (dense) {
    for (y = 0; y < map.NY; ++y) {
      for (x = 0; x < map.NX; ++x) free(dense[y][x]);
      free(dense[y]);
    }
    free(dense);
  }
}

int main(void)
{
  FILE *f = fopen("results.bin", "wb");
  assert(f);
  example(f, VARCRESS, 2, 0);
  example(f, VARCRESS, 3, 0);
  example(f, VARCRESS, NS_TEST + 1, 0);
  example(f, VARCRESS, 3, 1);
  example(f, NEAREST, 3, 0);
  example(f, INVDIST, 3, 0);
  return fclose(f);
}
