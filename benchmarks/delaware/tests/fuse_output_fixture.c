/* Capture the complete float vector just before GA's collective reduction. */
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "DHSVM/sourcecode/DHSVMChannel.h"
#include "DHSVM/sourcecode/cell_runs.h"
#include "DHSVM/sourcecode/vertical_totals.h"

#define TIMING_TASK_START(...)
#define TIMING_TASK_END(...)
#define ReportError(...) abort()
#define CELL_PARTITION 2
static int begin[] = {0,4}, columns[] = {0,2,3,4};
static int TotNumGap = 4;
CellIndex basin_index = {begin, columns};

typedef struct {
  float values[160], glacier, potential, canopy;
  int length, has_snow;
} Result;
static Result *current;

static void GA_Fgop(float *sums, int n, const char *operation)
{
  assert(n > 60 && n <= 160 && !strcmp(operation, "+") && !current->length);
  current->length = n;
  memcpy(current->values, sums, n * sizeof(float));
}

#include "reset.inc"
#define Aggregate before
#include "before.inc"
#undef Aggregate
#undef APPLY_MACRO
#include "after.inc"

static void run(int fused, Result results[3])
{
  MAPSIZE Map = {0};
  OPTIONSTRUCT Options = {0};
  TIMESTRUCT Time = {0};
  CHANNEL ChannelData = {0};
  AGGREGATED Total = {0};
  LAYER Soil = {0}, Veg = {0};
  VEGTABLE VType[2] = {0};
  TOPOPIX **TopoMap = NULL;
  VEGPIX v[5] = {0}, *VegMap[] = {v};
  SOILPIX s[5] = {0}, *SoilMap[] = {s};
  EVAPPIX e[5] = {0}, *EvapMap[] = {e};
  PRECIPPIX p[5] = {0}, *PrecipMap[] = {p};
  SNOWPIX snow[5] = {0}, *SnowMap[] = {snow};
  PIXRAD r[5] = {0}, *RadiationMap[] = {r};
  ROADSTRUCT roads[5] = {0}, *Network[] = {roads};
  CanopyGapStruct gaps[6][2] = {0};
  float sums[10][4] = {0}, *layers[2] = {sums[3], sums[4]};
  float values[5][4], *transpiration[5][2], roadarea;
  float order[] = {1e8f, 99, 1, -1e8f, 2};  /* Cancellation detects reordering. */
  float root[] = {.1f,.2f,.3f}, adjust[] = {1,.7f,.4f,1};
  int soils[] = {3, 2}, plants[] = {1, 2};
  int y = 0, x, step, k, j;
  Soil.MaxLayers = 3;
  Soil.NLayers = soils;
  Veg.MaxLayers = 2;
  Veg.NLayers = plants;
  Options.CanopyGapping = TRUE;
  Options.Infiltration = DYNAMIC;
  Map.NX = 5;
  Map.NY = 1;
  Map.AllCells = Map.NumCells = 4;
  Map.DX = Map.DY = 90;
  Time.Dt = 10800;
  VType[0].RootDepth = VType[1].RootDepth = root;
  Total.Evap.EPot = sums[0];
  Total.Evap.EAct = sums[1];
  Total.Evap.EInt = sums[2];
  Total.Evap.ESoil = layers;
  Total.Precip.IntRain = sums[5];
  Total.Precip.IntSnow = sums[6];
  Total.Soil.Moist = sums[7];
  Total.Soil.Perc = sums[8];
  Total.Soil.Temp = sums[9];
  Total.Veg.Type = gaps[5];

  for (step = 0; step < 3; ++step) {
    current = &results[step];
    if (step) ResetAggregate(&Soil, &Veg, &Total, &Options);
    for (k = 0; k < Map.NumCells; ++k) {
      x = columns[k];
      for (j = 0; j < 4; ++j) values[x][j] = .021f * (x + 2*j + 1 + step);
      v[x].Veg = 1 + (k % 2);
      v[x].Type = gaps[x];
      v[x].Gapping = 1;
      gaps[x][Opening].Qs = order[x];
      roads[x].Adjust = adjust;
      s[x].Soil = 1 + (k / 2);
      s[x].Depth = 1.5f;
      s[x].Moist = s[x].Temp = s[x].Perc = values[x];
      s[x].IExcess = values[x][0];
      e[x].ETot = order[x];
      e[x].EvapSoil = values[x][1];
      e[x].EAct = e[x].EPot = e[x].EInt = values[x];
      transpiration[x][0] = transpiration[x][1] = values[x];
      e[x].ESoil = transpiration[x];
      p[x].Precip = p[x].SnowFall = values[x][2];
      p[x].IntRain = p[x].IntSnow = values[x];
      snow[x].Qe = order[x];
      snow[x].Swq = snow[x].Outflow = values[x][3];
      snow[x].Glacier = values[x][0];
      snow[x].HasSnow = (step != 2 && x == 2);
      r[x].PixelNetShort = order[x];
      if (step) {
        /* MassEnergyBalance contributes to this same field before Aggregate. */
        Total.Rad.PixelNetShort += r[x].PixelNetShort;
        if (fused) {
#include "vertical.inc"
        }
      }
    }
    if (step) {
      /* Routing takes place after the vertical pass, before final aggregation. */
      s[2].IExcess = 0;
      s[4].ChannelInt = .01f * step;
      s[3].SatFlow = -.03f * step;
    }
    if (!fused) {
      before(&Map, &Options, TopoMap, &Soil, &Veg, VegMap, EvapMap, PrecipMap,
             RadiationMap, SnowMap, SoilMap, &Total, VType, Network, &ChannelData, &roadarea, Time.Dt);
    } else if (!step) {
#include "initial.inc"
    } else {
#include "routed.inc"
    }
    assert(s[4].ChannelInt == 0 && current->length);
    current->has_snow = Total.Snow.HasSnow;
    current->glacier = Total.Snow.Glacier;
    current->potential = Total.Evap.EPot[2];
    current->canopy = Total.CanopyWater;
  }
}

int main(void)
{
  Result stock[3] = {0}, fused[3] = {0};
  run(0, stock);
  run(1, fused);
  assert(stock[0].canopy > 0 && stock[1].has_snow && !stock[2].has_snow);
  assert(memcmp(stock, fused, sizeof stock) == 0);
  return 0;
}
