/* One local active pixel, one masked pixel, a simulated second rank
 * and a three-segment network with a recorded internal reach. */
#include <stdlib.h>
#include "functions.h"
#include "constants.h"
#include "budget.h"

unsigned char OUTSIDEBASIN = 0;
int TotNumGap = 0;

void GA_Error(char *message, int code)
{
  fprintf(stderr, "%s (%d)\n", message, code);
  exit(2);
}

void ReportError(const char *message, int code)
{
  fprintf(stderr, "%s (%d)\n", message, code);
  exit(3);
}

int GA_Nodeid(void) { return 0; }

void GA_Dgop(double *a, int n, char *op)
{
  int i;
  if (strcmp(op, "+") || n != DB_COUNT)
    exit(4);
  for (i = 0; i < n; ++i)
    a[i] *= 2.0;
}

void GA_Fgop(float *a, int n, char *op)
{
  int i;
  if (strcmp(op, "+"))
    exit(5);
  for (i = 0; i < n; ++i)
    a[i] *= 2.0f;
}

int main(void)
{
  MAPSIZE map = {0};
  TIMESTRUCT time = {0};
  LAYER layers = {0};
  OPTIONSTRUCT options = {0};
  AGGREGATED total = {0};
  TOPOPIX topo[2] = {{0}}, *top = topo;
  VEGPIX cover[2] = {{0}}, *veg = cover;
  VEGTABLE table = {0};
  PRECIPPIX precipitation[2] = {{0}}, *rain = precipitation;
  SNOWPIX snowpack[2] = {{0}}, *snow = snowpack;
  EVAPPIX evaporation[2] = {{0}}, *evap = evaporation;
  SOILPIX ground[2] = {{0}}, *soil = ground;
  ROADSTRUCT paths[2] = {{0}}, *net = paths;
  PIXRAD radiation[2] = {{0}}, *rad = radiation;
  CHANNEL channels = {0};
  Channel r[3] = {{0}};
  float dummy[2] = {0}, *dummy_row = dummy;
  float sink[2] = {0}, *sink_row = sink;
  float depth = 0.5f, moist[2] = {0.5f, 0.25f}, adjust[2] = {0.5f, 1.f};
  float liquid = 0.0625f, ice = 0.125f, road_area = 0;
  int n = 1, iter;

  map.NX = 2;
  map.NY = 1;
  map.AllCells = 2;
  map.DX = 2;
  map.DY = 4;
  top->Mask = 1;
  precipitation[1].Precip = 999;
  layers.NLayers = &n;
  layers.MaxLayers = 1;
  veg->Veg = soil->Soil = 1;
  table.RootDepth = &depth;
  soil->Depth = 1.5f;
  soil->Moist = moist;
  net->Adjust = adjust;
  rain->IntRain = &liquid;
  rain->IntSnow = &ice;
  soil->IExcess = 0.125f;
  soil->DetentionStorage = 0.0625f;
  soil->SatFlow = -0.0625f;
  snow->Swq = 0.25f;
  soil->Temp = soil->Perc = dummy;
  evap->EPot = evap->EAct = evap->EInt = dummy;
  evap->ESoil = &dummy_row;

  channels.streams = &r[0];
  r[0].next = r[0].outlet = &r[1];
  r[1].next = &r[2];
  r[0].id = 10; r[1].id = 20; r[2].id = 30;
  r[0].record = r[1].record = 1;
  r[0].record_name = "USGS_01463500";
  r[1].record_name = "USGS_01474500";
  r[0].storage = 2; r[1].storage = 4; r[2].storage = 1;
  time.Current.Year = 2013;
  time.Current.Month = 4;
  time.Current.Day = 1;
  time.NTotalSteps = 2;
  time.Dt = 10800;
  for (iter = 0; iter <= 2; ++iter) {
    memset(&total, 0, sizeof total);
    total.Evap.EPot = total.Evap.EAct = total.Evap.EInt = sink;
    total.Evap.ESoil = &sink_row;
    total.Precip.IntRain = total.Precip.IntSnow = sink;
    total.Soil.Moist = total.Soil.Perc = total.Soil.Temp = sink;
    if (iter == 1) {
      rain->Precip = 5.f / 16;
      evap->ETot = 1.f / 16;
      snow->VaporMassFlux = -0.5f / 16;
      snow->CanopyVaporMassFlux = 0.5f / 16;
      soil->IExcess += 1.f / 16;
      soil->ChannelInt = 3.f / 16;
      r[0].lateral_inflow = 3;
      r[0].outflow = 1.2345678f;
      r[1].storage += 1;
      r[1].outflow = 1.25f;
      r[2].outflow = 0.75f;
    } else if (iter == 2) {
      time.Step = 1;
      time.Current.Hour = 3;
      rain->Precip = evap->ETot = 0;
      snow->VaporMassFlux = snow->CanopyVaporMassFlux = 0;
      r[0].lateral_inflow = 0.25f; /* intentional transfer discrepancy */
      r[0].outflow = r[1].outflow = 0;
      r[2].outflow = 0.25f;
    }
    dhsvm_budget(iter == 0, "./", &time, &map, &channels, &top, &layers,
                 &soil, &layers, &veg, &table, &net, &evap, &rain, &snow);
    if (iter == 1 && soil->ChannelInt != 3.f / 16)
      return 7;
    Aggregate(&map, &options, &top, &layers, &layers, &veg, &evap, &rain,
              &rad, &snow, &soil, &total, &table, &net, &channels, &road_area, time.Dt);
    if (soil->ChannelInt != 0)
      return 6;
  }
  return 0;
}
