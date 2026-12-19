/* Independent hydrology audit for the road-free Delaware network.
 * Installed only in paired diagnostic builds of the GA and tiled models.
 * All sums use double precision. The underlying model state remains float. */
#ifndef DHSVM_DELAWARE_BUDGET_H
#define DHSVM_DELAWARE_BUDGET_H

#include <math.h>
#include <stdio.h>
#include <string.h>
#include <ga.h>
#include "DHSVMChannel.h"

enum {
  DB_PRECIP, DB_ET, DB_SNOW_VAPOR, DB_CANOPY_VAPOR,
  DB_SOIL, DB_SATFLOW, DB_SURFACE, DB_DETENTION, DB_CANOPY, DB_SWE,
  DB_TRANSFER, DB_CELLS, DB_COUNT
};

static inline void dhsvm_budget_cell(double *b, int nsoil, int nveg,
                                    const SOILPIX *soil, const VEGTABLE *veg,
                                    const ROADSTRUCT *network,
                                    const EVAPPIX *evap, const PRECIPPIX *rain,
                                    const SNOWPIX *snow)
{
  double roots = 0.0, water = 0.0;
  int i;
  for (i = 0; i < nsoil; ++i) {
    double dz = veg->RootDepth[i];
    roots += dz;
    water += dz * soil->Moist[i] * network->Adjust[i];
  }
  water += (soil->Depth - roots) * soil->Moist[nsoil] * network->Adjust[nsoil];
  b[DB_SOIL] += water;
  /* Signed saturated flow enters the next vertical balance. */
  b[DB_SATFLOW] += soil->SatFlow;
  b[DB_SURFACE] += soil->IExcess;
  b[DB_DETENTION] += soil->DetentionStorage;
  for (i = 0; i < nveg; ++i)
    b[DB_CANOPY] += (double)rain->IntRain[i] + rain->IntSnow[i];
  b[DB_SWE] += snow->Swq;
  b[DB_PRECIP] += rain->Precip;
  b[DB_ET] += evap->ETot;
  b[DB_SNOW_VAPOR] += snow->VaporMassFlux;
  b[DB_CANOPY_VAPOR] += snow->CanopyVaporMassFlux;
  b[DB_TRANSFER] += soil->ChannelInt;
  b[DB_CELLS] += 1.0;
}

static inline FILE *dhsvm_budget_file(const char *path, const char *name)
{
  char filename[BUFSIZE + 32];
  FILE *file;
  /* Like InitDump, the model supplies a directory including its separator. */
  if (strlen(path) + strlen(name) >= sizeof filename)
    GA_Error("Budget output path too long", 1);
  strcpy(filename, path);
  strcat(filename, name);
  file = fopen(filename, "w");
  if (!file)
    GA_Error("Cannot create hydrology diagnostic", 1);
  return file;
}

/* Collectively called before Aggregate clears ChannelInt. The first call
 * sets the storage baseline and writes only headers. This separate pass
 * visits owned active cells in raster order, independent of decomposition. */
static inline void dhsvm_budget(int initial, const char *path,
                               const TIMESTRUCT *time, const MAPSIZE *map,
                               const CHANNEL *channels, TOPOPIX **topo,
                               const LAYER *soils, SOILPIX **soil,
                               const LAYER *vegetation, VEGPIX **veg,
                               const VEGTABLE *vtype, ROADSTRUCT **network,
                               EVAPPIX **evap, PRECIPPIX **rain, SNOWPIX **snow)
{
  static FILE *budget, *outlets;
  static double old_land, old_channel;
  static int next_step;
  const DATE *now = &time->Current;
  const Channel *seg;
  double b[DB_COUNT] = {0}, land, channel = 0.0, lateral = 0.0, outlet = 0.0;
  double cell_area = (double)map->DX * map->DY;
  double dl, dc, atmosphere, land_err, stream_err, transfer_err, total_err;
  int i, x, y;

  for (y = 0; y < map->NY; ++y) {
    for (x = 0; x < map->NX; ++x) {
      if (!INBASIN(topo[y][x].Mask))
        continue;
      int v = veg[y][x].Veg - 1;
      dhsvm_budget_cell(b, soils->NLayers[soil[y][x].Soil - 1],
                        vegetation->NLayers[v], &soil[y][x], &vtype[v],
                        &network[y][x], &evap[y][x], &rain[y][x], &snow[y][x]);
    }
  }
  GA_Dgop(b, DB_COUNT, "+");
  if (GA_Nodeid() != 0)
    return;
  if (b[DB_CELLS] != map->AllCells || map->AllCells <= 0 || !(cell_area > 0))
    GA_Error("Budget active cell count or area mismatch", 1);
  if (!channels->streams || channels->roads)
    GA_Error("Budget requires a stream network without roads", 1);

  for (i = 0; i < DB_CELLS; ++i) {
    b[i] *= cell_area;
    if (!isfinite(b[i]))
      GA_Error("Nonfinite land budget", i + 1);
  }
  land = b[DB_SOIL] + b[DB_SATFLOW] + b[DB_SURFACE] +
         b[DB_DETENTION] + b[DB_CANOPY] + b[DB_SWE];

  /* All ranks have complete replicated reach state. Count the root's copy
   * once. Internal flow and recorded gauge flow are not extra basin losses. */
  for (seg = channels->streams; seg; seg = seg->next) {
    channel += seg->storage;
    if (!initial) {
      lateral += seg->lateral_inflow;
      if (!seg->outlet)
        outlet += seg->outflow;
      if (!isfinite(seg->outflow))
        GA_Error("Nonfinite reach outflow", seg->id);
    }
  }
  if (!isfinite(channel) || !isfinite(lateral))
    GA_Error("Nonfinite stream budget", 1);

  if (initial) {
    if (budget || time->Step != 0)
      GA_Error("Unexpected initial budget call", 1);
    old_land = land;
    old_channel = channel;
    next_step = 0;
    budget = dhsvm_budget_file(path, "Budget.csv");
    outlets = dhsvm_budget_file(path, "Outlets.csv");
    fputs("timestamp,step,dt_s,active_cells,area_m2,precip_m3,et_m3,"
          "snow_vapor_m3,canopy_vapor_m3,soil_m3,satflow_m3,surface_m3,"
          "detention_m3,canopy_m3,swe_m3,land_storage_m3,delta_land_m3,"
          "land_to_channel_m3,lateral_inflow_m3,channel_storage_m3,"
          "delta_channel_m3,outlet_m3,land_residual_m3,channel_residual_m3,"
          "transfer_residual_m3,combined_residual_m3", budget);
    fputs("timestamp,step", outlets);
    for (seg = channels->streams; seg; seg = seg->next) {
      if (seg->record) {
        if (!seg->record_name || !*seg->record_name ||
            strpbrk(seg->record_name, ",\"\r\n"))
          GA_Error("Missing or invalid gauge name", seg->id);
        fprintf(budget, ",%s", seg->record_name);
      }
      if (!seg->outlet)
        fprintf(outlets, ",reach_%u", (unsigned)seg->id);
    }
  } else {
    if (!budget || time->Step != next_step || next_step >= time->NTotalSteps)
      GA_Error("Unexpected budget time step", time->Step + 1);
    ++next_step;
    dl = land - old_land;
    dc = channel - old_channel;
    old_land = land;
    old_channel = channel;
    atmosphere = b[DB_PRECIP] + b[DB_SNOW_VAPOR] + b[DB_CANOPY_VAPOR] - b[DB_ET];
    land_err = dl + b[DB_TRANSFER] - atmosphere;
    stream_err = dc + outlet - lateral;
    transfer_err = lateral - b[DB_TRANSFER];
    total_err = dl + dc + outlet - atmosphere;
    fprintf(budget, "%04d-%02d-%02dT%02d:%02d:%02d,%d,%d,%d,%.17g",
            now->Year, now->Month, now->Day, now->Hour, now->Min, now->Sec,
            next_step, time->Dt, map->AllCells, cell_area * map->AllCells);
    fprintf(outlets, "%04d-%02d-%02dT%02d:%02d:%02d,%d",
            now->Year, now->Month, now->Day, now->Hour, now->Min, now->Sec,
            next_step);
    for (i = DB_PRECIP; i <= DB_SWE; ++i)
      fprintf(budget, ",%.17g", b[i]);
    fprintf(budget, ",%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,"
                    "%.17g,%.17g,%.17g,%.17g",
            land, dl, b[DB_TRANSFER], lateral, channel, dc, outlet,
            land_err, stream_err, transfer_err, total_err);
    for (seg = channels->streams; seg; seg = seg->next) {
      if (seg->record)
        fprintf(budget, ",%.17g", (double)seg->outflow);
      if (!seg->outlet)
        fprintf(outlets, ",%.17g", (double)seg->outflow);
    }
  }
  fputc('\n', budget);
  fputc('\n', outlets);
  /* Keep pending audit data out of the timed model-wide fflush(NULL). */
  if (fflush(budget) || fflush(outlets) || ferror(budget) || ferror(outlets))
    GA_Error("Cannot write hydrology diagnostic", 1);
  if (!initial && next_step == time->NTotalSteps) {
    int rc = fclose(budget);
    if (fclose(outlets) || rc)
      GA_Error("Cannot flush hydrology diagnostic", 1);
    budget = outlets = NULL;
  }
}

#endif
