/* PNNL grid, channel and routing functions with single-rank I/O and MPI stubs. */
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "DHSVM/sourcecode/DHSVMChannel.h"
#include "DHSVM/sourcecode/cell_runs.h"

static int barriers, gathers, probes;
#define OUTSIDEBASIN 0
#define GA_Error(...) abort()
#define ReportError(...) abort()
#define error_handler(...) abort()
#define ParallelBarrier() (++barriers)
#define ParallelRank() 1
#define ChannelGatherLateralInflow(net, ga) (++gathers)
#define SPrintDate(day, text) ((text)[0] = 0)
#define IsEqualTime(a, b) 0
#define channel_save_outflow_text(...) abort()
#define channel_save_outflow_text_cplmt(...) abort()

#include "routing.inc"
#define RouteChannel stock_route
#define ChannelCulvertFlow stock_culvert
#include "stock.inc"
#undef ChannelCulvertFlow
#undef RouteChannel

static int counted_lookup(ChannelMapPtr **map, int x, int y)
{
  ++probes;
  return channel_grid_has_channel(map, x, y);
}

#define channel_grid_has_channel counted_lookup
#include "cached.inc"
#undef channel_grid_has_channel

enum { NX = 5, NY = 4, STEPS = 2 };
enum { SPARSE, ZERO_LOCAL, ROADS, HEAT, NO_NETWORK };
static int begin[NY+1], columns[NY*NX];
CellIndex basin_index = {begin, columns};

typedef struct {
  float water[NY][NX][3], flow[4][5], to_channel, returned;
} Snapshot;

static void run(int mode, int cached, Snapshot *output)
{
  const int active[NY][NX] = {{0,1,1,0,1}, {0,0,0,0,0}, {1,0,1,1,1}, {1,1,0,1,1}};
  MAPSIZE map = {0};
  TIMESTRUCT time = {0};
  OPTIONSTRUCT options = {0};
  TOPOPIX topo[NY][NX] = {0}, *topo_rows[NY];
  SOILPIX soil[NY][NX] = {0}, *soil_rows[NY];
  SNOWPIX snow[NY][NX] = {0}, *snow_rows[NY];
  AGGREGATED total = {0};
  CHANNEL data = {0};
  Channel net[4] = {0};
  ChannelMapRec entries[8] = {0};
  /* Stream and road maps are indexed [x][y], unlike the land state. */
  ChannelMapPtr stream[NX][NY] = {0}, road[NX][NY] = {0};
  ChannelMapPtr *stream_cols[NX], *road_cols[NX];
  int (*previous)[2] = NULL;
  int x, y, i, step;
  map.NX = NX;
  map.NY = NY;
  map.DX = 90;
  map.DY = 75;
  time.Dt = 10800;
  options.StreamTemp = mode == HEAT;
  for (y = 0; y < NY; ++y) {
    topo_rows[y] = topo[y];
    soil_rows[y] = soil[y];
    snow_rows[y] = snow[y];
    begin[y] = map.NumCells;
    for (x = 0; x < NX; ++x)
      if ((topo[y][x].Mask = active[y][x])) columns[map.NumCells++] = x;
  }
  begin[NY] = map.NumCells;
  for (x = 0; x < NX; ++x) {
    stream_cols[x] = stream[x];
    road_cols[x] = road[x];
  }
  for (i = 0; i < 4; ++i) {
    net[i].order = i == 1 ? 2 : 1;
    net[i].K = .002f;
    net[i].X = .125f;
  }
  net[0].next = net[0].outlet = &net[1];
  net[2].next = &net[3];
  for (i = 0; i < 8; ++i) {
    entries[i].length = 2 + i;
    entries[i].channel = &net[i / 2];
  }
  if (mode != NO_NETWORK) {
    data.streams = net;
    data.stream_map = stream_cols;
    stream[2][1] = &entries[0]; /* Inactive row must never enter the cache. */
    if (mode != ZERO_LOCAL) {
      stream[4][0] = &entries[0];
      stream[0][2] = &entries[1];
      entries[1].next = &entries[2]; /* Two segments share this cell. */
      stream[1][3] = &entries[3];
    }
  }
  if (mode == ROADS) {
    data.roads = &net[2];
    data.road_map = road_cols;
    road[1][0] = &entries[4];
    road[4][0] = &entries[5]; /* Culvert into a channel. */
    road[4][3] = &entries[6];
    road[2][2] = &entries[7]; /* Culvert returning to the surface. */
    entries[5].sink = entries[7].sink = 1;
  }
  for (step = 0; step < STEPS; ++step) {
    Snapshot *out = &output[step];
    channel_step_initialize_network(data.streams);
    channel_step_initialize_network(data.roads);
    for (y = 0; y < NY; ++y) {
      for (x = 0; x < NX; ++x) {
        soil[y][x].IExcess = .0031f * (x + 2*y + 1) * (1 + 2*step);
        snow[y][x].Outflow = (step + x + y) % 2 ? .0007f : .35f;
      }
    }
    barriers = gathers = probes = 0;
    (cached ? RouteChannel : stock_route)(&data, &time, &map, topo_rows, soil_rows,
        &total, &options, NULL, NULL, NULL, 0, 0, snow_rows);
    assert(gathers == (mode != NO_NETWORK) + (mode == ROADS));
    assert(barriers == (!cached || mode == ROADS || mode == HEAT));
    if (cached && (mode == SPARSE || mode == ZERO_LOCAL)) {
      assert(data.stream_cells && data.nstream_cells == (mode == SPARSE ? 3 : 0));
      if (step == 0) {
        previous = data.stream_cells;
        assert(probes == map.NumCells);
      } else {
        assert(data.stream_cells == previous && probes == 0);
      }
      if (mode == SPARSE) {
        const int expected[][2] = {{4,0}, {0,2}, {1,3}};
        assert(memcmp(expected, data.stream_cells, sizeof expected) == 0);
      }
    } else {
      assert(data.stream_cells == NULL && data.nstream_cells == 0);
    }
    if (mode == ROADS) {
      assert(total.CulvertReturnFlow > 0 && total.CulvertToChannel > 0);
      assert(soil[0][1].RoadInt > 0);
    }
    for (y = 0; y < NY; ++y)
      for (x = 0; x < NX; ++x) {
        out->water[y][x][0] = soil[y][x].IExcess;
        out->water[y][x][1] = soil[y][x].ChannelInt;
        out->water[y][x][2] = soil[y][x].RoadInt;
      }
    out->to_channel = total.CulvertToChannel;
    out->returned = total.CulvertReturnFlow;
    for (i = 0; i < 4; ++i) {
      out->flow[i][0] = net[i].lateral_inflow;
      out->flow[i][1] = net[i].melt;
      out->flow[i][2] = net[i].inflow;
      out->flow[i][3] = net[i].outflow;
      out->flow[i][4] = net[i].storage;
    }
  }
  if (mode == SPARSE) assert(output[0].flow[0][0] < output[1].flow[0][0]);
  if (mode == ZERO_LOCAL) assert(output[1].flow[0][0] == 0);
  free(data.stream_cells);
}

int main(void)
{
  int mode;
  for (mode = SPARSE; mode <= NO_NETWORK; ++mode) {
    Snapshot stock[STEPS] = {0}, cached[STEPS] = {0};
    run(mode, 0, stock);
    run(mode, 1, cached);
    assert(memcmp(stock, cached, sizeof stock) == 0);
  }
  return 0;
}
