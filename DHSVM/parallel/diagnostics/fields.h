/* Optional cell-wise snapshots, kept outside the hydrology wall clock.
   One record per active cell. Domains must have three root layers. */
#ifndef DHSVM_FIELDS_H
#define DHSVM_FIELDS_H
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <ga.h>

static void snapshot(const char *path, const TIMESTRUCT *time, const MAPSIZE *map,
                     TOPOPIX **topo, const LAYER *soil, SOILPIX **smap,
                     const LAYER *veg, VEGPIX **vmap, PRECIPPIX **rain, SNOWPIX **snow)
{
  const DATE *now=&time->Current;
  const char *dates=getenv("DHSVM_SNAPSHOTS");
  if (!dates || !*dates) return;
  char date[24], name[BUFSIZE+64];
  snprintf(date,sizeof date,"%04d%02d%02d%02d",now->Year,now->Month,now->Day,now->Hour);
  const char *p=dates;
  while (strncmp(p,date,10) || (p[10] && p[10]!=',')) {
    p=strchr(p,',');
    if (!p) return;
    ++p;
  }
  if (snprintf(name,sizeof name,"%sfields-%s-r%06d.bin",path,date,GA_Nodeid()) >= sizeof name)
    GA_Error("Snapshot path too long",1);
  FILE *file=fopen(name,"wb");
  if (!file || sizeof(float)!=4) GA_Error("Cannot write binary snapshot",1);
  int count=0;
  for (int y=0; y<map->NY; ++y) for (int x=0; x<map->NX; ++x) {
    if (!INBASIN(topo[y][x].Mask)) continue;
    const SOILPIX *cell=&smap[y][x];
    if (soil->NLayers[cell->Soil-1]!=3) GA_Error("Snapshot requires 3 soil layers",1);
    uint32_t global=(y+map->OffsetY)*map->gNX+x+map->OffsetX;
    float values[10]={cell->Moist[0],cell->Moist[1],cell->Moist[2],cell->Moist[3],
                      snow[y][x].Swq,cell->Runoff,cell->IExcess,cell->SatFlow,
                      cell->DetentionStorage,0};
    for (int i=0; i<veg->NLayers[vmap[y][x].Veg-1]; ++i)
      values[9]+=rain[y][x].IntRain[i]+rain[y][x].IntSnow[i];
    for (int i=0; i<10; ++i) if (!isfinite(values[i])) GA_Error("Nonfinite cell",global);
    if (fwrite(&global,4,1,file)!=1 || fwrite(values,4,10,file)!=10)
      GA_Error("Snapshot write failure",1);
    ++count;
  }
  if (fclose(file) || count!=map->NumCells) GA_Error("Incomplete snapshot",1);
}
#endif
