/* Include after data.h, constants.h and ParallelDHSVM.h. Audit both the
   unmodified PNNL dense array and the optional sparse VARCRESS representation.
   Call on all ranks immediately after InitInterpolationWeights. */
#ifndef DHSVM_AUDIT_WEIGHTS_H
#define DHSVM_AUDIT_WEIGHTS_H

#include <mpi.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

/* FNV-1a on explicit low-to-high bytes, independent of structure padding. */
static unsigned long long AuditWeightWord(unsigned long long hash, uint32_t word)
{
  int shift;
  for (shift = 0; shift < 32; shift += 8)
    hash = (hash ^ ((word >> shift) & 255u)) * 1099511628211ULL;
  return hash;
}

static unsigned long long AuditWeightName(unsigned long long hash, const char *path)
{
  const char *name = path, *p;
  for (p = path; *p; ++p)
    if (*p == '/' || *p == '\\')
      name = p + 1;
  while (*name)
    hash = (hash ^ (unsigned char)*name++) * 1099511628211ULL;
  return hash * 1099511628211ULL;  /* include the terminating zero */
}

static void AuditMetWeights(MAPSIZE *map, OPTIONSTRUCT *options,
                            TOPOPIX **topo, METLOCATION *stations,
                            int n, const void *weights)
{
  const unsigned long long basis = 14695981039346656037ULL;
  unsigned long long catalog, minimum, maximum;
  unsigned long long counts[6] = {0}, totals[6], local_xor = 0, global_xor;
  int i, x, y, rank;
#ifdef DHSVM_SPARSE_METWEIGHTS
  const METWEIGHTS *storage = weights;
  uchar ***dense = storage->dense;
#else
  uchar ***dense = *(uchar ***const *)weights;
#endif

  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  if (options->MM5 && !options->QPF) {
    if (!rank) printf("DHSVM_WEIGHTS skipped=MM5\n");
    return;
  }

  /* The catalog and its order must match on every rank. Station activity,
     local file handles and absolute path prefixes can legitimately differ. */
  catalog = AuditWeightWord(basis, n);
  for (i = 0; i < n; ++i) {
    uint32_t elev;
    memcpy(&elev, &stations[i].Elev, sizeof(elev));
    catalog = AuditWeightWord(catalog, stations[i].Loc.E);
    catalog = AuditWeightWord(catalog, stations[i].Loc.N);
    catalog = AuditWeightWord(catalog, elev);
    catalog = AuditWeightWord(catalog, stations[i].IsWindModelLocation);
    catalog = AuditWeightName(catalog, stations[i].MetFile.FileName);
  }
  MPI_Reduce(&catalog, &minimum, 1, MPI_UNSIGNED_LONG_LONG, MPI_MIN, 0, MPI_COMM_WORLD);
  MPI_Reduce(&catalog, &maximum, 1, MPI_UNSIGNED_LONG_LONG, MPI_MAX, 0, MPI_COMM_WORLD);

  /* Each active cell contributes exactly once. Include global coordinates
     before the ordered (station, byte) pairs. Sum and XOR commute across
     different decompositions. Implicit and explicit zeros are identical. */
  for (y = 0; y < map->NY; ++y) {
    for (x = 0; x < map->NX; ++x) {
      int gx, gy;
      unsigned long long hash, sum = 0;
      if (!INBASIN(topo[y][x].Mask))
        continue;
      Local2Global(map, x, y, &gx, &gy);
      hash = AuditWeightWord(AuditWeightWord(basis, gx), gy);
      ++counts[0];
#ifdef DHSVM_SPARSE_METWEIGHTS
      if (storage->offset) {
        size_t cell = (size_t)y * map->NX + x, p;
        for (p = storage->offset[cell]; p < storage->offset[cell+1]; ++p) {
          const METCONTRIB *e = &storage->entry[p];
          hash = AuditWeightWord(AuditWeightWord(hash, e->station), e->weight);
          sum += e->weight;
          ++counts[1];
        }
      } else
#endif
      {
        for (i = 0; i < n; ++i) {
          uchar byte = dense[y][x][i];
          if (!byte) continue;
          hash = AuditWeightWord(AuditWeightWord(hash, i), byte);
          sum += byte;
          ++counts[1];
        }
      }
      counts[2] += sum;
      counts[3] += sum == 0;
      counts[4] += sum < 250 || sum > 260;
      counts[5] += hash;
      local_xor ^= hash;
    }
  }

  MPI_Reduce(counts, totals, 6, MPI_UNSIGNED_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
  MPI_Reduce(&local_xor, &global_xor, 1, MPI_UNSIGNED_LONG_LONG, MPI_BXOR, 0, MPI_COMM_WORLD);
  if (!rank)
    printf("DHSVM_WEIGHTS stations=%d consistent=%d catalog=%016llx catalog_max=%016llx "
           "active=%llu nonzero=%llu weight_sum=%llu missing=%llu out_of_tolerance=%llu "
           "weights_xor=%016llx weights_sum=%016llx\n",
           n, minimum == maximum, minimum, maximum, totals[0], totals[1], totals[2],
           totals[3], totals[4], global_xor, totals[5]);
}

#endif
