/* Exercise the header extracted from weather.patch without a GA or MPI build.
   Preserve the PNNL exchange sort as the oracle, including its tie behavior. */
typedef unsigned char uchar;
typedef struct { int station; uchar weight; } METCONTRIB;
#define MAXUCHAR 255
static int Round(double x) { return (int)x + (x - (int)x >= 0.5); }
#include "Cressman.h"

#define MAX_N 2048
static double input[MAX_N], actual[MAX_N], expected[MAX_N], raw[MAX_N];
static int ids[MAX_N], sorted[MAX_N];
static METCONTRIB out[MAX_N];
static uchar dense[MAX_N];

static int compare(int n, int limit)
{
  int i, j, used, next = 0;
  double sum = 0, radius;
  for (i = 0; i < n; ++i) {
    actual[i] = expected[i] = input[i];
    sorted[i] = i;
  }
  for (i = 0; i < n; ++i)
    for (j = 0; j < n; ++j)
      if (expected[j] > expected[i]) {
        double d = expected[i];
        int id = sorted[i];
        expected[i] = expected[j];
        sorted[i] = sorted[j];
        expected[j] = d;
        sorted[j] = id;
      }
  radius = expected[0] * 2;
  if (radius < 1) radius = 1;
  for (i = 0; i < n; ++i) {
    double d = expected[i];
    raw[i] = i < limit && d < radius
           ? (radius * radius - d * d) / (radius * radius + d * d) : 0;
    sum += raw[i];
  }
  for (i = 0; i < n; ++i)
    dense[sorted[i]] = (uchar)Round(raw[i] / sum * MAXUCHAR);

  used = CressmanWeights(actual, ids, raw, n, limit, out);
  for (i = 0; i < n; ++i) {
    if (!dense[i]) continue;
    if (next == used || out[next].station != i || out[next].weight != dense[i])
      return 1;
    ++next;
  }
  return used != next;
}

int main(void)
{
  /* Exact station hits, equal distances, strict radius and rounding to zero. */
  const double values[] = {0, 1, 1.5, 1.9999, 2};
  int n, i, sample, k, count = 1;
  unsigned int seed = 17;
  for (n = 1; n <= 7; ++n) {
    count *= 5;
    for (sample = 0; sample < count; ++sample) {
      int code = sample;
      for (i = 0; i < n; ++i) {
        input[i] = values[code % 5];
        code /= 5;
      }
      for (k = 2; k <= n + 1; ++k)
        if (compare(n, k)) return 1;
    }
  }
  for (sample = 0; sample < 12; ++sample) {
    for (i = 0; i < MAX_N; ++i) {
      seed = seed * 1664525u + 1013904223u;
      input[i] = 80 + ((seed >> 16) % 256);
    }
    if (compare(MAX_N, 2 + sample)) return 2;
  }
  return 0;
}
