/* Test the patched functions in the same translation unit as the original router. */
#include <assert.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "DHSVM/sourcecode/channel.h"

#define channel_route_network stock_route_network
#define channel_route_segment stock_route_segment
#include "reference.inc"
#undef channel_route_network
#undef channel_route_segment

/* No MPI runtime is required here. Verify packing, buffer reuse and unpacking
 * against a second, deterministic contribution in original linked-list order. */
enum { MPI_FLOAT = 10, MPI_SUM = 11, MPI_SUCCESS = 0 };
#define MPI_IN_PLACE ((void *)0)
static int ranks, calls, expected_size;
static int ParallelSize(void) { return ranks; }
static int GA_MPI_Comm(void) { return 23; }
static void GA_Error(char *message, int code)
{
  fprintf(stderr, "%s (%d)\n", message, code);
  abort();
}

static int MPI_Allreduce(void *send, float *recv, int n, int type, int op, int comm)
{
  int i;
  assert(send == MPI_IN_PLACE && type == MPI_FLOAT && op == MPI_SUM && comm == 23);
  assert(n == expected_size && ranks == 2);
  ++calls;
  for (i = 0; i < n; ++i) {
    assert(recv[i] == i * 0.25f);
    recv[i] += (float)(i + 3);
  }
  return MPI_SUCCESS;
}

#include "candidate.inc"

static void gather_case(int n, int nranks)
{
  Channel *net = calloc(n, sizeof(*net));
  int i, before = calls;
  assert(net);
  for (i = 0; i < n; ++i) {
    net[i].lateral_inflow = i * 0.25f;
    net[i].next = i + 1 < n ? &net[i + 1] : NULL;
  }
  ranks = nranks;
  expected_size = n;
  ChannelGatherLateralInflow(net, 0);
  assert(calls == before + (ranks == 2));
  for (i = 0; i < n; ++i)
    assert(net[i].lateral_inflow == i * 0.25f + (nranks == 2 ? i + 3 : 0));
  free(net);
}

static Channel *new_net(const unsigned *order, const int *outlet, int size)
{
  Channel **list = calloc(size, sizeof(*list));
  Channel *head;
  int i;
  assert(list);
  for (i = 0; i < size; ++i) {
    list[i] = calloc(1, sizeof(Channel));
    assert(list[i]);
    list[i]->id = i + 1;
    list[i]->order = order[i];
    list[i]->K = 0.002f + i * 0.0001f;
    list[i]->X = 0.125f;
    list[i]->storage = 1.0f + i;
    if (i > 0)
      list[i-1]->next = list[i];
  }
  for (i = 0; i < size; ++i)
    list[i]->outlet = outlet[i] < 0 ? NULL : list[outlet[i]];
  head = list[0];
  free(list);
  return head;
}

static void route_pair(Channel *stock, Channel *candidate, int step)
{
  Channel *a, *b;
  for (a = stock, b = candidate; a && b; a = a->next, b = b->next) {
    assert(a->id == b->id);
    a->inflow = b->inflow = 0.0f;
    a->lateral_inflow = b->lateral_inflow = a->id == 2 ? 1.e8f : a->id + 0.25f * step;
  }
  assert(a == NULL && b == NULL);
  assert(stock_route_network(stock, 10800) == channel_route_network(candidate, 10800));
  for (a = stock, b = candidate; a && b; a = a->next, b = b->next) {
    assert(a->id == b->id);
    assert(memcmp(&a->inflow, &b->inflow, sizeof(float)) == 0);
    assert(memcmp(&a->outflow, &b->outflow, sizeof(float)) == 0);
    assert(memcmp(&a->storage, &b->storage, sizeof(float)) == 0);
  }
  assert(a == NULL && b == NULL);
}

int main(void)
{
  const unsigned orders[] = {3, 1, 2, 1, 1, 2, 1, 2};
  const int downstream[] = {-1, 2, 0, 2, 2, 0, 5, 0};
  const unsigned gap[] = {3, 1, 4, UINT_MAX};
  const int links[] = {-1, 0, -1, -1};
  int i, repeat;
  float *buffer;
  gather_case(3, 1);
  assert(channel_flow == NULL);
  gather_case(2051, 2);
  buffer = channel_flow;
  gather_case(3, 2);
  assert(buffer == channel_flow);
  ChannelGatherLateralInflow(NULL, 0);
  assert(calls == 2);
  assert(channel_route_network(NULL, 10800) == 0);
  for (repeat = 0; repeat < 4; ++repeat) {
    Channel *stream = new_net(orders, downstream, 8);
    Channel *copy = new_net(orders, downstream, 8);
    Channel *road = new_net(gap, links, 4);
    Channel *road_copy = new_net(gap, links, 4);
    ChannelSchedule *plan = channel_schedule_for(copy);
    assert(plan->count == 8);
    for (i = 1; i < 8; ++i) {
      Channel *a = plan->segments[i-1], *b = plan->segments[i];
      assert(a->order < b->order || (a->order == b->order && a->id < b->id));
    }
    for (i = 0; i < 48; ++i) {
      route_pair(stream, copy, i);
      route_pair(road, road_copy, i);
      assert(channel_schedule_for(copy) == plan);
      assert(channel_schedule_for(road_copy)->count == 1);
    }
    channel_free_network(copy);
    channel_free_network(stream);
    channel_free_network(road_copy);
    channel_free_network(road);
    assert(schedules == NULL);
  }
  return 0;
}
