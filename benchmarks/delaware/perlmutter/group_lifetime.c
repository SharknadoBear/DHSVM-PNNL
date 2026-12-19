/* PMPI adapter for the pinned, single-threaded GA 5.9.2 MPI_RMA build.
 * Only get_local_rank_from_win owns the temporary reference released here.
 * Verify the two direct calls and non-PIE binary before compiling. Never
 * apply to a different executable or to a corrected COMEX implementation. */
#include <mpi.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#ifndef GROUP_GET_RETURN
#error "Supply the verified call pair in get_local_rank_from_win"
#endif

static MPI_Group pending;
static unsigned long long acquired, released;

static void reject(const char *why)
{
    fprintf(stderr, "DHSVM_GROUP_ERROR %s\n", why);
    PMPI_Abort(MPI_COMM_WORLD, 97);
    abort();
}

#define CALLER ((uintptr_t)__builtin_extract_return_addr(__builtin_return_address(0)))

int MPI_Win_get_group(MPI_Win window, MPI_Group *group)
{
    int rc = PMPI_Win_get_group(window, group);
    if (CALLER == GROUP_GET_RETURN && rc == MPI_SUCCESS) {
        if (acquired != released) reject("unpaired group acquisition");
        pending = *group;
        ++acquired;
    }
    return rc;
}

int MPI_Group_translate_ranks(MPI_Group source, int n, const int ranks[],
                              MPI_Group target, int result[])
{
    int rc = PMPI_Group_translate_ranks(source, n, ranks, target, result);
    if (CALLER == GROUP_TRANSLATE_RETURN) {
        if (n != 1 || acquired != released + 1 || pending != target)
            reject("unmatched rank translation");
        if (PMPI_Group_free(&pending) != MPI_SUCCESS) reject("cannot free window group");
        ++released;
    }
    return rc;
}

int MPI_Finalize(void)
{
    int rank;
    if (PMPI_Comm_rank(MPI_COMM_WORLD, &rank) != MPI_SUCCESS ||
        !acquired || acquired != released) reject("incomplete group accounting");
    fprintf(stderr, "DHSVM_GROUP_LIFETIME rank=%d acquired=%llu released=%llu\n",
            rank, acquired, released);
    return PMPI_Finalize();
}
