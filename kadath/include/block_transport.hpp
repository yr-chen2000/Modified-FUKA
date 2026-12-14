#pragma once
#include <mpi.h>
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <vector>

namespace Kadath::block_transport {
struct Entry { int row, col; double value; };
constexpr size_t wave_bytes = 64u * 1024 * 1024;
inline size_t sender_limit(int ranks) {
  return std::max<size_t>(1, wave_bytes / sizeof(Entry) / ranks);
}
// Use the same BLACS grid dimensions and the same row ordering as the owner path.
inline int grid_rows(int size) { return int(std::sqrt(double(size))); }
inline int grid_rank(int row, int col, int bs, int npr, int npc) {
  return (row / bs % npr) * npc + col / bs % npc;
}
inline int local_index(int index, int bs, int processes) {
  return (index / bs / processes) * bs + index % bs;
}

[[noreturn]] inline void fatal(const char* stage, const char* detail) {
  int rank, used;
  char host[MPI_MAX_PROCESSOR_NAME];
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Get_processor_name(host, &used);
  std::fprintf(stderr, "TRANSPORT_ERROR t=%.6f rank=%d host=%.*s stage=%s %s\n",
               MPI_Wtime(), rank, used, host, stage, detail);
  std::fflush(stderr);
  MPI_Abort(MPI_COMM_WORLD, 86);
  std::abort();
}

inline void progress(int rank, const char* phase) {
  if(rank == 0) {
    std::fprintf(stderr, "BLOCK_TRANSPORT t=%.6f %s\n", MPI_Wtime(), phase);
    std::fflush(stderr);
  }
}

// Even if every sender targets one rank, both displacements and MPI byte counts
// fit in int. Ranks with empty batches still enter both collectives.
template<class Consume>
void exchange(std::vector<std::vector<Entry>>& outgoing, Consume consume) {
  const int ranks = int(outgoing.size());
  std::vector<int> sc(ranks), rc(ranks), sd(ranks), rd(ranks);
  size_t send_count = 0;
  for(int p = 0; p < ranks; ++p) {
    size_t count = outgoing[p].size();
    if(count > sender_limit(ranks) - send_count)
      fatal("pack", "per-rank wave limit exceeded");
    sd[p] = int(send_count * sizeof(Entry));
    sc[p] = int(count * sizeof(Entry));
    send_count += count;
  }
  std::vector<Entry> send;
  send.reserve(send_count);
  for(auto& entries : outgoing) {
    send.insert(send.end(), entries.begin(), entries.end());
    entries.clear();
  }
  MPI_Alltoall(sc.data(), 1, MPI_INT, rc.data(), 1, MPI_INT, MPI_COMM_WORLD);
  size_t bytes = 0;
  for(int p = 0; p < ranks; ++p) {
    if(rc[p] < 0 || rc[p] % sizeof(Entry) != 0 || bytes + rc[p] > wave_bytes)
      fatal("receive", "invalid incoming wave size");
    rd[p] = int(bytes);
    bytes += rc[p];
  }
  std::vector<Entry> recv(bytes / sizeof(Entry));
  Entry dummy{};
  MPI_Alltoallv(send.empty() ? &dummy : send.data(), sc.data(), sd.data(), MPI_BYTE,
                recv.empty() ? &dummy : recv.data(), rc.data(), rd.data(), MPI_BYTE,
                MPI_COMM_WORLD);
  for(const auto& e : recv) consume(e);
}
}  // namespace Kadath::block_transport
