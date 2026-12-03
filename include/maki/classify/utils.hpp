#pragma once

#include "maki/core/graph/base.hpp"
#include "maki/core/utils/locks.hpp"
#include <sdsl/int_vector.hpp>

constexpr uint8_t sigma = 5;

using Dna5Hist = std::array<int64_t, sigma>;

struct GraphDescriptor {
  const DeBruijnGraph &graph;
  std::size_t nodes;
};

struct GraphCursor {
  const DeBruijnGraph &g;
  int64_t i;

  inline auto edge() const { return g.W[i]; }
  inline auto operator++(int) { return g.l[i++]; }
};

struct InterleavingOpts {
  std::size_t grainSize;
  std::size_t lockSampleRate = 8 * 1024;
};

struct MergeState {
  InterleavingOpts opts;
  LockedRegionManager locks;
  uint32_t iteration = 0;
};

template <typename T> class DoubleBuffer {
public:
  T &current(std::size_t h) { return data_[h % 2]; }

  const T &current(std::size_t h) const { return data_[h % 2]; }

  T &previous(std::size_t h) { return data_[(h + 1) % 2]; }

  const T &previous(std::size_t h) const { return data_[(h + 1) % 2]; }

  std::array<T, 2> &raw() { return data_; }

  void resize(std::size_t size_) {
    data_[0].resize(size_);
    data_[1].resize(size_);
  }

private:
  std::array<T, 2> data_;
};

struct BlockVector {
  using bit_vector = sdsl::bit_vector;
  using rank_type = typename bit_vector::rank_1_type;
  using select_type = typename bit_vector::select_1_type;

  bit_vector B, Bp;
  rank_type BpRank;
  select_type BpSelect;

  void update();
};
