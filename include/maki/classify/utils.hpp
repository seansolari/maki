#pragma once

#include "maki/core/graph/base.hpp"
#include "maki/core/utils/locks.hpp"
#include <oneapi/tbb/parallel_invoke.h>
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
  inline T &current(std::size_t h) { return data_[h % 2]; }
  inline const T &current(std::size_t h) const { return data_[h % 2]; }
  inline T &previous(std::size_t h) { return data_[(h + 1) % 2]; }
  inline const T &previous(std::size_t h) const { return data_[(h + 1) % 2]; }
  inline std::array<T, 2> &raw() { return data_; }

  inline std::size_t size() const noexcept {
    assert(data_[0].size() == data_[1].size());
    return data_[0].size();
  }

  inline void resize(std::size_t size_) {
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

  BlockVector() = default;

  void resize(std::size_t size_);

  void update();
};

namespace detail {

void setToOne(sdsl::bit_vector &bv, std::size_t begin_, std::size_t end_);

} // namespace detail
