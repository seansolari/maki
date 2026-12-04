#pragma once

#include "maki/classify/utils.hpp"

class GraphPair {
public:
  GraphPair(const DeBruijnGraph &a, const DeBruijnGraph &b);

  std::size_t nodes() const noexcept;
  const DeBruijnGraph &operator[](std::size_t i) const;
  const GraphDescriptor &descriptor(std::size_t i) const;

protected:
  std::array<GraphDescriptor, 2> graphs_;
};

using EdgePair = std::array<int64_t, 2>;
using CursorPair = std::array<GraphCursor, 2>;

using RankSupport = sdsl::bit_vector::rank_1_type;

class BinaryInterleavingBase {
public:
  BinaryInterleavingBase(const DeBruijnGraph &a, const DeBruijnGraph &b,
                         std::size_t grainsize);

  inline uint8_t k() const noexcept { return graphs[0].k; }
  inline const MergeState &st() const noexcept { return context; }
  inline LockedRegionManager &lockMgr() { return context.locks; }

  /**
   * @brief Get first edge of node in graph
   *
   * @param g_
   * @param node_
   * @return int64_t
   */
  int64_t edge(std::size_t g_, int64_t node_) const;

  /**
   * @brief Count occurrences of edges up to a position in a graph
   *
   * @return Dna5Hist
   */
  Dna5Hist hist(std::size_t g_, int64_t edge_) const;

  /**
   * @brief Accumulate occurrences of edges up to a position in each graph
   *
   * @return Dna5Hist
   */
  Dna5Hist hist(const EdgePair &p_) const;

public:
  GraphPair graphs;

protected:
  MergeState context;
};
