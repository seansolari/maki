#pragma once

#include "maki/classify/utils.hpp"

class GraphPair {
public:
  GraphPair(const DeBruijnGraph &a, const DeBruijnGraph &b)
      : graphs_{GraphDescriptor{a, a.nodes()},
                {GraphDescriptor{b, b.nodes()}}} {
    assert(graphs_[0].k == graphs_[1].k);
  }

  std::size_t nodes() const noexcept {
    return graphs_[0].nodes + graphs_[1].nodes;
  }

  const DeBruijnGraph &operator[](std::size_t i) const {
    return graphs_[i].graph;
  }

  const GraphDescriptor &descriptor(std::size_t i) const { return graphs_[i]; }

protected:
  std::array<GraphDescriptor, 2> graphs_;
};

using EdgePair = std::array<int64_t, 2>;

using CursorPair = std::array<GraphCursor, 2>;

using RankSupport = sdsl::bit_vector::rank_1_type;
