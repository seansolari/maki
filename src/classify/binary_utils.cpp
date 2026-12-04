#include "maki/classify/binary_utils.hpp"

GraphPair::GraphPair(const DeBruijnGraph &a, const DeBruijnGraph &b)
    : graphs_{GraphDescriptor{a, a.nodes()}, {GraphDescriptor{b, b.nodes()}}} {
  assert(graphs_[0].k == graphs_[1].k);
}

std::size_t GraphPair::nodes() const noexcept {
  return graphs_[0].nodes + graphs_[1].nodes;
}

const DeBruijnGraph &GraphPair::operator[](std::size_t i) const {
  return graphs_[i].graph;
}

const GraphDescriptor &GraphPair::descriptor(std::size_t i) const {
  return graphs_[i];
}

BinaryInterleavingBase::BinaryInterleavingBase(const DeBruijnGraph &a,
                                               const DeBruijnGraph &b,
                                               std::size_t grainsize)
    : graphs(a, b), context{.opts = {.grainSize = grainsize}, .locks = {}} {}

int64_t BinaryInterleavingBase::edge(std::size_t g_, int64_t node_) const {
  return node_ == 0 ? 0 : graphs[g_].lS(node_) + 1;
}

Dna5Hist BinaryInterleavingBase::hist(std::size_t g_, int64_t edge_) const {
  const auto &g = graphs[g_];
  return Dna5Hist{0 /* dummy value */,
                  static_cast<int64_t>(g.C[1] + g.W.rank(edge_, 0b1001)),
                  static_cast<int64_t>(g.C[2] + g.W.rank(edge_, 0b1010)),
                  static_cast<int64_t>(g.C[3] + g.W.rank(edge_, 0b1011)),
                  static_cast<int64_t>(g.C[4] + g.W.rank(edge_, 0b1100))};
}

Dna5Hist BinaryInterleavingBase::hist(const EdgePair &p_) const {
  return Dna5Hist{
      0, /* dummy value */
      static_cast<int64_t>(graphs[0].C[1] + graphs[0].W.rank(p_[0], 0b1001) +
                           graphs[1].C[1] + graphs[1].W.rank(p_[1], 0b1001)),
      static_cast<int64_t>(graphs[0].C[2] + graphs[0].W.rank(p_[0], 0b1010) +
                           graphs[1].C[2] + graphs[1].W.rank(p_[1], 0b1010)),
      static_cast<int64_t>(graphs[0].C[3] + graphs[0].W.rank(p_[0], 0b1011) +
                           graphs[1].C[3] + graphs[1].W.rank(p_[1], 0b1011)),
      static_cast<int64_t>(graphs[0].C[4] + graphs[0].W.rank(p_[0], 0b1100) +
                           graphs[1].C[4] + graphs[1].W.rank(p_[1], 0b1100))};
}
