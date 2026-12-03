#pragma once

#include "maki/classify/binary_utils.hpp"
#include "maki/classify/utils.hpp"
#include "maki/core/graph/base.hpp"
#include "maki/core/utils/locks.hpp"
#include <cstdint>

class BinaryInterleaving {
  friend void interleaveRange(BinaryInterleaving &x, int64_t z_, int64_t zend_);

public:
  BinaryInterleaving(const DeBruijnGraph &a, const DeBruijnGraph &b,
                     std::size_t grainsize)
      : graphs(a, b), context{.opts = {.grainSize = grainsize}, .locks = {}} {
    std::size_t totalNodes = graphs.nodes();

    buffers.resize(totalNodes);
    dfn.resize(totalNodes);

    context.locks.realloc(totalNodes, context.opts.lockSampleRate);

    _initH0Blocks();
  }

  /**
   * @brief Get first edge of node in graph
   *
   * @param g_
   * @param node_
   * @return int64_t
   */
  int64_t edge(std::size_t g_, int64_t node_) const {
    return node_ == 0 ? 0 : graphs[g_].lS(node_) + 1;
  }

  /**
   * @brief Get position in interleaving corresponding to start of current
   * block within the range `[0, z_]`.
   *
   * @param z_
   * @return int64_t
   */
  int64_t getPrevBlock(int64_t z_) const {
    return dfn.BpSelect(dfn.BpRank(z_ + 1));
  }

  /**
   * @brief Get edge positions in each graph corresponding to an index of the
   * interleaving
   *
   * @return EdgePair
   */
  EdgePair edgesAt(int64_t z_) const {
    std::size_t qn = rank(z_), rn = z_ - qn;
    return EdgePair{edge(0, rn), edge(1, qn)};
  }

  /**
   * @brief Count occurrences of edges up to a position in the
   * interleaving
   *
   * @return Dna5Hist
   */
  Dna5Hist hist(const EdgePair &p_) const {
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

  /**
   * @brief Check pressence of edges within a range of an interleaving block
   *
   * @return int64_t
   */
  int64_t findPrevBlocks(int64_t z_, const EdgePair &p_,
                         Dna5Hist &blocks) const {
    int64_t block = getPrevBlock(z_);
    if (block == z_)
      return block;

    auto i = edgesAt(block);
    for (uint64_t c = 1; c < 5; ++c) {
      if (graphs[0].findBetween(i[0], p_[0], c) ||
          graphs[1].findBetween(i[1], p_[1], c))
        blocks[c] = block;
    }

    return block;
  }

protected:
  GraphPair graphs;
  MergeState context;
  DoubleBuffer<sdsl::bit_vector> buffers;
  RankSupport rank;
  BlockVector dfn;

private:
  void _initH0Blocks();
};

inline void interleaveRange(BinaryInterleaving &x, int64_t z_, int64_t zend_) {
  sdsl::bit_vector &Zp = x.buffers.previous(x.context.iteration),
                   Z = x.buffers.current(x.context.iteration);
  EdgePair e = x.edgesAt(z_);
  Dna5Hist i = x.hist(e), blocks = {-1, -1, -1, -1, -1};
  int64_t block = x.findPrevBlocks(z_, e, blocks);

  LockedRegionManager::Accessor a(x.context.locks);
  while (z_ < zend_) {
    if (x.dfn.Bp[z_])
      block = z_;

    auto j = Zp[z_++];

    do {
      uint8_t edge = x.graphs[j].W[e[j]], c = edge & 0b111;
      if ((edge & 0b1000) && c) {
        int64_t outz = i[c]++;
        a.access(outz);
        Z[outz] = j;

        if (blocks[c] != block) {
          blocks[c] = block;
          x.dfn.B[outz] = 1;
        }
      }
    } while (x.graphs[j].l[e[j]++] == 0);
  }
}
