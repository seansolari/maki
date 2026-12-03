#pragma once

#include "maki/classify/binary_utils.hpp"
#include "maki/core/graph/base.hpp"

class BinaryInterleaving {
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
  int64_t getPrevBlock(int64_t z_) const;

  /**
   * @brief Get edge positions in each graph corresponding to an index of the
   * interleaving
   *
   * @return EdgePair
   */
  EdgePair edgesAt(int64_t) const;

  /**
   * @brief Get pointers within each graph correpsonding to position in the
   * interleaving
   *
   * @return CursorPair
   */
  CursorPair upTo(int64_t) const;

  /**
   * @brief Count occurrences of edges up to a position in the
   * interleaving
   *
   * @return Dna5Hist
   */
  Dna5Hist hist(const CursorPair &) const;

  /**
   * @brief Check pressence of edges within a range of an interleaving block
   *
   * @return int64_t
   */
  int64_t findPrevBlocks(int64_t, const CursorPair &, Dna5Hist &) const;

protected:
  GraphPair graphs;
  MergeState context;
  DoubleBuffer<sdsl::bit_vector> buffers;
  BlockVector dfn;

private:
  void _initH0Blocks();
};

void interleaveRange(BinaryInterleaving &, int64_t, int64_t);
