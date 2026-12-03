#pragma once

#include "maki/classify/utils.hpp"
#include <numeric>

class GraphCollection {
public:
  std::size_t size() const noexcept { return graphs_.size(); }

  std::size_t nodes() const noexcept {
    return std::accumulate(graphs_.begin(), graphs_.end(), std::size_t(0),
                           [](std::size_t total, const GraphDescriptor &g) {
                             return total + g.nodes;
                           });
  }

  const DeBruijnGraph &operator[](std::size_t i) const {
    return graphs_[i].graph;
  }

  const GraphDescriptor &descriptor(std::size_t i) const { return graphs_[i]; }

private:
  std::vector<GraphDescriptor> graphs_;
};

using EdgeList = std::vector<int64_t>;

using CursorList = std::vector<GraphCursor>;

class Interleaving {
public:
  Interleaving(GraphCollection &&graph, std::size_t grainsize)
      : graphs(std::move(graph)),
        context{.opts = {.grainSize = grainsize}, .locks = {}} {
    std::size_t totalNodes = graphs.nodes();

    buffers.resize(totalNodes);
    dfn.resize(totalNodes);

    context.locks.realloc(totalNodes, context.opts.lockSampleRate);

    initBlocks();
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
   * @brief Get position in interleaving corresponding to start of current block
   * within the range `[0, z_]`.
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
  EdgeList edgesAt(int64_t) const;

  /**
   * @brief Get pointers within each graph correpsonding to position in the
   * interleaving
   *
   * @return CursorPair
   */
  CursorList upTo(int64_t) const;

  /**
   * @brief Count occurrences of each edge label up to a position in the
   * interleaving
   *
   * @return Dna5Hist
   */
  Dna5Hist hist(const CursorList &) const;

  /**
   * @brief Check pressence of edges within a range of an interleaving block
   *
   * @return int64_t
   */
  int64_t findPrevBlocks(int64_t, const CursorList &, Dna5Hist &) const;

protected:
  GraphCollection graphs;
  MergeState context;
  DoubleBuffer<> buffers;
  BlockVector dfn;
};
