#include "maki/classify/binary_small_interleave.hpp"
#include <cstdint>

SmallBinaryInterleaving::SmallBinaryInterleaving(const DeBruijnGraph &a,
                                                 const DeBruijnGraph &b,
                                                 std::size_t grainsize)
    : BinaryInterleavingBase(a, b, grainsize) {
  std::size_t queryNodes = graphs.descriptor(1).nodes;

  buffers.resize(queryNodes);

  dfn[0].resize(queryNodes);
  dfn[1].resize(queryNodes);

  pos.resize(queryNodes);
  prevPos.resize(queryNodes);

  refBlocks = {{static_cast<int64_t>(graphs[0].C[0]),
                static_cast<int64_t>(graphs[0].C[1]),
                static_cast<int64_t>(graphs[0].C[2]),
                static_cast<int64_t>(graphs[0].C[3]),
                static_cast<int64_t>(graphs[0].C[4]),
                static_cast<int64_t>(graphs.descriptor(0).nodes)}};

  context.locks.realloc(queryNodes, context.opts.lockSampleRate);

  _initH0Blocks();
}

int64_t SmallBinaryInterleaving::getPrevBlock(std::size_t g_,
                                              int64_t z_) const {
  auto r = dfn[g_].BpRank(z_);
  return r ? dfn[g_].BpSelect(r) : 0;
}

PointerPair SmallBinaryInterleaving::getPrevBlock(int64_t z_) const {
  return PointerPair{getPrevBlock(0, z_), getPrevBlock(1, z_)};
}

SBIPointer SmallBinaryInterleaving::findBlockStart(int64_t z_) const {
  PointerPair previousBlockStart = getPrevBlock(z_ + 1);

  if ((previousBlockStart[0] == z_) || (previousBlockStart[1] == z_)) {
    return {-1, -1};
  } else if (previousBlockStart[0] >
             previousBlockStart[1]) { // block started by reference
    return {previousBlockStart[0], edge(0, prevPos[previousBlockStart[0]])};
  } else { // block started in query
    return {previousBlockStart[1], -1};
  }
}

Dna5Hist SmallBinaryInterleaving::findEdgesBetween(int64_t l_, int64_t r_,
                                                   Dna5Hist &blocks) {
  Dna5Hist refEdges{};

  int64_t e = edge(0, previous()[r_]);

  for (uint64_t c = 1; c < 5; ++c) {
    // does this edge occur in the query graph?
    std::size_t startRank = graphs[1].W.rank(edge(1, l_), c | 0b1000),
                endRank = graphs[1].W.rank(edge(1, r_), c | 0b1000);

    if (startRank < endRank) {
      blocks[c] = l_;
      refEdges[c] = refBlocks[c] + graphs[0].W.rank(e, c | 0b1000);
    }
  }

  return refEdges;
}

void SmallBinaryInterleaving::flush() {
  oneapi::tbb::parallel_invoke(
      [&] { dfn[0].Bp |= dfn[0].B; }, [&] { dfn[1].Bp |= dfn[1].B; },
      [&] {
        oneapi::tbb::parallel_for(std::size_t(0), size(),
                                  [&](const size_t &i) -> void {
                                    if (pos[i]) {
                                      prevPos[i] = pos[i];
                                      pos[i] = 0;
                                    }
                                  });
      });

  oneapi::tbb::parallel_invoke([&] { dfn[0].update(); },
                               [&] { dfn[1].update(); });

  ++context.iteration;
}

void SmallBinaryInterleaving::_initH0Blocks() {
  std::array<std::size_t, 6> qryBlocks = {/* <N */ graphs[1].C[0],
                                          /* <A */ graphs[1].C[1],
                                          /* <C */ graphs[1].C[2],
                                          /* <G */ graphs[1].C[3],
                                          /* <T */ graphs[1].C[4],
                                          /* <. */ graphs.descriptor(0).nodes};

  auto &Z = current(), &Zp = previous();
  std::size_t z = 0, zend;
  for (std::size_t c = 0; c < 5; ++c) {
    std::size_t qryNodes = qryBlocks[c + 1] - qryBlocks[c],
                refNodes = refBlocks[c + 1] - refBlocks[c];
    if (refNodes) {
      dfn[0].B[z] = 1;
      pos[z] = refBlocks[c];
    } else if (qryNodes) {
      dfn[1].B[z] = 1;
    }

    zend = z + qryNodes;

    while (z < zend) {
      if (c == 0)
        Zp[z] = refBlocks[c + 1];
      Z[z++] = refBlocks[c + 1];
    }
  }

  flush();
}

template <>
void interleaveRange<SmallBinaryInterleaving>(SmallBinaryInterleaving &x,
                                              int64_t z_, int64_t zend_) {
  ...
}
