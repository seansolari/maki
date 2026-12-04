#include "maki/classify/binary_small_interleave.hpp"
#include "maki/core/utils/locks.hpp"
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
void interleaveRange<SmallBinaryInterleaving>(SmallBinaryInterleaving &x_,
                                              int64_t z_, int64_t zend_) {
  std::vector<int64_t> &Zp = x_.previous(), &Z = x_.current();

  int64_t e = x_.edge(1, z_);
  SBIPointer at = x_.findBlockStart(z_);
  Dna5Hist counts = x_.hist(1, e), ids = {-1, -1, -1, -1, -1},
           out = x_.findEdgesBetween(at.block, z_, ids);

  LockedRegionManager::Accessor a(x_.lockMgr());
  while (z_ < zend_) {
    if (x_.Bp(1, z_)) {
      at.block = z_;
      at.startPos = -1;
    } else if (x_.Bp(0, z_)) {
      at.block = z_;
      at.startPos = x_.edge(0, x_.getPos(z_));
    }

    do {
      uint8_t label = x_.graphs[1].W[e], c = label & 0b0111;
      if ((label & 0b1000) && c) {
        int64_t outz = counts[c];
        a.access(outz);

        if (ids[c] != at.block) {
          ids[c] = at.block;

          std::size_t r2 =
              x_.graphs[0].W.rank(x_.edge(0, Zp[z_++]), c | 0b1000);
          if (std::size_t r1 =
                  (at.startPos == -1)
                      ? r2
                      : x_.graphs[0].W.rank(at.startPos, c | 0b1000);
              r1 < r2) {
            x_.B(0, outz) = 1;
            x_.setPos(outz, x_.rank(c) + r1);
          } else {
            x_.B(1, outz) = 1;
          }

          out[c] = x_.rank(c) + r2;
        }

        Z[outz] = out[c];
      }
    } while (x_.graphs[1].l[e++] == 0);
  }
}

void fetchRange(SmallBinaryInterleaving &x_, int64_t z_, int64_t zend_,
                std::vector<int64_t> &out_) {
  std::vector<int64_t> &Z = x_.previous();

  int64_t q = x_.edge(1, z_), qend;
  while (z_ < zend_) {
    qend = x_.edge(1, z_ + 1);

    if (x_.Bp(1, z_) == 0) {
      int64_t r = x_.edge(0, Z[z_] - 1), rend = x_.edge(0, Z[z_]);

      while (q < qend) {
        uint8_t c = x_.graphs[1].W[q];

        if (auto _re = x_.graphs[0].findBetween(r, rend, c); _re.has_value())
          out_[q] = static_cast<int64_t>(_re.value());
        else
          out_[q] = -1;

        ++q;
      }
    } else {
      q = qend;
    }

    ++z_;
  }
}

// push range to handler, which automatically collects at thresholds
