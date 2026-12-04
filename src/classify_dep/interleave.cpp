#include "maki/classify/interleave.hpp"
#include "maki/core/utils/locks.hpp"
#include "maki/core/utils/logging.hpp"
#include "oneapi/tbb/parallel_invoke.h"

#include <cstdint>
#include <utility>

// Small-query interleaving
// ========================================================

void ELMMergeSmall::InterleaveRange(int64_t zq_, int64_t end_) {
  LOG_DEBUG() << "ELMMergeSmall interleaving range [" << zq_ << ", " << end_
              << ")";

  auto &Zp = previous(), &Z = current();
  int64_t eq = qryEdge(zq_) /* current edge in query graph */,
          block = -1 /* current block */, refBlockStart = -1;
  detail::Input I =
      From(eq); // output position for each character in the interleaving
  detail::Blocks BlockId = {
      -1, -1, -1, -1, -1}; // block from which each character was last written
  detail::Output
      O; // cache current position for each character in reference graph
  InitPrevBlocks(zq_, block, refBlockStart, BlockId, O);

  LockedRegionManager::Accessor a(locks);
  while (zq_ < end_) {
    if (qo.Bp[zq_]) {
      block = zq_;
      refBlockStart = -1;
    } else if (ro.Bp[zq_]) {
      block = zq_;
      refBlockStart = refEdge(refBpPos[zq_]);
    }
    auto er = refEdge(Zp[zq_++]);
    do {
      uint8_t edge = qry->W[eq], c = edge & 0b0111;
      if ((edge & 0b1000) && c) {
        int64_t outz = I[c]++;
        a.access(outz);
        if (BlockId[c] != block) {
          BlockId[c] = block;
          auto cRankAtEnd = ref->W.rank(er, c | 0b1000);
          if (auto cRankAtStart = (refBlockStart == -1)
                                      ? cRankAtEnd
                                      : ref->W.rank(refBlockStart, c | 0b1000);
              cRankAtStart < cRankAtEnd) {
            ro.B[outz] = 1;
            refBPos[outz] = rC[c] + cRankAtStart;
          } else {
            qo.B[outz] = 1;
          }
          O[c] = rC[c] + cRankAtEnd;
        }
        Z[outz] = O[c];
      }
    } while (qry->l[eq++] == 0);
  }
}

void ELMMergeSmall::FetchRange(int64_t zq_, int64_t end_,
                               std::vector<int64_t> &out) {
  auto &Z = previous();
  int64_t q = qryEdge(zq_), qend;
  while (zq_ < end_) {
    qend = qryEdge(zq_ + 1);
    if (qo.Bp[zq_] == 0) {
      int64_t r = refEdge(Z[zq_] - 1), rend = refEdge(Z[zq_]);
      while (q < qend) {
        uint8_t c = qry->W[q];
        if (auto _re = ref->findBetween(r, rend, c); _re.has_value())
          out[q] = static_cast<int64_t>(_re.value());
        else
          out[q] = -1;
        ++q;
      }
    } else {
      q = qend;
    }
    ++zq_;
  }
}
