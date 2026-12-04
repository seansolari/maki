#include "maki/classify/binary_interleave.hpp"
#include "maki/classify/binary_utils.hpp"
#include "maki/core/utils/locks.hpp"

BinaryInterleaving::BinaryInterleaving(const DeBruijnGraph &a,
                                       const DeBruijnGraph &b,
                                       std::size_t grainsize)
    : BinaryInterleavingBase(a, b, grainsize) {
  std::size_t totalNodes = graphs.nodes();

  buffers.resize(totalNodes);
  dfn.resize(totalNodes);

  context.locks.realloc(totalNodes, context.opts.lockSampleRate);

  _initH0Blocks();
}

int64_t BinaryInterleaving::getPrevBlock(int64_t z_) const {
  return dfn.BpSelect(dfn.BpRank(z_ + 1));
}

EdgePair BinaryInterleaving::edgesAt(int64_t z_) const {
  std::size_t qn = rank(z_), rn = z_ - qn;
  return EdgePair{edge(0, rn), edge(1, qn)};
}

int64_t BinaryInterleaving::findPrevBlocks(int64_t z_, const EdgePair &p_,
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

void BinaryInterleaving::flush() {
  oneapi::tbb::parallel_invoke(
      [&] { dfn.Bp |= dfn.B; },
      [&] { sdsl::util::init_support(rank, &current()); });
  dfn.update();
  ++context.iteration;
}

void BinaryInterleaving::_initH0Blocks() {
  sdsl::bit_vector &Zp = previous(), &Z = current();

  std::size_t z = 0, zmid, zend;
  for (std::size_t c = 0; c < 5; ++c) {
    if (c < 4) {
      zmid = z + graphs[0].C[c + 1] - graphs[0].C[c];
      zend = zmid + graphs[1].C[c + 1] - graphs[1].C[c];
    } else {
      zmid = z + graphs.descriptor(0).nodes - graphs[0].C[c];
      zend = zmid + graphs.descriptor(1).nodes - graphs[1].C[c];
    }

    if (c == 0) {
      detail::setToOne(Zp, zmid, zend);
    }
    detail::setToOne(Z, zmid, zend);
    B(z) = 1;
    z = zend;
  }

  flush();
}

template <>
void interleaveRange<BinaryInterleaving>(BinaryInterleaving &x_, int64_t z_,
                                         int64_t zend_) {
  sdsl::bit_vector &Zp = x_.previous(), &Z = x_.current();
  EdgePair e = x_.edgesAt(z_);
  Dna5Hist i = x_.hist(e), blocks = {-1, -1, -1, -1, -1};
  int64_t block = x_.findPrevBlocks(z_, e, blocks);

  LockedRegionManager::Accessor a(x_.lockMgr());
  while (z_ < zend_) {
    if (x_.Bp(z_))
      block = z_;

    auto j = Zp[z_++];

    do {
      uint8_t edge = x_.graphs[j].W[e[j]], c = edge & 0b111;
      if ((edge & 0b1000) && c) {
        int64_t outz = i[c]++;
        a.access(outz);
        Z[outz] = j;

        if (blocks[c] != block) {
          blocks[c] = block;
          x_.B(outz) = 1;
        }
      }
    } while (x_.graphs[j].l[e[j]++] == 0);
  }
}

void fetchRange(BinaryInterleaving &x_, int64_t z_, int64_t zend_,
                std::vector<int64_t> &out_) {
  while (z_ < zend_) {
    if (x_.Bp(z_) == 0) {
      assert(z_ > 0);
      assert(x_.previous()[z_ - 1] == 0);
      assert(x_.previous()[z_] == 1);

      EdgePair e = x_.edgesAt(z_ - 1);
      int64_t rend = x_.graphs[0].enclose(e[0]);
      do {
        uint8_t c = x_.graphs[1].W[e[1]];
        if (auto rf = x_.graphs[0].findBetween(e[0], rend, c); rf.has_value())
          out_[e[1]] = static_cast<int64_t>(rf.value());
      } while (x_.graphs[1].l[e[1]++] == 0);
    }
    ++z_;
  }
}
