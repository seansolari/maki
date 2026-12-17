#pragma once

#include "maki/classify/binary_utils.hpp"
#include "maki/classify/interleave.hpp"
#include "maki/classify/utils.hpp"

using BlockVectorPair = std::array<BlockVector, 2>;
using PointerPair = std::array<int64_t, 2>;

struct SBIPointer {
  int64_t block, startPos;
};

class SmallBinaryInterleaving : public BinaryInterleavingBase {
public:
  SmallBinaryInterleaving(const DeBruijnGraph &a, const DeBruijnGraph &b,
                          std::size_t grainsize);

  inline std::size_t size() const noexcept { return buffers.size(); }

  inline auto &current() { return buffers.current(st().iteration); }
  inline const auto &current() const { return buffers.current(st().iteration); }
  inline auto &previous() { return buffers.previous(st().iteration); }
  inline const auto &previous() const {
    return buffers.previous(st().iteration);
  }

  inline auto B(std::size_t g_, std::size_t i_) { return dfn[g_].B[i_]; }
  inline auto B(std::size_t g_, std::size_t i_) const { return dfn[g_].B[i_]; }
  inline auto Bp(std::size_t g_, std::size_t i_) { return dfn[g_].Bp[i_]; }
  inline auto Bp(std::size_t g_, std::size_t i_) const {
    return dfn[g_].Bp[i_];
  }

  inline int64_t getPos(std::size_t i_) const { return prevPos[i_]; }
  inline void setPos(std::size_t i_, int64_t v) { pos[i_] = v; }

  inline int64_t rank(uint8_t c_) const { return refBlocks[c_]; }

  /**
   * @brief Get position in interleaving corresponding to start of current
   * block within the range `[0, z_]`.
   *
   * @param z_
   * @return int64_t
   */
  int64_t getPrevBlock(std::size_t g_, int64_t z_) const;
  PointerPair getPrevBlock(int64_t z_) const;

  /**
   * @brief Find nearest, preceeding block start in query or reference graph,
   * from position `z_` of interleaving.
   *
   * @return int64_t
   */
  SBIPointer findBlockStart(int64_t z_) const;

  /**
   * @brief Check pressence of edges within a range of an interleaving block
   *
   * @return int64_t
   */
  Dna5Hist findEdgesBetween(int64_t l_, int64_t r_, Dna5Hist &blocks);

  /**
   * @brief Insert latest data into interleaving
   *
   */
  void flush();

protected:
  DoubleBuffer<std::vector<int64_t>> buffers;
  BlockVectorPair dfn;
  std::vector<int64_t> pos, prevPos;
  std::array<int64_t, 6> refBlocks;

private:
  void _initH0Blocks();
};

static_assert(InterleavingView<SmallBinaryInterleaving>);

/**
 * @brief Interleave range of buffer
 *
 * @param x
 * @param z_
 * @param zend_
 */
template <>
void interleaveRange<SmallBinaryInterleaving>(SmallBinaryInterleaving &x_,
                                              int64_t z_, int64_t zend_);

namespace interleave_detail {

template <std::invocable<std::size_t, std::size_t> Fn>
struct Fetcher<SmallBinaryInterleaving, Fn> {
  static void fetch_range(SmallBinaryInterleaving &x_, int64_t z_,
                          int64_t zend_, Fn &&fn) {
    std::vector<int64_t> &Z = x_.previous();

    int64_t q = x_.edge(1, z_), qend;
    while (z_ < zend_) {
      qend = x_.edge(1, z_ + 1);

      if (x_.Bp(1, z_) == 0) {
        int64_t r = x_.edge(0, Z[z_] - 1), rend = x_.edge(0, Z[z_]);

        while (q < qend) {
          uint8_t c = x_.graphs[1].W[q];

          if (auto _re = x_.graphs[0].findBetween(r, rend, c); _re.has_value())
            fn(static_cast<std::size_t>(q), _re.value());

          ++q;
        }
      } else {
        q = qend;
      }

      ++z_;
    }
  }
};

} // namespace interleave_detail
