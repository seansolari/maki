#pragma once

#include "maki/classify/binary_utils.hpp"
#include "maki/classify/interleave.hpp"
#include "maki/classify/utils.hpp"
#include "maki/core/graph/base.hpp"
#include <concepts>
#include <cstddef>
#include <cstdint>

class BinaryInterleaving : public BinaryInterleavingBase {
public:
  BinaryInterleaving(const DeBruijnGraph &a, const DeBruijnGraph &b,
                     std::size_t grainsize);

  inline std::size_t size() const noexcept { return buffers.size(); }

  inline auto &current() { return buffers.current(st().iteration); }
  inline const auto &current() const { return buffers.current(st().iteration); }
  inline auto &previous() { return buffers.previous(st().iteration); }
  inline const auto &previous() const {
    return buffers.previous(st().iteration);
  }

  inline auto B(std::size_t i_) { return dfn.B[i_]; }
  inline auto B(std::size_t i_) const { return dfn.B[i_]; }
  inline auto Bp(std::size_t i_) { return dfn.Bp[i_]; }
  inline auto Bp(std::size_t i_) const { return dfn.Bp[i_]; }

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
  EdgePair edgesAt(int64_t z_) const;

  /**
   * @brief Check pressence of edges within a range of an interleaving block
   *
   * @return int64_t
   */
  int64_t findPrevBlocks(int64_t z_, const EdgePair &p_,
                         Dna5Hist &blocks) const;

  /**
   * @brief Insert latest data into interleaving
   *
   */
  void flush();

protected:
  DoubleBuffer<sdsl::bit_vector> buffers;
  RankSupport rank;
  BlockVector dfn;

private:
  void _initH0Blocks();
};

static_assert(InterleavingView<BinaryInterleaving>);

/**
 * @brief Interleave range of buffer
 *
 * @param x
 * @param z_
 * @param zend_
 */
template <>
void interleaveRange<BinaryInterleaving>(BinaryInterleaving &x, int64_t z_,
                                         int64_t zend_);

namespace interleave_detail {

template <std::invocable<std::size_t, std::size_t> Fn>
struct Fetcher<BinaryInterleaving, Fn> {
  static void fetch_range(BinaryInterleaving &x_, int64_t z_, int64_t zend_,
                          Fn &&fn) {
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
            fn(static_cast<std::size_t>(e[1]), rf.value());
        } while (x_.graphs[1].l[e[1]++] == 0);
      }
      ++z_;
    }
  }
};

} // namespace interleave_detail
