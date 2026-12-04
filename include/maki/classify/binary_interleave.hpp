#pragma once

#include "maki/classify/binary_utils.hpp"
#include "maki/classify/interleave.hpp"
#include "maki/classify/utils.hpp"
#include "maki/core/graph/base.hpp"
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

/**
 * @brief Extract matching edges between graphs based on range of interleaving
 *
 * @param x
 * @param z_
 * @param zend_
 * @param out
 */
void fetchRange(BinaryInterleaving &x_, int64_t z_, int64_t zend_,
                std::vector<int64_t> &out_);
