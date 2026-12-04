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
void interleaveRange<SmallBinaryInterleaving>(SmallBinaryInterleaving &x,
                                              int64_t z_, int64_t zend_);

/**
 * @brief Extract matching edges between graphs based on range of interleaving
 *
 * @param x
 * @param z_
 * @param zend_
 * @param out
 */
void fetchRange(SmallBinaryInterleaving &x_, int64_t z_, int64_t zend_,
                std::vector<int64_t> &out_);
