#pragma once

#include "maki/classify/utils.hpp"

#include <concepts>
#include <cstdint>
#include <oneapi/tbb/blocked_range.h>
#include <oneapi/tbb/parallel_for.h>

template <typename T>
concept InterleavingView = requires(T &obj) {
  { obj.k() } -> std::same_as<uint8_t>;
  { obj.st() } -> std::same_as<const MergeState &>;
  { obj.size() } -> std::same_as<std::size_t>;
  { obj.flush() } -> std::same_as<void>;
};

template <InterleavingView T> void interleaveRange(T &obj, int64_t, int64_t);

template <InterleavingView T> void interleave(T &obj) {
  while (obj.st().iteration < obj.k()) {
    oneapi::tbb::parallel_for(
        oneapi::tbb::blocked_range<int64_t>(0, obj.size(),
                                            obj.st().opts.grainSize),
        [&](const oneapi::tbb::blocked_range<int64_t> &r) -> void {
          interleaveRange(obj, r.begin(), r.end());
        });

    obj.flush();
  }
}

namespace interleave_detail {

/**
  * @brief Extract matching edges between graphs based on range of interleaving
  *
  * @param x
  * @param z_
  * @param zend_
  * @param callback
  */
template <InterleavingView T, std::invocable<std::size_t, std::size_t> Fn>
struct Fetch {
  static void range(T &obj, int64_t z_, int64_t zend_, Fn &&f);
};

} // namespace interleave_detail

template <InterleavingView T, std::invocable<std::size_t, std::size_t> Fn>
void fetch(T &obj, Fn &&f) {
  oneapi::tbb::parallel_for(
      oneapi::tbb::blocked_range<int64_t>(0, obj.size(),
                                          obj.st().opts.grainSize),
      [&](const oneapi::tbb::blocked_range<int64_t> &r) -> void {
        // create a buffer for tracking query colour archive

        // process range

        interleave_detail::Fetch<T, Fn>::range(obj, r.begin(), r.end(), f);
      });
}
