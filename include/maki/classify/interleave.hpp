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

template <InterleavingView T> void interleaveRange(T &obj, int64_t, int64_t);


