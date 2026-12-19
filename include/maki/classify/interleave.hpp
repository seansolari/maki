#pragma once

#include "maki/classify/colour_query.hpp"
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
 */
template <InterleavingView T, std::invocable<std::size_t, std::size_t> Fn>
struct Fetcher {
  static void fetch_range(T &obj, int64_t z_, int64_t zend_, Fn &&f);
};

} // namespace interleave_detail

template <InterleavingView T, typename Fn>
void enumerate_match_range(T &obj, int64_t begin, int64_t end, Fn &&callback) {

  using Callback = std::remove_cvref_t<Fn>;

  interleave_detail::Fetcher<T, Callback>::fetch_range(
      obj, begin, end, std::forward<Fn>(callback));
}

template <InterleavingView T>
void collect_matches(query::TbbCollectBuffers &collector, T &obj,
                     query::QueryGraphId query_id) {

  using Range = oneapi::tbb::blocked_range<std::int64_t>;

  Range range(0, static_cast<std::int64_t>(obj.size()),
              obj.st().opts.grainSize);

  collector.search_and_publish(
      range,
      [&](const Range &r, query::TbbCollectBuffers::LocalBuffer &buffer) {
        auto submit = [&](std::size_t query_edge, std::size_t reference_edge) {
          buffer.submit(reference_edge, query_id, query_edge);
        };

        enumerate_match_range(obj, r.begin(), r.end(), std::move(submit));
      });
}
