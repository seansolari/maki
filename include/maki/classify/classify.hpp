#pragma once

#include "maki/classify/binary_interleave.hpp"
#include "maki/classify/binary_small_interleave.hpp"
#include "maki/classify/colour_query.hpp"
#include "maki/classify/interleave.hpp"
#include "maki/core/graph/cdbg.hpp"

namespace fs = std::filesystem;

struct ReferenceGraphHandle {
  ColouredGraph graph;
  query::ReferenceGraphId id;
};

template <typename Graph> struct QueryGraphHandle {
  Graph graph;
  query::QueryGraphId id;
  fs::path output;

  inline fs::path spool_path(const ReferenceGraphHandle &ref) const {
    return output / "work" / (std::to_string(ref.id) + ".csql");
  }
};

namespace classify_detail {

template <InterleavingView T, typename Graph>
void _search_by_interleaving_alg(const QueryGraphHandle<Graph> &qry,
                                 const ReferenceGraphHandle &ref,
                                 const fs::path &file, std::size_t grainsize) {
  T buffers{qry.graph, ref.graph, grainsize};
  interleave(buffers);

  // retrieve colours and write to archive
  query::ColumnarSpoolWriter spool_handle{file};
  query::ChunkRequestManager colour_retriever{
      *ref.graph.carch, ref.graph.cmap, ref.id, &spool_handle,
      std::make_unique<query::ThresholdPolicy>()};
  query::TbbCollectBuffers threads{colour_retriever};
  fetch(threads, buffers, qry.id);
}

} // namespace classify_detail

template <typename Graph>
void small_search(const QueryGraphHandle<Graph> &qry,
                  const ReferenceGraphHandle &ref, const fs::path &file,
                  std::size_t grainsize) {
  classify_detail::_search_by_interleaving_alg<SmallBinaryInterleaving, Graph>(
      qry, ref, file, grainsize);
}

template <typename Graph>
void search(const QueryGraphHandle<Graph> &qry, const ReferenceGraphHandle &ref,
            const fs::path &file, std::size_t grainsize) {
  classify_detail::_search_by_interleaving_alg<BinaryInterleaving, Graph>(
      qry, ref, file, grainsize);
}
