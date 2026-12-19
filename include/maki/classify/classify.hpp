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

class ClassificationContext {
public:
  struct Options {
    query::TbbCollectBuffers::Options executor{};
    query::ColumnarSpoolWriter::Options spool{};
    query::ThresholdPolicy::Options scheduling{};
  };

  explicit ClassificationContext(const ReferenceGraphHandle &reference)
      : ClassificationContext(reference, Options{}) {}

  ClassificationContext(const ReferenceGraphHandle &reference, Options options)
      : reference_(reference), options_(std::move(options)),
        manager_(*reference.graph.carch, reference.graph.cmap, reference.id,
                 std::make_unique<query::ThresholdPolicy>(options_.scheduling)),
        collector_(manager_, options_.executor) {}

  ClassificationContext(const ClassificationContext &) = delete;

  ClassificationContext &operator=(const ClassificationContext &) = delete;

  template <typename Graph>
  void search(const QueryGraphHandle<Graph> &query, const fs::path &output,
              std::size_t grainsize) {

    execute<BinaryInterleaving, Graph>(query, output, grainsize);
  }

  template <typename Graph>
  void small_search(const QueryGraphHandle<Graph> &query,
                    const fs::path &output, std::size_t grainsize) {

    execute<SmallBinaryInterleaving, Graph>(query, output, grainsize);
  }

private:
  template <InterleavingView Interleaving, typename Graph>
  void execute(const QueryGraphHandle<Graph> &query, const fs::path &output,
               std::size_t grainsize) {

    if (failed_) {
      throw std::logic_error("ClassificationContext cannot be reused "
                             "after a failed search");
    }

    if (grainsize == 0) {
      throw std::invalid_argument("grainsize must be positive");
    }

    try {
      Interleaving view{query.graph, reference_.graph, grainsize};

      interleave(view);

      query::ColumnarSpoolWriter writer{output, options_.spool};

      collect_matches(collector_, view, query.id);

      manager_.end_batch(writer);
      manager_.flush(writer);

      writer.close();

    } catch (...) {
      collector_.discard_pending();
      failed_ = true;
      throw;
    }
  }

  const ReferenceGraphHandle &reference_;

  Options options_;

  query::ChunkRequestManager manager_;

  query::TbbCollectBuffers collector_;

  bool failed_ = false;
};
