#pragma once

#include "maki/core/graph/archive/archive_reader.hpp"
#include "maki/core/graph/archive/array.hpp"
#include "maki/core/graph/base.hpp"
#include "maki/core/graph/cdbg.hpp"
#include "maki/core/graph/colours.hpp"
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <mutex>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace query {

using ChunkId = std::uint32_t;
using ReferenceEdgeId = std::uint64_t;
using QueryGraphId = std::uint64_t;
using QueryEdgeId = std::uint64_t;
using ReferenceGraphId = std::uint32_t;
using ColourId = std::uint64_t;

struct QueryRequest {
  ChunkId chunk{};
  ReferenceEdgeId reference_edge{}; // local offset within chunk
  QueryGraphId query_graph{};
  QueryEdgeId query_edge{};
};

struct EdgeMatch {
  QueryGraphId query_graph{};
  QueryEdgeId query_edge{};
  ReferenceGraphId reference_graph{};
  ColourId colour{};
};

struct ChunkStats {
  ChunkId chunk{};
  std::size_t request_count{};
  std::size_t request_bytes{};
  std::uint64_t chunk_bytes{};
  std::uint64_t age_in_batches{};
};

class ChunkProcessingPolicy {
public:
  virtual ~ChunkProcessingPolicy() = default;
  virtual bool should_process(const ChunkStats &stats,
                              std::size_t global_pending_bytes,
                              bool flushing) const = 0;
};

class ThresholdPolicy final : public ChunkProcessingPolicy {
public:
  struct Options {
    std::size_t min_requests = std::numeric_limits<std::size_t>::max();
    std::size_t per_chunk_pending_bytes = 256 * 1024;
    std::size_t global_pending_high_water = 512ULL * 1024 * 1024;
    std::uint64_t max_batch_age = 8;
  };

  ThresholdPolicy() = default;
  explicit ThresholdPolicy(Options options) : options_(options) {}

  bool should_process(const ChunkStats &s, std::size_t global,
                      bool flushing) const override;

private:
  Options options_;
};

class ColumnarSpoolWriter {
public:
  struct Options {
    std::size_t rows_per_batch = 262144;
  };

  explicit ColumnarSpoolWriter(std::filesystem::path path)
      : ColumnarSpoolWriter(std::move(path), Options{}) {}

  ColumnarSpoolWriter(std::filesystem::path path, Options options);
  ~ColumnarSpoolWriter();
  ColumnarSpoolWriter(const ColumnarSpoolWriter &) = delete;
  ColumnarSpoolWriter &operator=(const ColumnarSpoolWriter &) = delete;

  void append(const EdgeMatch &row);
  void append(std::span<const EdgeMatch> rows);
  void close();

  const std::filesystem::path &path() const noexcept { return path_; }

private:
  static constexpr std::uint64_t magic_ =
      0x315053514C4F4343ULL; // C C O L Q S P 1
  template <class T> void write_pod(const T &value) {
    out_.write(reinterpret_cast<const char *>(&value), sizeof(T));
  }
  template <class T> void write_vector(const std::vector<T> &values) {
    out_.write(reinterpret_cast<const char *>(values.data()),
               static_cast<std::streamsize>(values.size() * sizeof(T)));
  }

  void reserve(std::size_t n);
  void write_header();
  void flush_batch();

  std::filesystem::path path_;
  Options options_;
  std::ofstream out_;
  bool closed_ = false;
  std::vector<QueryGraphId> query_graph_;
  std::vector<QueryEdgeId> query_edge_;
  std::vector<ReferenceGraphId> reference_graph_;
  std::vector<ColourId> colour_;
};

class ColumnarSpoolReader {
public:
  explicit ColumnarSpoolReader(const std::filesystem::path &path);

  bool next_batch(std::vector<EdgeMatch> &rows);

private:
  template <class T> void read_pod(T &value) {
    in_.read(reinterpret_cast<char *>(&value), sizeof(T));
    if (!in_)
      throw std::runtime_error("truncated result spool");
  }
  template <class T> void read_vector(std::vector<T> &values) {
    in_.read(reinterpret_cast<char *>(values.data()),
             static_cast<std::streamsize>(values.size() * sizeof(T)));
    if (!in_)
      throw std::runtime_error("truncated result spool");
  }
  std::ifstream in_;
};

class ChunkRequestManager {
public:
  class ThreadBuffer {
  public:
    explicit ThreadBuffer(ChunkRequestManager &owner) : owner_(&owner) {}
    ThreadBuffer(ThreadBuffer &&other) noexcept;
    ThreadBuffer(const ThreadBuffer &) = delete;
    ~ThreadBuffer() = default;

    void submit(ChunkId chunk, ReferenceEdgeId reference_edge,
                QueryGraphId query_graph, QueryEdgeId query_edge);
    void publish();

  private:
    ChunkRequestManager *owner_;
    std::vector<QueryRequest> rows_;
  };

  ChunkRequestManager(const ArchiveReader &archive,
                      const ColourRegistry &colour_map,
                      ReferenceGraphId reference_graph,
                      ColumnarSpoolWriter &writer,
                      std::unique_ptr<ChunkProcessingPolicy> policy);

  ThreadBuffer make_thread_buffer() { return ThreadBuffer(*this); }

  // Publish is normally called at the end of each producer's non-overlapping
  // region.
  void publish(std::vector<QueryRequest> &rows);

  // Ends one query-graph batch and processes chunks selected by the current
  // policy.
  std::size_t end_batch();

  std::size_t flush();

private:
  struct Bucket {
    std::mutex mutex;
    std::vector<QueryRequest> active;
    std::uint64_t first_batch = 0;
  };

  struct Work {
    ChunkId chunk{};
    std::vector<QueryRequest> requests;
  };

  std::size_t drain(bool flushing, std::uint64_t epoch);
  std::optional<Work> detach_if_selected(ChunkId chunk, bool flushing,
                                         std::uint64_t epoch);
  void process(Work &work);
  void decode_colours(const RawPackedArray &values, ReferenceEdgeId edge,
                      std::vector<ColourId> &colours);

  const ArchiveReader &archive_;
  const ColourRegistry &colour_map_;
  ReferenceGraphId reference_graph_;
  ColumnarSpoolWriter &writer_;
  std::unique_ptr<ChunkProcessingPolicy> policy_;
  std::vector<Bucket> buckets_;
  std::atomic<std::size_t> pending_bytes_{0};
  std::atomic<std::uint64_t> batch_epoch_{0};
};

struct CoverageKey {
  QueryGraphId query_graph{};
  ReferenceGraphId reference_graph{};
  ColourId colour{};
  bool operator==(const CoverageKey &) const = default;
};
struct CoverageKeyHash {
  std::size_t operator()(const CoverageKey &k) const noexcept;
};

struct CoverageRow {
  CoverageKey key;
  std::uint64_t observed_edges{};
  std::uint64_t total_edges{};
};

struct CoverageThreshold {
  std::uint64_t min_observed_edges = 1;
  double min_fraction = 0.0;
  bool accepts(std::uint64_t observed, std::uint64_t total) const;
};

class ResultAnalyzer {
public:
  using RefColourEdges = std::vector<uint64_t>;
  using KeySet = std::unordered_set<CoverageKey, CoverageKeyHash>;

  ResultAnalyzer(const RefColourEdges &totals) : totals_(totals) {}

  std::vector<CoverageRow> accumulate(const std::filesystem::path &spool) const;
  std::vector<CoverageRow> accumulate(const std::filesystem::path &spool,
                                      const CoverageThreshold &threshold) const;

  std::vector<EdgeMatch> filter(const std::filesystem::path &spool,
                                const KeySet &accepted) const;

private:
  const RefColourEdges &totals_;
};

} // namespace query

namespace query_detail {} // namespace query_detail

// search using small binary interleaving
void small_search(const DeBruijnGraph &qry, const ColouredGraph &ref,
                  query::ReferenceGraphId refId,
                  const std::filesystem::path &spool, std::size_t grainsize);

// search using regular interleaving
void search(const DeBruijnGraph &qry, const ColouredGraph &ref,
            query::ReferenceGraphId refId, const std::filesystem::path &spool,
            std::size_t grainsize);
