#pragma once

#include "maki/core/graph/archive/archive_reader.hpp"
#include "maki/core/graph/archive/array.hpp"
#include "maki/core/graph/colours.hpp"
#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <memory>
#include <mutex>
#include <optional>
#include <span>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <variant>
#include <vector>

namespace colour_query {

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
                      bool flushing) const override {
    return flushing || s.request_count >= options_.min_requests ||
           s.request_bytes >= options_.per_chunk_pending_bytes ||
           global >= options_.global_pending_high_water ||
           s.age_in_batches >= options_.max_batch_age;
  }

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

  ColumnarSpoolWriter(std::filesystem::path path, Options options)
      : path_(std::move(path)), options_(options),
        out_(path_, std::ios::binary) {
    if (!out_)
      throw std::runtime_error("cannot create result spool: " + path_.string());
    write_header();
    reserve(options_.rows_per_batch);
  }

  ~ColumnarSpoolWriter() {
    try {
      close();
    } catch (...) {
    }
  }
  ColumnarSpoolWriter(const ColumnarSpoolWriter &) = delete;
  ColumnarSpoolWriter &operator=(const ColumnarSpoolWriter &) = delete;

  void append(const EdgeMatch &row) {
    query_graph_.push_back(row.query_graph);
    query_edge_.push_back(row.query_edge);
    reference_graph_.push_back(row.reference_graph);
    colour_.push_back(row.colour);
    if (query_graph_.size() >= options_.rows_per_batch)
      flush_batch();
  }

  void append(std::span<const EdgeMatch> rows) {
    for (const auto &row : rows)
      append(row);
  }

  void close() {
    if (closed_)
      return;
    flush_batch();
    const std::uint32_t terminator = 0;
    write_pod(terminator);
    out_.flush();
    if (!out_)
      throw std::runtime_error("failed closing result spool");
    closed_ = true;
  }

  const std::filesystem::path &path() const noexcept { return path_; }

private:
  static constexpr std::uint64_t magic_ =
      0x315053514C4F4343ULL; // C C O L Q S P 1
  void reserve(std::size_t n) {
    query_graph_.reserve(n);
    query_edge_.reserve(n);
    reference_graph_.reserve(n);
    colour_.reserve(n);
  }
  template <class T> void write_pod(const T &value) {
    out_.write(reinterpret_cast<const char *>(&value), sizeof(T));
  }
  template <class T> void write_vector(const std::vector<T> &values) {
    out_.write(reinterpret_cast<const char *>(values.data()),
               static_cast<std::streamsize>(values.size() * sizeof(T)));
  }
  void write_header() {
    write_pod(magic_);
    const std::uint32_t version = 1;
    write_pod(version);
  }
  void flush_batch() {
    if (query_graph_.empty())
      return;
    if (query_graph_.size() > std::numeric_limits<std::uint32_t>::max())
      throw std::overflow_error("spool batch too large");
    const auto count = static_cast<std::uint32_t>(query_graph_.size());
    write_pod(count);
    write_vector(query_graph_);
    write_vector(query_edge_);
    write_vector(reference_graph_);
    write_vector(colour_);
    if (!out_)
      throw std::runtime_error("failed writing result spool");
    query_graph_.clear();
    query_edge_.clear();
    reference_graph_.clear();
    colour_.clear();
  }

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
  explicit ColumnarSpoolReader(const std::filesystem::path &path)
      : in_(path, std::ios::binary) {
    if (!in_)
      throw std::runtime_error("cannot open result spool: " + path.string());
    std::uint64_t magic{};
    std::uint32_t version{};
    read_pod(magic);
    read_pod(version);
    if (magic != 0x315053514C4F4343ULL || version != 1)
      throw std::runtime_error("invalid result spool header");
  }

  bool next_batch(std::vector<EdgeMatch> &rows) {
    std::uint32_t count{};
    read_pod(count);
    if (count == 0) {
      rows.clear();
      return false;
    }
    std::vector<QueryGraphId> qg(count);
    std::vector<QueryEdgeId> qe(count);
    std::vector<ReferenceGraphId> rg(count);
    std::vector<ColourId> c(count);
    read_vector(qg);
    read_vector(qe);
    read_vector(rg);
    read_vector(c);
    rows.resize(count);
    for (std::size_t i = 0; i < count; ++i)
      rows[i] = {qg[i], qe[i], rg[i], c[i]};
    return true;
  }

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
    ThreadBuffer(ThreadBuffer &&other) noexcept
        : owner_(std::exchange(other.owner_, nullptr)),
          rows_(std::move(other.rows_)) {}
    ThreadBuffer(const ThreadBuffer &) = delete;
    ~ThreadBuffer() = default;

    void submit(ChunkId chunk, ReferenceEdgeId reference_edge,
                QueryGraphId query_graph, QueryEdgeId query_edge) {
      rows_.push_back({chunk, reference_edge, query_graph, query_edge});
    }
    void publish() {
      if (!owner_)
        throw std::logic_error("detached thread buffer");
      owner_->publish(rows_);
      rows_.clear();
    }

  private:
    ChunkRequestManager *owner_;
    std::vector<QueryRequest> rows_;
  };

  ChunkRequestManager(const ArchiveReader &archive,
                      const ColourRegistry &colour_map,
                      ReferenceGraphId reference_graph,
                      ColumnarSpoolWriter &writer,
                      std::unique_ptr<ChunkProcessingPolicy> policy)
      : archive_(archive), colour_map_(colour_map),
        reference_graph_(reference_graph), writer_(writer),
        policy_(std::move(policy)), buckets_(archive.chunk_count()) {
    if (!policy_)
      throw std::invalid_argument("decoder and policy are required");
  }

  ThreadBuffer make_thread_buffer() { return ThreadBuffer(*this); }

  // Publish is normally called at the end of each producer's non-overlapping
  // region.
  void publish(std::vector<QueryRequest> &rows) {
    std::sort(rows.begin(), rows.end(), [](const auto &a, const auto &b) {
      return std::tie(a.chunk, a.reference_edge) <
             std::tie(b.chunk, b.reference_edge);
    });
    std::size_t begin = 0;
    while (begin < rows.size()) {
      const ChunkId chunk = rows[begin].chunk;
      if (chunk >= buckets_.size())
        throw std::out_of_range("request chunk OOB");
      std::size_t end = begin + 1;
      while (end < rows.size() && rows[end].chunk == chunk)
        ++end;
      auto &bucket = buckets_[chunk];
      {
        std::lock_guard lock(bucket.mutex);
        if (bucket.active.empty())
          bucket.first_batch = batch_epoch_.load();
        bucket.active.insert(bucket.active.end(),
                             std::make_move_iterator(rows.begin() + begin),
                             std::make_move_iterator(rows.begin() + end));
      }
      pending_bytes_.fetch_add((end - begin) * sizeof(QueryRequest));
      begin = end;
    }
  }

  // Ends one query-graph batch and processes chunks selected by the current
  // policy.
  std::size_t end_batch() {
    const auto epoch = batch_epoch_.fetch_add(1) + 1;
    return drain(false, epoch);
  }

  std::size_t flush() { return drain(true, batch_epoch_.load()); }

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

  std::size_t drain(bool flushing, std::uint64_t epoch) {
    std::vector<Work> ready;
    for (ChunkId chunk = 0; chunk < buckets_.size(); ++chunk) {
      if (auto work = detach_if_selected(chunk, flushing, epoch))
        ready.push_back(std::move(*work));
    }
    std::sort(ready.begin(), ready.end(), [this](const Work &a, const Work &b) {
      return archive_.meta(a.chunk).file_offset <
             archive_.meta(b.chunk).file_offset;
    });
    for (auto &work : ready)
      process(work);
    return ready.size();
  }

  std::optional<Work> detach_if_selected(ChunkId chunk, bool flushing,
                                         std::uint64_t epoch) {
    auto &bucket = buckets_[chunk];
    std::lock_guard lock(bucket.mutex);
    if (bucket.active.empty())
      return std::nullopt;

    const ChunkStats stats{
        chunk, bucket.active.size(),
        bucket.active.size() * sizeof(QueryRequest),
        static_cast<std::uint64_t>(archive_.meta(chunk).byte_len),
        epoch - bucket.first_batch};
    if (!policy_->should_process(stats, pending_bytes_.load(), flushing))
      return std::nullopt;

    Work work{chunk, {}};
    work.requests.swap(
        bucket.active); // epoch swap: producers can refill immediately
    pending_bytes_.fetch_sub(work.requests.size() * sizeof(QueryRequest));
    bucket.first_batch = epoch;
    return work;
  }

  void process(Work &work) {
    std::sort(work.requests.begin(), work.requests.end(),
              [](const auto &a, const auto &b) {
                return a.reference_edge < b.reference_edge;
              });
    const auto values = archive_.view(work.chunk);
    std::vector<ColourId> colours;
    std::size_t first = 0;
    while (first < work.requests.size()) {
      const auto edge = work.requests[first].reference_edge;
      std::size_t last = first + 1;
      while (last < work.requests.size() &&
             work.requests[last].reference_edge == edge)
        ++last;
      if (edge >= archive_.meta(work.chunk).elem_count)
        throw std::out_of_range("reference edge is outside chunk");

      colours.clear();
      decode_colours(values, edge, colours);
      // Preserve every request and every emitted colour; no deduplication.
      for (std::size_t i = first; i < last; ++i)
        for (const auto colour : colours)
          writer_.append({work.requests[i].query_graph,
                          work.requests[i].query_edge, reference_graph_,
                          colour});
      first = last;
    }
  }

  void decode_colours(const RawPackedArray& values, ReferenceEdgeId edge, std::vector<ColourId> &colours) {
    std::visit(overloaded{
      [&](ColourRegistry::colour_t value) {
        colours.push_back(value);
      },
      [&](ColourRegistry::vector_ref ref) {
        const ColourRegistry::vector_t &vec = ref;
        for (const auto &value : vec)
          colours.push_back(value);
      },
    }, colour_map_.colours(values.get(edge)));
  }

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
  std::size_t operator()(const CoverageKey &k) const noexcept {
    std::size_t h = std::hash<QueryGraphId>{}(k.query_graph);
    h ^= std::hash<ReferenceGraphId>{}(k.reference_graph) + 0x9e3779b9 +
         (h << 6) + (h >> 2);
    h ^= std::hash<ColourId>{}(k.colour) + 0x9e3779b9 + (h << 6) + (h >> 2);
    return h;
  }
};

struct CoverageRow {
  CoverageKey key;
  std::uint64_t
      observed_edges{}; // Counts rows exactly; duplicates are intentional.
  std::uint64_t total_query_edges{};
  double coverage{};
};

// fix this and in AnalysisResult
struct CoverageThreshold {
  std::uint64_t min_observed_edges = 1;
  double min_fraction = 0.0;
  bool accepts(std::uint64_t observed, std::uint64_t total) const {
    const double fraction =
        total == 0 ? 0.0 : static_cast<double>(observed) / total;
    return observed >= min_observed_edges && fraction >= min_fraction;
  }
};

struct AnalysisResult {
  std::vector<CoverageRow> qualifying_colours;
  std::vector<EdgeMatch> qualifying_edge_matches;
};

class ResultAnalyzer {
public:
  using QueryGraphSizes = std::unordered_map<QueryGraphId, std::uint64_t>;

  AnalysisResult analyze(const std::filesystem::path &spool,
                         const QueryGraphSizes &totals,
                         const CoverageThreshold &threshold) const {
    std::unordered_map<CoverageKey, std::uint64_t, CoverageKeyHash> counts;
    {
      ColumnarSpoolReader reader(spool);
      std::vector<EdgeMatch> rows;
      while (reader.next_batch(rows))
        for (const auto &row : rows)
          ++counts[{row.query_graph, row.reference_graph, row.colour}];
    }

    AnalysisResult result;
    std::unordered_map<CoverageKey, bool, CoverageKeyHash> accepted;
    for (const auto &[key, count] : counts) {
      const auto it = totals.find(key.query_graph);
      if (it == totals.end())
        throw std::invalid_argument("missing query graph edge total");
      if (threshold.accepts(count, it->second)) {
        result.qualifying_colours.push_back(
            {key, count, it->second,
             it->second == 0 ? 0.0 : static_cast<double>(count) / it->second});
        accepted.emplace(key, true);
      }
    }
    std::sort(result.qualifying_colours.begin(),
              result.qualifying_colours.end(),
              [](const auto &a, const auto &b) {
                return std::tie(a.key.query_graph, a.key.reference_graph,
                                a.key.colour) < std::tie(b.key.query_graph,
                                                         b.key.reference_graph,
                                                         b.key.colour);
              });

    ColumnarSpoolReader reader(spool);
    std::vector<EdgeMatch> rows;
    while (reader.next_batch(rows))
      for (const auto &row : rows)
        if (accepted.contains(
                {row.query_graph, row.reference_graph, row.colour}))
          result.qualifying_edge_matches.push_back(row);
    return result;
  }
};

} // namespace colour_query
