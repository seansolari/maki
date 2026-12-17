#include "maki/classify/colour_query.hpp"
#include "maki/classify/binary_interleave.hpp"
#include "maki/classify/binary_small_interleave.hpp"

namespace query {

bool ThresholdPolicy::should_process(const ChunkStats &s, std::size_t global,
                                     bool flushing) const {
  return flushing || s.request_count >= options_.min_requests ||
         s.request_bytes >= options_.per_chunk_pending_bytes ||
         global >= options_.global_pending_high_water ||
         s.age_in_batches >= options_.max_batch_age;
}

ColumnarSpoolWriter::ColumnarSpoolWriter(std::filesystem::path path,
                                         Options options)
    : path_(std::move(path)), options_(options), out_(path_, std::ios::binary) {
  if (!out_)
    throw std::runtime_error("cannot create result spool: " + path_.string());
  write_header();
  reserve(options_.rows_per_batch);
}

ColumnarSpoolWriter::~ColumnarSpoolWriter() {
  try {
    close();
  } catch (...) {
  }
}

void ColumnarSpoolWriter::append(const EdgeMatch &row) {
  query_graph_.push_back(row.query_graph);
  query_edge_.push_back(row.query_edge);
  reference_graph_.push_back(row.reference_graph);
  colour_.push_back(row.colour);
  if (query_graph_.size() >= options_.rows_per_batch)
    flush_batch();
}

void ColumnarSpoolWriter::append(std::span<const EdgeMatch> rows) {
  for (const auto &row : rows)
    append(row);
}

void ColumnarSpoolWriter::close() {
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

void ColumnarSpoolWriter::reserve(std::size_t n) {
  query_graph_.reserve(n);
  query_edge_.reserve(n);
  reference_graph_.reserve(n);
  colour_.reserve(n);
}

void ColumnarSpoolWriter::write_header() {
  write_pod(magic_);
  const std::uint32_t version = 1;
  write_pod(version);
}
void ColumnarSpoolWriter::flush_batch() {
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

ColumnarSpoolReader::ColumnarSpoolReader(const std::filesystem::path &path)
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

bool ColumnarSpoolReader::next_batch(std::vector<EdgeMatch> &rows) {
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

ChunkRequestManager::ChunkForwardTracker::ChunkForwardTracker(
    const ArchiveReader &archive)
    : archive_(archive) {
  go_to(0);
}

ChunkRequestManager::ChunkForwardTracker::ChunkForwardTracker(
    const ChunkForwardTracker &other) noexcept
    : ChunkForwardTracker(other.archive_) {}

void ChunkRequestManager::ChunkForwardTracker::go_to(std::size_t e) {
  if (e < chunk_end)
    return;
  long new_chunk = archive_.find_chunk_by_global_index(e);
  if (new_chunk == -1)
    throw std::runtime_error("Reached invalid reference edge: " +
                             std::to_string(e));
  chunk = static_cast<ChunkId>(new_chunk);
  auto meta = archive_.meta(chunk);
  assert(static_cast<int64_t>(meta.start_index) <= e);
  chunk_start = meta.start_index;
  chunk_end = chunk_start + meta.elem_count;
}

ChunkRequestManager::ThreadBuffer::ThreadBuffer(ThreadBuffer &&other) noexcept
    : owner_(std::exchange(other.owner_, nullptr)),
      rows_(std::move(other.rows_)), pos_(other.pos_) {}

void ChunkRequestManager::ThreadBuffer::reserve(std::size_t size_) {
  rows_.reserve(size_);
}

void ChunkRequestManager::ThreadBuffer::submit(ReferenceEdgeId reference_edge,
                                               QueryGraphId query_graph,
                                               QueryEdgeId query_edge) {
  pos_.go_to(reference_edge);
  rows_.push_back(
      {pos_.chunk, reference_edge - pos_.chunk_start, query_graph, query_edge});
}

void ChunkRequestManager::ThreadBuffer::publish() {
  if (!owner_)
    throw std::logic_error("detached thread buffer");
  if (!rows_.empty()) {
    owner_->publish(rows_);
    clear();
  }
}

void ChunkRequestManager::ThreadBuffer::clear() { rows_.clear(); }

ChunkRequestManager::ChunkRequestManager(
    const ArchiveReader &archive, const ColourRegistry &colour_map,
    ReferenceGraphId reference_graph, ColumnarSpoolWriter *writer,
    std::unique_ptr<ChunkProcessingPolicy> policy)
    : archive_(archive), colour_map_(colour_map),
      reference_graph_(reference_graph), writer_(writer),
      policy_(std::move(policy)), buckets_(archive.chunk_count()) {
  if (!policy_)
    throw std::invalid_argument("decoder and policy are required");
}

void ChunkRequestManager::reset_writer(ColumnarSpoolWriter *new_writer) {
  writer_ = new_writer;
}

void ChunkRequestManager::close_writer() const {
  writer_->close();
}

void ChunkRequestManager::publish(std::vector<QueryRequest> &rows) {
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

std::size_t ChunkRequestManager::end_batch() {
  const auto epoch = batch_epoch_.fetch_add(1) + 1;
  return drain(false, epoch);
}

std::size_t ChunkRequestManager::flush() {
  return drain(true, batch_epoch_.load());
}

std::size_t ChunkRequestManager::drain(bool flushing, std::uint64_t epoch) {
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

std::optional<ChunkRequestManager::Work>
ChunkRequestManager::detach_if_selected(ChunkId chunk, bool flushing,
                                        std::uint64_t epoch) {
  auto &bucket = buckets_[chunk];
  std::lock_guard lock(bucket.mutex);
  if (bucket.active.empty())
    return std::nullopt;

  const ChunkStats stats{
      chunk, bucket.active.size(), bucket.active.size() * sizeof(QueryRequest),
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

void ChunkRequestManager::process(Work &work) {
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
        writer_->append({work.requests[i].query_graph,
                         work.requests[i].query_edge, reference_graph_,
                         colour});
    first = last;
  }
}

void ChunkRequestManager::decode_colours(const RawPackedArray &values,
                                         ReferenceEdgeId edge,
                                         std::vector<ColourId> &colours) {
  std::visit(
      overloaded{
          [&](ColourRegistry::colour_t value) { colours.push_back(value); },
          [&](ColourRegistry::vector_ref ref) {
            const ColourRegistry::vector_t &vec = ref;
            for (const auto &value : vec)
              colours.push_back(value);
          },
      },
      colour_map_.colours(values.get(edge)));
}

TbbCollectExecutor::TbbCollectExecutor(ChunkRequestManager &manager)
    : TbbCollectExecutor(manager, Options{}) {}

TbbCollectExecutor::TbbCollectExecutor(ChunkRequestManager &manager,
                                       Options options)
    : manager_(manager), options_(options), arena_(options.max_concurrency),
      buffers_() {
  buffers_.reserve(options.max_concurrency);
  for (int i = 0; i < options.max_concurrency; ++i) {
    auto &buffer = buffers_.emplace_back(manager_);
    buffer.reserve(options.initial_buffer_capacity);
  }
}

void TbbCollectExecutor::discard_pending() noexcept {
  for (auto &b : buffers_)
    b.clear();
}

std::size_t CoverageKeyHash::operator()(const CoverageKey &k) const noexcept {
  std::size_t h = std::hash<QueryGraphId>{}(k.query_graph);
  h ^= std::hash<ReferenceGraphId>{}(k.reference_graph) + 0x9e3779b9 +
       (h << 6) + (h >> 2);
  h ^= std::hash<ColourId>{}(k.colour) + 0x9e3779b9 + (h << 6) + (h >> 2);
  return h;
}

bool CoverageThreshold::accepts(std::uint64_t observed,
                                std::uint64_t total) const {
  const double fraction =
      total == 0 ? 0.0 : static_cast<double>(observed) / total;
  return observed >= min_observed_edges && fraction >= min_fraction;
}

std::vector<CoverageRow>
ResultAnalyzer::accumulate(const std::filesystem::path &spool) const {
  std::unordered_map<CoverageKey, std::uint64_t, CoverageKeyHash> counts;
  {
    ColumnarSpoolReader reader(spool);
    std::vector<EdgeMatch> rows;
    while (reader.next_batch(rows))
      for (const auto &row : rows)
        ++counts[{row.query_graph, row.reference_graph, row.colour}];
  }

  std::vector<CoverageRow> result;
  std::unordered_set<CoverageKey, CoverageKeyHash> accepted;
  for (const auto &[key, count] : counts) {
    assert(key.colour < totals.size());
    result.emplace_back(key, count, totals_[key.colour]);
  }
  std::sort(result.begin(), result.end(), [](const auto &a, const auto &b) {
    return std::tie(a.key.query_graph, a.key.reference_graph, a.key.colour) <
           std::tie(b.key.query_graph, b.key.reference_graph, b.key.colour);
  });

  return result;
}

std::vector<CoverageRow>
ResultAnalyzer::accumulate(const std::filesystem::path &spool,
                           const CoverageThreshold &threshold) const {
  std::unordered_map<CoverageKey, std::uint64_t, CoverageKeyHash> counts;
  {
    ColumnarSpoolReader reader(spool);
    std::vector<EdgeMatch> rows;
    while (reader.next_batch(rows))
      for (const auto &row : rows)
        ++counts[{row.query_graph, row.reference_graph, row.colour}];
  }

  std::vector<CoverageRow> result;
  for (const auto &[key, count] : counts) {
    assert(key.colour < totals.size());
    if (threshold.accepts(count, totals_[key.colour]))
      result.emplace_back(key, count, totals_[key.colour]);
  }
  std::sort(result.begin(), result.end(), [](const auto &a, const auto &b) {
    return std::tie(a.key.query_graph, a.key.reference_graph, a.key.colour) <
           std::tie(b.key.query_graph, b.key.reference_graph, b.key.colour);
  });

  return result;
}

std::vector<EdgeMatch>
ResultAnalyzer::filter(const std::filesystem::path &spool,
                       const KeySet &accepted) const {
  ColumnarSpoolReader reader(spool);
  std::vector<EdgeMatch> rows, result;
  while (reader.next_batch(rows))
    for (const auto &row : rows)
      if (accepted.contains({row.query_graph, row.reference_graph, row.colour}))
        result.push_back(row);
  return result;
}

} // namespace query

void small_search(const DeBruijnGraph &qry, const ColouredGraph &ref,
                  query::ReferenceGraphId refId,
                  const std::filesystem::path &spool, std::size_t grainsize) {
  // interleaving
  SmallBinaryInterleaving obj{qry, ref, grainsize};
  interleave(obj);

  // write results to disk
  query::ColumnarSpoolWriter writer(spool);
  auto policy = std::make_unique<query::ThresholdPolicy>();
  query::ChunkRequestManager manager(*ref.carch, ref.cmap, refId, &writer,
                                     std::move(policy));
  // ...
}

void search(const DeBruijnGraph &qry, const ColouredGraph &ref,
            query::ReferenceGraphId refId, const std::filesystem::path &spool,
            std::size_t grainsize) {
  BinaryInterleaving obj{qry, ref, grainsize};
  interleave(obj);
  // ...
}
