# Colour query pipeline

Header-only C++20 pipeline from thread-local request submission through mmap archive retrieval, disk-backed columnar spooling, and coverage analysis.

## Integration

Include `include/colour_query_pipeline.hpp` after making the existing `archive_reader.hpp`, `archive_format.hpp`, `array.hpp`, and CRC32 header visible to the compiler.

```cpp
ArchiveReader archive("reference.arc");
colour_query::ColumnarSpoolWriter writer("facts.cqsp");
auto policy = std::make_unique<colour_query::ThresholdPolicy>();
colour_query::ChunkRequestManager manager(
    archive, 7, colour_query::scalar_colour_decoder(), writer, std::move(policy));

// One buffer per producer thread. Each thread owns and explicitly publishes its own buffer before the batch barrier. Unpublished rows are intentionally discarded when a buffer is destroyed, avoiding exceptions from destructors.
auto buffer = manager.make_thread_buffer();
buffer.submit(chunk, localReferenceEdge, queryGraph, queryEdge);
buffer.publish();

manager.end_batch(); // policy-selected chunks
manager.flush();     // all remaining chunks
writer.close();

colour_query::ResultAnalyzer analyzer;
auto result = analyzer.analyze(
    "facts.cqsp", {{queryGraph, totalQueryEdges}},
    {.min_observed_edges = 10, .min_fraction = 0.8});
```

## Multi-colour archive values

Replace `scalar_colour_decoder()` with a decoder matching the packed representation. It receives the mapped `RawPackedArray`, the local reference edge, and an `emit(colour)` callback. Emit all colours in archive order. No query-edge, colour, batch, or global deduplication is performed.

## Policy extension

Derive from `ChunkProcessingPolicy`. `ChunkStats` supplies request count, distinct reference-edge count (scheduling only), pending bytes, chunk bytes, and age. The manager owns the policy behind a virtual interface, so policies can be changed without modifying retrieval or storage.

## Storage format

The `.cqsp` file is a framed, append-only, fixed-width columnar spool. Each batch contains four contiguous columns: query graph, query edge, reference graph, and colour. It is intentionally simple and dependency-free. For long-term interoperability, convert finalized batches to Apache Parquet after analysis; the pipeline's hot path avoids a Parquet dependency and row-at-a-time Parquet writes.

## Semantics

`observed_edges` counts emitted fact rows. This matches the stated guarantee that producer threads cover non-overlapping query-graph regions and batches cannot contain identical facts. If one query edge can intentionally emit the same colour more than once, those occurrences are counted more than once, by design.
