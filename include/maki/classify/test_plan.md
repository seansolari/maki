# Unit and integration test plan

1. **ThreadBuffer publication**: multiple producer threads publish non-overlapping query-edge ranges; assert no lost or duplicated requests.
2. **Explicit publication**: verify unpublished buffers produce no work and `publish()` transfers every row exactly once.
3. **Policy boundaries**: test exactly below, at, and above each threshold; test global high-water, age, and unconditional flush.
4. **Epoch swap**: submit while a detached work item is being decoded; verify new work remains queued for the next drain.
5. **Chunk ordering**: use archive chunks whose IDs and file offsets differ; verify processing follows file offset.
6. **Single decode per reference edge**: submit several query edges for one local reference edge and count decoder calls.
7. **Multiplicity**: decoder emits repeated colours; verify repeated facts and repeated analysis counts are retained.
8. **Bounds**: invalid chunk and local reference-edge IDs throw without corrupting the spool.
9. **Spool framing**: test empty output, one row, multiple batches, truncated headers/columns, and terminator handling.
10. **Coverage thresholds**: absolute, fractional, combined, zero total, missing graph totals, and exact-boundary cases.
11. **Qualifying edge replay**: verify only facts belonging to accepted `(query graph, reference graph, colour)` keys are returned.
12. **Failure/recovery**: inject decoder and writer failures. Current implementation propagates exceptions; if retry semantics are required, add a failed-work queue before production use.
13. **Archive integration**: build a small real archive with known packed values, mmap it with `ArchiveReader`, and compare output against a hand-computed fixture.
14. **Concurrency stress/TSan**: compile with `-fsanitize=thread`; run thousands of buffers and frequent `end_batch()` calls.
15. **Memory/UB sanitizers**: use `-fsanitize=address,undefined` for malformed IDs and spool files.
