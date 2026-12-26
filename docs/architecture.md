# Processing architecture

## Streaming data flow

Plexless uses a bounded streaming pipeline. Input selection happens above the
qualified routing core:

```text
FASTQ input -> Needletail parsing / parallel gzip decoding --+
                                                           |
unmapped CRAM -> HTSlib reader/background decode, validation+
  -> bounded record batches
  -> demultiplexing workers
  -> FASTQ: selected direct/buffered serialization and gzip writers
     CRAM: ordered record writers and a shared HTSlib compression pool
```

Paired input validates normalized record IDs and uses bounded lookahead to
resynchronize, emitting records present in only one input as orphans. Assigned
reads have each mate's declared structured prefix trimmed; unassigned and
orphan reads remain untrimmed.

Assigned reads then use startup-compiled `PassThroughPlans`, indexed directly by
sample ID and mate. Compilation reverses segments from the existing extraction
plans, reconstructing physical bases from the assigned canonical barcode pieces,
or uses a validated optional distal override. SE assumes symmetric ends; PE uses
the opposite mate's proximal geometry. Unknown technical segments retain their
length and become expected-reference masks. Optional known technical sequences
replace those masks with mate-specific observed bases, reverse-complemented for
opposite-mate inference. Explicit distal sequences compile once per mate.

`PassThroughSignature` stores a `u64` anchor/mask, `usize` anchor length and
offset, boxed verification chunks, a `usize` verification length, and a `usize`
mismatch limit. Each chunk reuses `EncodedBarcode` plus a two-bit known-position
mask. The detector knows only a sequence slice and signature. Its N-safe rolling
scan precomputes legal anchor bounds; only exact hits invoke the existing packed
Hamming primitive. It returns `anchor_start - anchor_offset`, continuing after
failed verification. Compilation, barcode lookup, and reverse complementation
never occur per read. `--no-pass-through` leaves the plan table empty and bypasses
the detector completely.

Both serial and parallel route paths construct `BiologicalBounds { start, end }`
only after assignment. All FASTQ adapters borrow sequence/quality using those
coordinates; native CRAM also applies them to per-base and mate metadata.
Per-worker distal counters merge into the existing completion summary. Input QC,
classification, scheduling, compression, cancellation, and output order retain
their existing contracts.

`InputSource` keeps one-file CRAM separate from FASTQ's `Single`/`Paired`
paths. Parallel buffered FASTQ input is copied once into immutable byte blocks;
work items carry compact block/record descriptors rather than owned `id`/`seq`/
`qual` vectors. Serial FASTQ and the low-fan-out direct path retain their simpler
owned-record/writer machinery.

One thread reads CRAM, so it does as little as possible: it validates each
record, groups mates, and copies the packed HTSlib bytes into a block. Workers
unpack bases and convert numeric qualities to Phred+33. For FASTQ output HTSlib
also skips auxiliary tags, which FASTQ cannot hold, and the unpacked reads enter
the same routes as FASTQ input.

CRAM output diverges after the shared route/trim decision. The worker updates
SEQ/QUAL in a copy of the source record, applies the documented metadata policy,
and adds the finished record to one block per batch. The ordered writer only
hands those records to HTSlib. Buffered FASTQ instead serializes borrowed
batch-owned records directly into persistent destination accumulators before
parallel gzip compression.

## Compiled hierarchical model

`ReadLayout::compile_extraction_plans` converts parsed read structures into one
`BarcodeExtractionPlan` per logical symbol. Each plan contains its logical
length and an ordered list of `(mate, start, end, orientation)` pieces. The
piece order is all R1 segments in structure order followed by all R2 segments
in structure order.

`RoutingTree::new` compiles the ordinary tabular sample sheet into immutable
contiguous `CompiledNode` values. Each node stores:

- its generic barcode symbol;
- the index of its extraction plan;
- a `Decoder` built only from barcode candidates reachable at that parent
  path;
- a target array indexed directly by the decoder-local barcode ID.

A target is another node, a sample ID, or an unrouted terminal. The root uses
the complete root whitelist so a known but unused root barcode remains
unrouted. Every deeper node contains only sample-sheet children beneath its
specific parent path.

When the sample sheet is a complete Cartesian product, startup compilation
selects a dense representation instead. Each decoder still maps packed bases
and the N mask to a dense whitelist-local index; row-major index arithmetic
then selects a precompiled sample slot. Sparse and irregular sheets continue
to use hierarchical nodes, including their parent-local correction rules.

## Read hot path

```text
check R1/R2 structured-prefix lengths
  -> assemble root symbol into a 32-byte stack buffer
  -> 2-bit encode and decode in the root node
  -> index the resolved target
  -> if it is a node, lazily assemble that node's symbol
  -> repeat until sample, unmatched, ambiguous, or unrouted
```

Traversal allocates no strings, vectors, or maps per read. An exact/corrected
decoder result is a node-local integer used directly to index the target
array. Invalid observed bases classify the read as unmatched. Observed `N`
bases retain the existing mismatch-budget behavior, but the N-aware scan sees
only the current node's candidates.

## Output mode selection

Before input processing, `OutputLayout` counts sample/mate streams as
`(samples + enabled unassigned target) * mates`. `--output-mode auto` selects
the buffered pipeline for all FASTQ output, whether the input is FASTQ or CRAM.
Explicit `direct` and `buffered` values bypass this selection. The startup report
records the decision.

Parallel direct mode routes, serializes, and compresses each populated output
fragment inside its work-batch worker. Its bounded writer reorders completed
batches by input batch ID before appending their ordinary gzip members. This
path has low coordination and memory overhead, but creates many small members
as multiplexing increases. With one thread, direct mode instead writes records
to long-lived `GzEncoder`s held by the bounded LRU cache; eviction finishes a
member and reopening appends a new standards-compliant member.

## Buffered output aggregation and ordering

The buffered pipeline separates scheduling batches from compression:

```text
Needletail records copied once into immutable batch-owned byte blocks
  -> compact checked descriptors routed in bounded 1,024-record work batches
  -> global input-batch order restoration
  -> one destination accumulator with direct FASTQ serialization
  -> bounded compression jobs with per-output chunk IDs
  -> shared parallel zlib-rs gzip compression
  -> per-output ordered append through an adaptive LRU writer cache
```

Read descriptors contain `u32` offsets and lengths into their owning immutable
block; checked construction and lookup prevent truncation or out-of-bounds
access. Routing borrows sequence slices and assigned-read trimming advances an
offset rather than copying biological bytes. The ordered coordinator forwards
each canonical batch to exactly one accumulator, which serializes each record
once into its final uncompressed destination buffer. Compression completion is
not globally ordered. The writer keeps a separate next-chunk ID for every
`(sample_id, mate)` output, so one ready sample can progress while another
sample's earlier chunk is still compressing. Paired R1 and R2 contributions
come from the same ordered batch stream and therefore retain correspondence.

Each gzip member is independently valid. Appending members creates an ordinary
concatenated `.fastq.gz` readable by standard multi-member gzip tools.

## Bounded-memory model

Buffered auto sizing reads Linux `MemAvailable` and, when present, tighter
cgroup memory headroom. One quarter is assigned to active output bytes, clamped
to 16 MiB–2 GiB and never above half of available memory. The target chunk is
32 KiB, except that CRAM-to-FASTQ with `--threads 1` uses 128 KiB–1 MiB depending
on memory per stream. A global pressure check flushes the
largest accumulator when the logical budget is exceeded; vector growth can
transiently reserve more capacity, which is why the policy leaves substantial
headroom.

Work, processed-batch, compression-job, and compressed-result channels are all
bounded. One end-to-end credit pool bounds active and completed batches plus the
pre-aggregation reorder map. A second bounds queued jobs, active compression,
completed members, and writer reorder state. Its credit count is the smaller of
a bounded queue-derived limit and the accumulator budget divided by the target
chunk size. Buffered FASTQ reserves eight ready-job slots and eight compression
credits per base queue unit. A chunk can exceed its target by one serialized
record, and an active encoder briefly holds compressed and uncompressed forms;
these bounded transients are included in the process headroom rather than the
accumulator's logical-byte counter. Paired resynchronization is separately
bounded to 1,024 records per mate, plus 256-record reader queues.

The writer cache defaults to the smaller of expected streams, 256, and the
process descriptor soft limit minus a 64-descriptor reserve. Reopening a file
uses append mode and does not invalidate its concatenated gzip stream.
Linux reads the limit from `/proc/self/limits`; other platforms use the safe
256-file fallback unless `--max-open-files` selects a lower value.

CRAM is deliberately different: its stream cannot use the gzip member-reopen
model. All potentially populated CRAM destinations remain open, so startup
preflights the destination count plus a 64-descriptor reserve. Unix builds
raise a low soft `RLIMIT_NOFILE` only within the existing hard limit and fail
before output creation when the hard limit is insufficient. Every open CRAM file
also fills its own container, so memory grows with the number of files; see
[CRAM output memory](cram.md#output-and-completion).

Direct mode does not allocate persistent accumulators or separate compression
queues. Its work/result queues and end-to-end batch credits remain bounded, and
each in-flight batch contains at most one serialized fragment per populated
output. Serial direct caches at most its configured number of gzip encoders;
parallel direct caches that many raw writers while each active worker owns one
transient encoder.

Buffered FASTQ workers are shared between routing and compression. Each worker
waits on both queues and prefers compression, because that releases memory and
credits held downstream. The result queue has one slot per batch credit, so a
worker never blocks after routing and can always return to compression; this is
what keeps the pool free of deadlock. Workers drop their result sender when
routing input closes, which lets aggregation finish before compression closes.
When the budget holds at least two shared workers beside it, one worker slot is
reserved for the dedicated accumulator. Smaller parallel budgets combine ordering
and accumulation instead. CRAM-to-FASTQ uses the same pool, after setting aside
its HTSlib decoders. The order coordinator and ordered
writer are fixed infrastructure threads outside the work budget, as in the
existing staged design; startup reports the exact allocation and any minimum
overcommit. `--threads 1` continues to use the serial reference path. Direct
parallel runs route and compress each batch within one worker.

Gzipped FASTQ is decompressed by the parser threads unless the budget is large.
Parallel decoding of an ordinary gzip stream costs more CPU time in total, so it
only starts once the workers can spare the threads: from 10 threads for
single-end and 24 for paired input. BGZF blocks cost little extra, so
paired BGZF input starts at 16. The format is read from the first header of each
file, and only affects scheduling.

CRAM thread planning is isolated from FASTQ planning. rust-htslib
`Reader::set_threads(N)` supplies `N` additional HTSlib decoder workers. For
CRAM-to-FASTQ, decoding gets one quarter of the budget for single-end reads and
about one fifth for paired reads, capped at eight.

CRAM-to-CRAM splits the budget between routing workers (half), an HTSlib
compression pool shared by all output files (about a third), and HTSlib decoding
(the rest, capped at eight). The reader, the writers, and the order coordinator
only move finished blocks and are not counted. Batches are restored to global
order before writing. Each destination belongs to one writer thread; budgets of
24 or more use two writers and an order coordinator, and smaller ones combine
ordering and writing on one thread. Each owner queue is bounded to two batch
chunks, and a shared batch permit is released only after all shard chunks are
consumed. `--threads 1` instead reads, routes, compresses, and writes inline on
the caller thread. Any minimum overcommit is logged explicitly.

## Completion and QC invariants

Success requires every submitted input batch to reach aggregation, every
compression job to reach the writer, all partial accumulators to flush, and all
writers to finish. Per-sample fragment totals must equal the global assigned
count; paired samples must have equal fragment, R1, and R2 counts. When
unassigned output is enabled, emitted record counts are reconciled with
unmatched, ambiguous, unrouted, and orphan counts before `sample_metrics.tsv`
and the terminal QC summary are written.

With `--fastq-stats`, input records are projected through the compiled read
layout before aggregation. `fastq_stats.tsv` covers only the biological suffix
after the complete structured prefix. `barcode_stats.tsv` covers each physical
barcode segment by mate, symbol, mate-local repeated-piece number, and cycle
range; technical `T` segments are not included. Barcode observations remain in
raw sequencer orientation because GC, N, and aggregate quality statistics are
orientation invariant. Cycle ranges are one-based and inclusive, and symbols
refer to the read layout rather than decoded whitelist IDs. Collection stays
in the input producer so assigned, unassigned, and orphan records have
identical QC semantics in serial, direct, and buffered modes.

The run creates `PLEXLESS_INCOMPLETE` after output setup and never removes it
through `Drop`. Successful orchestration explicitly removes it only after
writer finalization, count reconciliation, and flushed statistics and sample
metrics. Thus any Rust error, caught worker panic, process interruption, or
final-report failure before that completion point leaves an unmistakable
partial-run marker. Existing marked directories are rejected rather than
appended to.

For CRAM, the writer adapter calls HTSlib `hts_close` explicitly and checks its
status because rust-htslib 1.0.1 exposes closure only through `Drop`, which
discards that status. Successful-write observations drive mate-aware
per-sample/unassigned reconciliation. Production does not reopen completed
CRAM outputs; full decoding, logical hashes, metadata checks, and independent
`samtools quickcheck` are external qualification responsibilities.

## Failure and cancellation model

All parallel stages share a cancellation object containing an atomic fast path,
a first-error slot, and a disconnected zero-capacity channel used as a
broadcast wakeup. The first fatal error wins; later shutdown symptoms cannot
replace its diagnostic. Work/result sends and receives, paired-reader queues,
batch credits, and compression credits select between their normal operation
and cancellation. Adaptive worker gates are registered with the same object
and notified while holding their predicate mutex, avoiding lost wakeups.

Batch and compression credits are RAII guards. Ownership moves with a batch or
chunk and `Drop` returns its token on success, ordinary error, or unwind. This
bounds memory during normal operation and prevents a panic from leaking the
credit needed by shutdown. A missing ordered batch or per-output chunk is never
skipped: the run cancels, drops queued work, joins all scoped threads, and
returns the preserved root cause.

Panic capture is limited to clear boundaries: routing/compression jobs,
aggregation and writing units, input-reader threads, and stage/coordinator
threads. Expected parse, configuration, compression, and filesystem failures
remain ordinary `Result` errors. Cancellation can wake application-level
queues and condition variables; as with conventional synchronous I/O, it
cannot forcibly interrupt a kernel call or third-party decompressor that never
returns.

## Node-local correction safety

Each node independently validates minimum sibling Hamming distance `2 *
max_mismatches + 1` and builds an exact lookup. Correction indexes are
precomputed only when the estimated neighborhood fits 1,000,000 entries per
node; larger neighborhoods use packed Hamming scans over route-local candidates.
An error identifies the parent path plus both conflicting IDs.

Consequently, close or identical child sequences are allowed in independent
parent namespaces. They conflict only when both are candidates in the same
node. This keeps correction validation scoped to barcodes that can compete at
the same routing position.

## Extension point

`Decoder` still exposes exact, corrected, ambiguous, and unmatched outcomes,
while `RoutingTree` owns traversal and node targets. A future path-aware rescue
implementation can maintain multiple `(node, score)` states over the same
compiled representation instead of replacing the extraction or tree model.


## Shared preprocessing and trim-only FASTQ

`Preprocessor` owns immutable adapter plans, filter thresholds, and QC selection.
Demux assigns from the original barcode regions before calling it. Trim constructs
no router or decoder and uses one destination descriptor to reuse the existing
bounded FASTQ producer, processing workers, compression, and ordered writer.
Both paths use the same biological bounds and pair-wide filter decision. The
serial demux and CRAM adapters also use this preprocessor.

Full matching retains the packed exact anchor and chunked Hamming verifier.
Known mate-specific T bases are loaded once; explicit assignment-independent
adapters compile once per mate. Optional partial matching uses startup-compiled
multiword Shift-And masks over bounded 3-prime suffixes, with exact known bases
and separate evidence/complexity requirements. Filtering and retained QC share
one base scan. Batch metrics merge without touching output ordering or credits.
See [preprocessing.md](preprocessing.md) for algorithms, orientation, output
semantics, complexity, and validation examples.

## Shared preprocessing and fastp-derived features

`Preprocessor` owns startup-compiled signatures, filter policy and index lists.
Demux routes original barcode regions before shared biological bounds; trim uses
one synthetic output descriptor and no routing tree. Paired bounds use unique
packed mate overlap by default. `--no-overlap` restores independent sequence-only
matching. Full adapters require the configurable 20-known-base evidence floor;
partial matching remains an exact, optional bounded suffix/prefix automaton.

Quality bounds, polyG/polyX and fixed clipping are in `quality_trim`; packed
overlap and its optional adapter-only single-gap fallback are in `overlap`;
mutable quality-supported correction and consensus merging are in `read_ops`.
The existing ordered pipeline supplies owned records only for features needing
mutable sequence/headers or auxiliary output. `fastp_runtime` handles UMI/header
normalization and producer-ordered duplication: bounded Bloom estimates never
remove reads, while exact keys spill from memory into temporary SQLite.

`distribution`, `overrepresentation` and `report` provide optional detailed
curves, bounded sampled heavy hitters, and standalone JSON/HTML. Core summary QC
and filtering share a scan. Splitting carries part numbers through ordered
compression jobs and splits serialized records before compression. No separate
trim reader, adapter matcher, compression scheduler or per-sample writer exists.
`parallel.rs` retains its existing orchestration; this work adds the hooks needed
for these features without an unrelated module reorganization. Full defaults,
resources and deliberate fastp differences are in `fastp-compatibility.md`.
