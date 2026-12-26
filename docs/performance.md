# Performance and tuning

Plexless is designed to scale with highly multiplexed sequencing runs. In
`--output-mode auto`, FASTQ output always uses the batch-owned buffered pipeline.

The table below reports median wall time from three repetitions of a synthetic
10-million-fragment demultiplexing benchmark on an Intel Core i7-13700K desktop
with 24 logical CPUs and DDR5 memory. Single-end (SE) runs contain 10 million
reads; paired-end (PE) runs contain 10 million read pairs. Both tools used gzip
compression level 2. Plexless used the portable release build
(`cargo build --release`), without `-C target-cpu=native`, and was compared
against fqtk 0.4.0.

These historical measurements predate the current preprocessing features,
including default paired overlap. They do not measure the new feature bundle.
The older v0.6.0 distal-scanning comparison is linked below.
See the [v0.6.0 benchmark report](pass-through-validation.md) for the current
baseline/disabled/enabled comparison; do not assume the historical rates include
the new scan.

| Mode | Samples | Plexless | fqtk | Plexless speed vs fqtk |
| --- | ---: | ---: | ---: | ---: |
| SE | 384 | 3.01 s | 6.43 s | 2.14x |
| SE | 700 | 3.06 s | 6.29 s | 2.06x |
| SE | 1,500 | 3.34 s | 6.44 s | 1.93x |
| PE | 384 | 6.16 s | 6.55 s | 1.06x |
| PE | 700 | 6.55 s | 6.63 s | 1.01x |
| PE | 1,500 | 6.92 s | 7.11 s | 1.03x |

These results are workload- and hardware-specific. fqtk was faster in this
benchmark at lower fan-out and at lower thread counts. Plexless's strongest
scaling appeared in the high-multiplexing buffered path as additional CPU
parallelism became available.

For the 1,500-sample fqtk comparisons, the process open-file soft limit was
raised from 1,024 to 8,192 after fqtk exhausted the default limit. Plexless
FASTQ output uses a bounded writer cache, so FASTQ descriptor use is capped
instead of requiring every output file to remain open simultaneously.


## Parallelism and compression

`--threads` is a total work budget, not simply a worker count. Plexless accounts
for FASTQ parser threads, parallel gzip decompression, routing, buffered
accumulation, and output compression. Buffered FASTQ routing and compression
share one worker pool: each worker takes whichever stage has work, preferring
compression. The split therefore follows the workload, such as the extra routing
cost of paired overlap, at any thread count and needs no tuning.
The compiled routing representation is immutable and shared without hot-path
locks.

`--output-mode auto` selects `buffered` for all FASTQ output. On an Intel Core
i7-13700K with four samples it was 1.3 to 3.5 times as fast as `direct` for
gzipped FASTQ input at 1 to 24 threads. For CRAM input it was 1.2 to 2 times as
fast up to 8 threads and within 4% from 12. More samples favor `buffered`
further. Its files are up to 2% larger with only a few samples or one thread.

Small budgets decompress gzipped FASTQ in the parser threads. Larger ones decode
each file in parallel:

| Input | Parallel decoding from |
| --- | ---: |
| Single-end | 10 threads |
| Paired, BGZF | 16 threads |
| Paired, ordinary gzip | 24 threads |

BGZF is gzip made of small independent blocks, as written by `bgzip`. It decodes
in parallel for little extra CPU time, so it starts earlier; both files of a
pair must use it. Decoding an ordinary gzip stream in parallel costs about 30%
more CPU time in total and up to about 600 MiB of memory. It can slow down very
short runs: one took 0.54 instead of 0.49 s.

On 39.4 million real read pairs (32 + 72 bases, 383 samples) on the i7-13700K,
parallel decoding took 24 threads from 8.9 to 6.9 s with ordinary gzip, and from
9.6 to 5.4 s with BGZF, at compression level 2.

Just below the 24-thread limit, ordinary gzip input with many samples can be
slower than in v0.7.0, which decoded it in parallel sooner: the same data took 9.0
instead of 7.1 s at 20 threads. The limit is not lower because other inputs slowed
down there. The [v0.8.0 release notes](release-v0.8.0.md) compare both versions.

Startup logs the requested and selected mode. In parallel runs, `direct`
compresses each batch's populated sample buffers with low coordination overhead;
one-thread runs write through bounded, long-lived gzip writers instead.
`buffered` accumulates records across input batches, then parallel-compresses
larger per-output chunks; this avoids pathological gzip fragmentation at high
multiplexing. Either mode can be forced for diagnostics or unusual workloads.

For FASTQ input, buffered mode copies parser records once into immutable,
batch-owned byte blocks and routes compact checked descriptors into one ordered
accumulator. CRAM input joins the same pipeline once workers have unpacked it.
Trimming is represented by offsets, and records are serialized
directly into their destination buffers without per-record output allocation.
Single-end input is read by one thread, which limits throughput once enough
workers are available, so its blocks go to the workers whole.
The default target is 32 KiB of uncompressed FASTQ per gzip member. One bounded
ready-job reservoir feeds the shared workers' zlib-rs compression; completed
members may finish out of order, but per-output sequence IDs preserve original
record order without globally ordering unrelated outputs. When the worker budget
is too small to reserve a dedicated accumulator beside two shared workers,
ordering and accumulation remain combined. The accumulator is a single thread, so
it bounds buffered throughput once enough shared workers are available.

FASTQ output defaults to `--compression-level 3`. Compared with level 2, files of
real reads were 7% smaller. Demultiplexing them took 3 to 5% more time at 8 and 24
threads and 19% more at 4, where compression is the limit. Files of synthetic reads
were 5% smaller for up to 16% more time. Use level 2 when speed matters more than
size.
CRAM output defaults to level 2, because level 3 did not make its files smaller.

The accumulator memory budget is a pressure limit, not a preallocation. Auto
sizing reserves a conservative part of currently available memory, capped at
2 GiB. Bounded queues and compression credits apply backpressure throughout the
pipeline.

Buffering overrides apply to buffered mode and accept binary byte suffixes such
as `256K`, `512MiB`, and `2G`.
Explicit chunks must be 32 KiB–64 MiB and cannot exceed the buffer budget;
explicit buffer budgets must be at least 1 MiB and no more than half of memory
currently available at startup.

Output is standard concatenated gzip. The adaptive LRU writer cache uses at
most 256 files by default, further limited by the process file-descriptor limit
with 64 descriptors reserved on Linux. Other platforms use the conservative
256-file cap. Evicted outputs are safely reopened for append.

CRAM input uses rust-htslib/HTSlib background decode workers within the same
global budget. One thread reads the decoded records, checks them, and copies them
in packed form; the workers do the rest. CRAM output compresses on an HTSlib
thread pool shared by all files, so one busy sample can use every compression
thread. The exact allocation is logged; see the
[CRAM thread table](cram.md#implementation-and-native-requirements).

These wall times are from the i7-13700K, compared with v0.7.0 before these
changes, both at compression level 2. The inputs hold four samples and 937,500
read pairs or 1,000,000 single-end reads.

| Input and output | Reads | 4 threads | 8 threads | 24 threads |
| --- | --- | ---: | ---: | ---: |
| FASTQ.gz to FASTQ.gz | paired | 2.53 to 1.50 s | 1.40 to 0.76 s | 1.13 to 0.54 s |
| FASTQ.gz to FASTQ.gz | single | 0.65 to 0.48 s | 0.87 to 0.39 s | 0.87 to 0.24 s |
| CRAM to FASTQ.gz | paired | 5.42 to 1.52 s | 2.73 to 0.77 s | 2.65 to 0.42 s |
| CRAM to FASTQ.gz | single | 2.07 to 0.75 s | 1.39 to 0.31 s | 1.38 to 0.17 s |
| CRAM to CRAM | paired | 5.63 to 1.44 s | 4.28 to 0.77 s | 4.25 to 0.48 s |
| CRAM to CRAM | single | 3.08 to 0.67 s | 2.47 to 0.48 s | 2.41 to 0.22 s |

The reads are synthetic, and input and output were in memory. Slower storage
narrows the difference.

Unlike concatenated gzip, CRAM output is not reopened for append. Plexless
preflights all possible output writers plus a 64-descriptor reserve before
creating the output directory. On Unix it raises a low soft `RLIMIT_NOFILE`
within the existing hard limit; if the hard limit is insufficient, it fails
before processing with exact required/soft/hard values. Normal execution
explicitly finalizes writers, reconciles successful writes, writes reports,
and removes `PLEXLESS_INCOMPLETE`; it does not decode all output files again.
The per-owner queues hold at most two ordered batch chunks each, so a hot
destination applies bounded backpressure rather than consuming unbounded
memory. Full rereading and `samtools` checks are qualification operations.

Parallel stages share one first-error cancellation state. Worker panics are
caught at batch or chunk boundaries with stage and unit context; cancellation
wakes bounded channel operations and worker gates. In-flight batch
and compression credits are ownership guards, so early returns and panic
unwinding release them. The process joins every spawned stage and returns the
original failure instead of reporting a disconnected queue or normal success.
