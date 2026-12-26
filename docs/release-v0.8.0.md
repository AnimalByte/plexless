# Plexless v0.8.0

This release is mostly about speed, for CRAM and gzipped FASTQ. The reads and
reports it writes are the same as in v0.7.0.

## Speed

Times are on an Intel Core i7-13700K desktop with 24 hardware threads, v0.7.0
compared with v0.8.0.

**Real data, default settings.** Demultiplexing uses the public run SRR8606534:
39.4 million read pairs (32 + 72 bases) and 383 samples. Trimming uses its first
5 million pairs, and single-end trimming uses only read 2. Medians of 2 to 5 runs.

| Threads | `demux`, paired | `trim`, paired | `trim`, single-end |
| ---: | ---: | ---: | ---: |
| 4 | 36.8 to 17.0 s | 6.8 to 3.5 s | 2.1 to 1.6 s |
| 8 | 18.4 to 8.7 s | 4.9 to 1.8 s | 3.4 to 1.1 s |
| 16 | 8.6 to 8.8 s | | |
| 20 | 7.1 to 9.0 s (slower) | | |
| 24 | 6.6 to 6.9 s | 4.7 to 1.2 s | 3.3 to 0.7 s |

The gain in `demux` depends on the number of threads and samples. With hundreds of
samples it is about twofold at 4 and 8 threads and gone from 16. See the slower
case under "Changes to know about".

**Synthetic data, compression level 2.** Four samples, 937,500 read pairs, with
input and output in memory:

| Paired input and output | 4 threads | 8 threads | 24 threads |
| --- | ---: | ---: | ---: |
| FASTQ.gz to FASTQ.gz | 2.53 to 1.50 s | 1.40 to 0.76 s | 1.13 to 0.54 s |
| CRAM to FASTQ.gz | 5.42 to 1.52 s | 2.73 to 0.77 s | 2.65 to 0.42 s |
| CRAM to CRAM | 5.63 to 1.44 s | 4.28 to 0.77 s | 4.25 to 0.48 s |

Single-end results and details are in the
[performance guide](https://github.com/AnimalByte/plexless/blob/v0.8.0/docs/performance.md).

## What changed

- Sorting reads and compressing output now share one pool of workers, for FASTQ
  and for CRAM input. Each worker takes whichever job is waiting.
- CRAM input is unpacked by the workers instead of one reader thread.
- All CRAM output files share one compression pool, so one large sample can use
  every compression thread.
- Gzipped FASTQ is decompressed in parallel only where that helps: from 10 threads
  for single-end input, and for paired input from 16 threads with BGZF or 24 with
  ordinary gzip. Smaller runs need much less memory, for example 55 instead of
  234 MiB at 8 threads on the real data.
- Plexless works around an HTSlib bug that can crash or hang a run when the disk
  fills up while a CRAM file is being closed. The run now ends with an error.

## Changes to know about

- **FASTQ output now defaults to `--compression-level 3`**, for both `demux` and
  `trim`. Files of real reads are about 5 to 7% smaller. That cost 3 to 5% more
  time in `demux` at 8 and 24 threads, but about 20% more at 4 threads and in one
  `trim` run. The timings above include it. `--compression-level 2` restores the
  old level. CRAM output stays at 2.
- **One case is slower.** Paired ordinary gzip input with hundreds of samples took
  9.0 instead of 7.1 s at 20 threads. v0.7.0 already decompressed such input in
  parallel there. BGZF input is decompressed in parallel from 16 threads.
- `--output-mode auto` now always selects `buffered` for FASTQ output. At the same
  compression level, files are up to 2% larger with only a few samples.
- CRAM files are 1 to 2% larger, because they use smaller containers. With only a
  few samples, CRAM to CRAM uses more memory (280 instead of 185 MiB for four
  samples at 24 threads). With hundreds of evenly filled samples it uses less.
- The startup log describes the thread split differently.

No options were removed.

## Validation and limits

All 209 tests pass in the debug and optimized release profiles, with formatting
and Clippy clean. On the full real data, all 768 output files hold the same reads
as v0.7.0 and as an independent split of the original files. fqtk 0.5.0 and
cutadapt 5.2 assign the same read pairs.

Not measured: machines with more than 24 hardware threads, real T7 data, and CRAM
files of real reads.

## Downloads

The Linux x86-64 GNU archive includes the optimized executable, documentation,
licenses and build provenance. A raw `plexless` executable, `SHA256SUMS`, and an
archive-specific checksum are also attached. The binary is built on Ubuntu 22.04,
requires glibc 2.35 or newer and `libz.so.1`, and is dynamically linked. For other
platforms, [build from source](https://github.com/AnimalByte/plexless/blob/v0.8.0/docs/installation.md).
Plexless is not published on crates.io.

[Full changelog](https://github.com/AnimalByte/plexless/compare/v0.7.0...v0.8.0)
