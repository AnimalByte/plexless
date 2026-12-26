mod common;

use plexless::cli::DemuxArgs;

use common::{TestDir, read_gzip_text};

fn make_args(
    reads: std::path::PathBuf,
    barcodes: std::path::PathBuf,
    samples: std::path::PathBuf,
    output: std::path::PathBuf,
) -> DemuxArgs {
    DemuxArgs {
        reads: Some(reads),
        r1: None,
        r2: None,
        cram: None,
        read_mode: None,
        output_format: None,
        structure: Some("R1_4A2T".to_string()),
        r1_structure: None,
        r2_structure: None,
        barcodes,
        samples,
        output,
        compression_level: 2,
        output_mode: plexless::cli::OutputMode::Buffered,
        output_chunk_size: plexless::cli::ByteSizeSetting::Auto,
        output_buffer_memory: plexless::cli::ByteSizeSetting::Auto,
        max_open_files: None,
        preprocessing: Default::default(),
        no_pass_through: false,
        pass_through_mismatches: 1,
        r1_distal_structure: None,
        r2_distal_structure: None,
        max_mismatches: 1,
        fastq_stats: false,
        write_unassigned: false,
        low_sample_fraction: 0.05,
    }
}

#[test]
fn parallel_single_end_matches_serial_and_preserves_order_across_batches() {
    let test = TestDir::new("parallel-single-equivalence");

    let barcodes = test.write(
        "barcodes.tsv",
        "Set\tID\tSequence\n\
         A\tA01\tACGT\n\
         A\tA02\tTGCA\n",
    );

    let samples = test.write(
        "samples.tsv",
        "Sample\tA\n\
         sample_1\tA01\n\
         sample_2\tA02\n",
    );

    let mut fastq = String::new();

    for index in 0..3_000usize {
        let barcode = if index % 2 == 0 { "ACGT" } else { "TGCA" };
        let insert = format!("{:06}", index);
        let insert = insert
            .bytes()
            .map(|value| match value % 4 {
                0 => 'A',
                1 => 'C',
                2 => 'G',
                _ => 'T',
            })
            .collect::<String>();

        let seq = format!("{barcode}AA{insert}");
        let qual = "I".repeat(seq.len());
        fastq.push_str(&format!("@read{index}\n{seq}\n+\n{qual}\n"));
    }

    let reads = test.write("reads.fastq", &fastq);
    let outputs: Vec<_> = [1usize, 2, 8]
        .into_iter()
        .map(|threads| {
            let output = test.child(&format!("threads_{threads}"));
            let args = make_args(
                reads.clone(),
                barcodes.clone(),
                samples.clone(),
                output.clone(),
            );
            plexless::demux::run_with_threads(args, threads)
                .unwrap_or_else(|error| panic!("{threads}-thread demultiplexing failed: {error}"));
            output
        })
        .collect();

    for sample in ["sample_1.fastq.gz", "sample_2.fastq.gz"] {
        let expected = read_gzip_text(&outputs[0].join(sample));
        for (index, output) in outputs.iter().enumerate().skip(1) {
            assert_eq!(
                expected,
                read_gzip_text(&output.join(sample)),
                "{}-thread output differs for {sample}",
                [1usize, 2, 8][index]
            );
        }
    }
}

/// Whole blocks and one-item-per-read batches must produce the same output, and
/// a read limit must hold when it ends inside a block.
#[test]
fn single_end_blocks_match_per_read_batches_and_respect_read_limits() {
    let test = TestDir::new("parallel-single-blocks");
    let barcodes = test.write("barcodes.tsv", "Set\tID\tSequence\nA\tA01\tACGT\n");
    let samples = test.write("samples.tsv", "Sample\tA\nsample_1\tA01\n");
    let record = |index: usize| {
        let insert: String = (0..8)
            .map(|digit| char::from(b"ACGT"[(index >> (2 * digit)) & 3]))
            .collect();
        (insert, "I".repeat(14))
    };
    let mut fastq = String::new();
    for index in 0..3_000usize {
        let (insert, quality) = record(index);
        fastq.push_str(&format!("@read{index}\nACGTAA{insert}\n+\n{quality}\n"));
    }
    let reads = test.write("reads.fastq", &fastq);

    for (limit, kept) in [(0u64, 3_000usize), (1, 1), (1_024, 1_024), (1_500, 1_500)] {
        let expected: String = (0..kept)
            .map(|index| {
                let (insert, quality) = record(index);
                format!("@read{index}\n{insert}\n+\n{}\n", &quality[6..])
            })
            .collect();
        // Duplicate evaluation visits reads in input order, one item per read.
        for per_read in [false, true] {
            let output = test.child(&format!("limit-{limit}-per-read-{per_read}"));
            let mut args = make_args(
                reads.clone(),
                barcodes.clone(),
                samples.clone(),
                output.clone(),
            );
            args.preprocessing.fastp.reads_to_process = limit;
            args.preprocessing.fastp.evaluate_duplication = per_read;
            plexless::demux::run_with_threads(args, 4).unwrap();
            assert!(
                read_gzip_text(&output.join("sample_1.fastq.gz")) == expected,
                "wrong output for limit {limit}, per-read items {per_read}"
            );
        }
    }
}
