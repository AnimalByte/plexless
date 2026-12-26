mod common;

use std::path::Path;
use std::sync::mpsc;
use std::time::Duration;

use plexless::cli::{ByteSizeSetting, DemuxArgs, OutputMode};

use common::{TestDir, read_gzip_text};

const SAMPLES: [(&str, &str); 4] = [
    ("sample_1", "ACGTACGT"),
    ("sample_2", "TGCATGCA"),
    ("sample_3", "GGTTCCAA"),
    ("sample_4", "CCAAGGTT"),
];

/// Deterministic, poorly compressible bases so compression has real work.
fn bases(state: &mut u64, len: usize) -> String {
    (0..len)
        .map(|_| {
            *state ^= *state << 13;
            *state ^= *state >> 7;
            *state ^= *state << 17;
            char::from(b"ACGT"[(*state >> 32) as usize & 3])
        })
        .collect()
}

fn run(args: DemuxArgs, threads: usize) {
    // A deadlock must fail this test instead of hanging the whole suite.
    let (sender, receiver) = mpsc::channel();
    std::thread::spawn(move || {
        let _ = sender.send(plexless::demux::run_with_threads(args, threads));
    });
    receiver
        .recv_timeout(Duration::from_secs(60))
        .unwrap_or_else(|_| panic!("{threads}-thread run did not finish"))
        .unwrap_or_else(|error| panic!("{threads}-thread run failed: {error}"));
}

fn outputs(directory: &Path) -> Vec<(String, String)> {
    let mut files: Vec<_> = std::fs::read_dir(directory)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .map(|path| {
            let name = path.file_name().unwrap().to_string_lossy().into_owned();
            let text = if name.ends_with(".gz") {
                read_gzip_text(&path)
            } else {
                std::fs::read_to_string(&path).unwrap()
            };
            (name, text)
        })
        .collect();
    files.sort();
    files
}

/// Uses the smallest chunk and memory limits so every bounded queue saturates.
/// Budgets run from the two-worker minimum to more workers than this input needs.
#[test]
fn saturated_shared_workers_match_serial_at_every_thread_budget() {
    let test = TestDir::new("shared-workers");
    let mut barcode_table = String::from("Set\tID\tSequence\n");
    let mut sample_table = String::from("Sample\tA\n");
    for (index, (sample, barcode)) in SAMPLES.iter().enumerate() {
        barcode_table.push_str(&format!("A\tA{index}\t{barcode}\n"));
        sample_table.push_str(&format!("{sample}\tA{index}\n"));
    }
    let barcodes = test.write("barcodes.tsv", &barcode_table);
    let samples = test.write("samples.tsv", &sample_table);

    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let (mut r1_text, mut r2_text) = (String::new(), String::new());
    let quality = "I".repeat(158);
    for index in 0..12_000usize {
        let barcode = SAMPLES[index % SAMPLES.len()].1;
        let r1 = format!("{barcode}{}", bases(&mut state, 150));
        let r2 = bases(&mut state, 158);
        r1_text.push_str(&format!("@read{index}/1\n{r1}\n+\n{quality}\n"));
        r2_text.push_str(&format!("@read{index}/2\n{r2}\n+\n{quality}\n"));
    }
    let r1 = test.write("R1.fastq", &r1_text);
    let r2 = test.write("R2.fastq", &r2_text);

    let mut expected = None;
    for threads in [1usize, 2, 3, 4, 5, 8, 24, 64] {
        let output = test.child(&format!("threads-{threads}"));
        run(
            DemuxArgs {
                reads: None,
                r1: Some(r1.clone()),
                r2: Some(r2.clone()),
                cram: None,
                read_mode: None,
                output_format: None,
                structure: None,
                r1_structure: Some("R1_8A".into()),
                r2_structure: None,
                barcodes: barcodes.clone(),
                samples: samples.clone(),
                output: output.clone(),
                compression_level: 1,
                output_mode: OutputMode::Buffered,
                output_chunk_size: ByteSizeSetting::Bytes(32 * 1024),
                output_buffer_memory: ByteSizeSetting::Bytes(1024 * 1024),
                max_open_files: Some(2),
                preprocessing: Default::default(),
                no_pass_through: false,
                pass_through_mismatches: 1,
                r1_distal_structure: None,
                r2_distal_structure: None,
                max_mismatches: 1,
                fastq_stats: true,
                write_unassigned: true,
                low_sample_fraction: 0.05,
            },
            threads,
        );
        let observed = outputs(&output);
        match &expected {
            None => {
                assert!(observed.len() >= 2 * SAMPLES.len());
                expected = Some(observed);
            }
            Some(expected) => assert!(
                expected == &observed,
                "{threads}-thread output differs from serial output"
            ),
        }
    }
}
