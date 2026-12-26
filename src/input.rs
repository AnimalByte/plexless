use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};

use crate::cli::{DemuxArgs, OutputFormat, ReadMode};

/// How FASTQ input is compressed. Ordered so that `max` describes several files.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum GzipInput {
    None,
    /// Every gzip file is BGZF: small independent blocks that cost little
    /// extra CPU time to decompress in parallel.
    Blocks,
    /// At least one file is an ordinary gzip stream.
    Stream,
}

#[derive(Debug)]
pub(crate) enum InputFiles {
    Single(PathBuf),
    Interleaved(PathBuf),
    Paired { r1: PathBuf, r2: PathBuf },
}

#[derive(Debug)]
pub(crate) enum InputSource {
    Fastq(InputFiles),
    Cram {
        path: PathBuf,
        mode: ReadMode,
        output_format: OutputFormat,
    },
}

impl InputSource {
    pub(crate) fn is_paired(&self) -> bool {
        match self {
            Self::Fastq(files) => files.is_paired(),
            Self::Cram { mode, .. } => *mode == ReadMode::Paired,
        }
    }

    pub(crate) fn output_format(&self) -> OutputFormat {
        match self {
            Self::Fastq(_) => OutputFormat::Fastq,
            Self::Cram { output_format, .. } => *output_format,
        }
    }

    pub(crate) fn gzip(&self) -> Result<GzipInput, String> {
        match self {
            Self::Fastq(files) => files.gzip(),
            Self::Cram { .. } => Ok(GzipInput::None),
        }
    }
}

impl InputFiles {
    pub(crate) fn is_paired(&self) -> bool {
        matches!(self, Self::Paired { .. } | Self::Interleaved(_))
    }

    pub(crate) fn gzip(&self) -> Result<GzipInput, String> {
        match self {
            Self::Single(path) | Self::Interleaved(path) => gzip_kind(path),
            Self::Paired { r1, r2 } => Ok(gzip_kind(r1)?.max(gzip_kind(r2)?)),
        }
    }
}

pub(crate) fn resolve_inputs(args: &DemuxArgs) -> Result<InputFiles, String> {
    if let Some(r1) = args.r1.as_deref() {
        let r2 = args.r2.as_deref().ok_or("Missing R2 input")?;
        validate_input_path(r1)?;
        validate_input_path(r2)?;
        Ok(InputFiles::Paired {
            r1: r1.to_path_buf(),
            r2: r2.to_path_buf(),
        })
    } else {
        let reads = args
            .reads
            .as_deref()
            .ok_or("Missing single-end FASTQ input")?;
        validate_input_path(reads)?;
        if args.preprocessing.fastp.interleaved_in {
            Ok(InputFiles::Interleaved(reads.to_path_buf()))
        } else {
            Ok(InputFiles::Single(reads.to_path_buf()))
        }
    }
}

pub(crate) fn resolve_input_source(args: &DemuxArgs) -> Result<InputSource, String> {
    if let Some(path) = args.cram.as_deref() {
        validate_input_path(path)?;
        return Ok(InputSource::Cram {
            path: path.to_path_buf(),
            mode: args
                .read_mode
                .ok_or("CRAM input requires --read-mode single or paired")?,
            output_format: args
                .output_format
                .ok_or("CRAM input requires --output-format fastq or cram")?,
        });
    }
    resolve_inputs(args).map(InputSource::Fastq)
}

fn validate_input_path(path: &Path) -> Result<(), String> {
    if path == Path::new("-") {
        return Ok(());
    }
    fs::metadata(path)
        .map(|_| ())
        .map_err(|e| format!("Could not access input '{}': {e}", path.display()))
}

pub(crate) fn is_gzip_file(path: &Path) -> Result<bool, String> {
    Ok(gzip_kind(path)? != GzipInput::None)
}

fn gzip_kind(path: &Path) -> Result<GzipInput, String> {
    if path == Path::new("-") {
        return Ok(GzipInput::None);
    }
    let mut header = Vec::new();
    fs::File::open(path)
        .and_then(|file| file.take(BGZF_HEADER_LEN).read_to_end(&mut header))
        .map_err(|e| format!("Could not inspect input '{}': {e}", path.display()))?;
    Ok(classify_gzip(&header))
}

const BGZF_HEADER_LEN: u64 = 18;

/// BGZF writers put a two-byte `BC` field first in the gzip extra data.
fn classify_gzip(header: &[u8]) -> GzipInput {
    if !header.starts_with(&[0x1f, 0x8b]) {
        GzipInput::None
    } else if header.len() as u64 == BGZF_HEADER_LEN
        && header[3] & 4 != 0
        && header[12..16] == [b'B', b'C', 2, 0]
    {
        GzipInput::Blocks
    } else {
        GzipInput::Stream
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const BGZF: [u8; 18] = [
        0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0, 0x1b, 0,
    ];

    #[test]
    fn gzip_headers_are_classified() {
        assert_eq!(classify_gzip(&BGZF), GzipInput::Blocks);
        // Too short, no extra data, and an unrelated extra field.
        assert_eq!(classify_gzip(&BGZF[..17]), GzipInput::Stream);
        let mut ordinary = BGZF;
        ordinary[3] = 0;
        assert_eq!(classify_gzip(&ordinary), GzipInput::Stream);
        let mut unrelated = BGZF;
        unrelated[12] = b'X';
        assert_eq!(classify_gzip(&unrelated), GzipInput::Stream);
        assert_eq!(classify_gzip(b"@read1\nACGT\n+\nIIII\n"), GzipInput::None);
        assert_eq!(classify_gzip(b""), GzipInput::None);
    }

    #[test]
    fn one_ordinary_gzip_mate_decides_for_the_pair() {
        assert_eq!(GzipInput::Blocks.max(GzipInput::Stream), GzipInput::Stream);
        assert_eq!(GzipInput::Blocks.max(GzipInput::None), GzipInput::Blocks);
    }
}
