//! Unmapped CRAM boundary code.
//!
//! Routing never consults the HTS record stored here.  The decoded sequence and
//! normalized FASTQ-style qualities are the only fields exposed to Plexless's
//! existing demultiplexing core; the original record is a sidecar used solely
//! when the selected output format is CRAM.

use std::collections::{BTreeMap, HashMap};
use std::ffi::CString;
use std::fs;
use std::path::{Path, PathBuf};
use std::ptr::NonNull;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};

use rust_htslib::bam::header::HeaderRecord;
use rust_htslib::bam::record::Aux;
use rust_htslib::bam::{self, HeaderView, Read};
use rust_htslib::htslib;

use crate::cli::ReadMode;
use crate::output::{OutputMate, OutputTarget};
use crate::parallel::OwnedFastqRecord;
use crate::pass_through::BiologicalBounds;
use crate::samples::SampleSheet;
use crate::writer::{build_sample_names, prepare_output_dir};

const CRAM_MAGIC: &[u8; 4] = b"CRAM";
const MAX_PHRED: u8 = 93;
/// HTSlib puts up to 10,000 records in a container. Every output file fills its
/// own, so smaller ones need less memory and reach the compression threads
/// sooner. They also compress slightly worse: files grow by about 1% at 2,000
/// records and 2% at 500.
const MAX_RECORDS_PER_CONTAINER: usize = 2_000;
const MIN_RECORDS_PER_CONTAINER: usize = 500;
/// Containers shrink once filling one for every file would exceed this.
const RECORDS_BEING_FILLED: usize = 256_000;
/// Rough memory for one short read waiting in a container.
const WAITING_RECORD_BYTES: usize = 1024;
/// Files that may queue many containers for compression; see `CramEncodePool`.
const DEEP_QUEUE_FILES: usize = 16;
/// Containers every other file may have waiting.
const SHORT_QUEUE: usize = 2;
/// Closes a packed block early when its reads are long.
const PACKED_BLOCK_BYTE_LIMIT: usize = 16 * 1024 * 1024;

/// One record being routed and edited: its FASTQ form and its CRAM form.
///
/// Workers refill the same value for every record, which keeps its buffers.
#[derive(Debug, Default)]
pub(crate) struct CramOwnedRecord {
    pub(crate) read: OwnedFastqRecord,
    source: bam::Record,
}

/// A single-end read, a pair, or a read whose mate is missing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum CramFragment<R> {
    Single(R),
    Pair { r1: R, r2: R, r1_first: bool },
    Orphan { mate: OutputMate, record: R },
}

impl<R> CramFragment<R> {
    pub(crate) fn try_map<S>(
        self,
        mut convert: impl FnMut(R) -> Result<S, String>,
    ) -> Result<CramFragment<S>, String> {
        Ok(match self {
            Self::Single(record) => CramFragment::Single(convert(record)?),
            Self::Pair { r1, r2, r1_first } => CramFragment::Pair {
                r1: convert(r1)?,
                r2: convert(r2)?,
                r1_first,
            },
            Self::Orphan { mate, record } => CramFragment::Orphan {
                mate,
                record: convert(record)?,
            },
        })
    }
}

#[derive(Debug, Clone, Copy)]
struct StoredRecord {
    start: usize,
    len: usize,
    core: htslib::bam1_core_t,
}

/// Copies of HTSlib records, back to back in one allocation.
///
/// Records cross from the reader to the workers and on to the writers. Moving
/// blocks avoids allocating each record on one thread and freeing it on another,
/// which cost the reader more time than decoding did.
#[derive(Debug, Default)]
struct RecordBlock {
    bytes: Vec<u8>,
    records: Vec<StoredRecord>,
}

impl RecordBlock {
    fn push(&mut self, record: &bam::Record) -> Result<u32, String> {
        let index =
            u32::try_from(self.records.len()).map_err(|_| "CRAM record index exceeds u32")?;
        let inner = record.inner();
        let len = usize::try_from(inner.l_data).map_err(|_| "Invalid CRAM record length")?;
        // SAFETY: HTSlib keeps `l_data` initialized bytes at `data`, and rust-htslib
        // allocates it even for an empty record.
        let data = unsafe { std::slice::from_raw_parts(inner.data, len) };
        self.records.push(StoredRecord {
            start: self.bytes.len(),
            len,
            core: inner.core,
        });
        self.bytes.extend_from_slice(data);
        Ok(index)
    }

    fn get(&self, index: u32) -> Result<RecordView<'_>, String> {
        let record = usize::try_from(index)
            .ok()
            .and_then(|index| self.records.get(index))
            .ok_or("CRAM record index is outside its block")?;
        let data = self
            .bytes
            .get(record.start..record.start + record.len)
            .ok_or("CRAM record is outside its block")?;
        let name_field = usize::from(record.core.l_qname);
        let bases = usize::try_from(record.core.l_qseq).map_err(|_| "Invalid CRAM read length")?;
        // Record validation rejects a CIGAR, so bases follow the name directly.
        let padding = usize::from(record.core.l_extranul) + 1;
        if name_field < padding || name_field + bases.div_ceil(2) + bases > data.len() {
            return Err("CRAM record fields are outside its block".into());
        }
        Ok(RecordView {
            core: &record.core,
            data,
            name_len: name_field - padding,
            bases,
        })
    }

    fn clear(&mut self) {
        self.bytes.clear();
        self.records.clear();
    }
}

#[derive(Clone, Copy)]
struct RecordView<'a> {
    core: &'a htslib::bam1_core_t,
    data: &'a [u8],
    name_len: usize,
    bases: usize,
}

impl RecordView<'_> {
    fn name(&self) -> &[u8] {
        &self.data[..self.name_len]
    }

    /// Writes the bases and Phred+33 qualities as FASTQ text.
    fn unpack(&self, bases: &mut Vec<u8>, qualities: &mut Vec<u8>) {
        let data = &self.data[usize::from(self.core.l_qname)..];
        let (packed, data) = data.split_at(self.bases.div_ceil(2));
        unpack_bases(packed, self.bases, bases);
        // Record validation limits every quality to MAX_PHRED.
        qualities.clear();
        qualities.extend(data[..self.bases].iter().map(|q| q.wrapping_add(33)));
    }

    fn unpack_read(&self, read: &mut OwnedFastqRecord) {
        read.id.clear();
        read.id.extend_from_slice(self.name());
        self.unpack(&mut read.seq, &mut read.qual);
    }

    /// Passes the record to an HTSlib function that only reads it.
    fn with_htslib<T>(&self, call: impl FnOnce(*const htslib::bam1_t) -> T) -> Result<T, String> {
        // SAFETY: every field of this C struct is valid when zeroed.
        let mut record: htslib::bam1_t = unsafe { std::mem::zeroed() };
        record.core = *self.core;
        record.data = self.data.as_ptr().cast_mut();
        record.l_data = i32::try_from(self.data.len()).map_err(|_| "CRAM record is too long")?;
        record.m_data = u32::try_from(self.data.len()).map_err(|_| "CRAM record is too long")?;
        record.set_mempolicy(htslib::BAM_USER_OWNS_STRUCT | htslib::BAM_USER_OWNS_DATA);
        Ok(call(&record))
    }
}

/// Finished records for CRAM output, each with its destination.
#[derive(Debug, Default)]
pub(crate) struct CramOutputBlock {
    records: RecordBlock,
    outputs: Vec<CramOutput>,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct CramOutput {
    pub(crate) target: OutputTarget,
    pub(crate) mate: OutputMate,
    pub(crate) bases: usize,
    record: u32,
}

impl CramOutputBlock {
    /// Records in the order to write them.
    pub(crate) fn outputs(&self) -> &[CramOutput] {
        &self.outputs
    }

    pub(crate) fn clear(&mut self) {
        self.records.clear();
        self.outputs.clear();
    }

    /// Applies trimming and the metadata policy to one read and adds it.
    pub(crate) fn push_read(
        &mut self,
        target: OutputTarget,
        mate: OutputMate,
        record: &mut CramOwnedRecord,
        bounds: BiologicalBounds,
        stats: &mut MetadataStats,
    ) -> Result<(), String> {
        transform_record(record, bounds, None, stats)?;
        self.push(target, mate, record)
    }

    /// Does the same for both mates, which may describe each other in tags.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn push_pair(
        &mut self,
        target: OutputTarget,
        r1: &mut CramOwnedRecord,
        r2: &mut CramOwnedRecord,
        r1_bounds: BiologicalBounds,
        r2_bounds: BiologicalBounds,
        r1_first: bool,
        stats: &mut MetadataStats,
    ) -> Result<(), String> {
        let r1_changed = r1_bounds.changed(r1.read.seq.len());
        let r2_changed = r2_bounds.changed(r2.read.seq.len());
        let r2_mate = r2_changed.then_some((&r2.read, r2_bounds));
        transform_record(r1, r1_bounds, r2_mate, stats)?;
        let r1_mate = r1_changed.then_some((&r1.read, r1_bounds));
        transform_record(r2, r2_bounds, r1_mate, stats)?;
        if r1_first {
            self.push(target, OutputMate::R1, r1)?;
            self.push(target, OutputMate::R2, r2)
        } else {
            self.push(target, OutputMate::R2, r2)?;
            self.push(target, OutputMate::R1, r1)
        }
    }

    fn push(
        &mut self,
        target: OutputTarget,
        mate: OutputMate,
        record: &CramOwnedRecord,
    ) -> Result<(), String> {
        let output = CramOutput {
            target,
            mate,
            bases: record.source.seq_len(),
            record: self.records.push(&record.source)?,
        };
        self.outputs.push(output);
        Ok(())
    }

    #[cfg(test)]
    pub(crate) fn push_for_test(&mut self, target: OutputTarget, name: &[u8]) {
        let mut record = CramOwnedRecord::default();
        record.source.set(name, None, b"A", &[40]);
        self.push(target, OutputMate::Single, &record).unwrap();
    }

    #[cfg(test)]
    pub(crate) fn name_for_test(&self, output: &CramOutput) -> Vec<u8> {
        self.records.get(output.record).unwrap().name().to_vec()
    }
}

#[derive(Debug, Clone)]
pub(crate) struct CramHeader {
    header: bam::Header,
}

impl CramHeader {
    fn with_plexless_program(reader: &bam::Reader) -> Self {
        let view = reader.header();
        let mut header = bam::Header::from_template(view);
        let program_id = unique_program_id(view.as_bytes());
        let command = std::env::args()
            .map(|arg| arg.replace(['\t', '\n', '\r'], " "))
            .collect::<Vec<_>>()
            .join(" ");
        header.push_record(
            HeaderRecord::new(b"PG")
                .push_tag(b"ID", &program_id)
                .push_tag(b"PN", "plexless")
                .push_tag(b"VN", env!("CARGO_PKG_VERSION"))
                .push_tag(b"CL", command),
        );
        Self { header }
    }
}

pub(crate) fn inspect(path: &Path, mode: ReadMode) -> Result<CramHeader, String> {
    validate_cram_magic(path)?;
    let reader = bam::Reader::from_path(path)
        .map_err(|error| format!("Could not open CRAM input '{}': {error}", path.display()))?;
    if mode == ReadMode::Paired {
        validate_query_grouped_header(reader.header().as_bytes())?;
    }
    Ok(CramHeader::with_plexless_program(&reader))
}

/// Checks every record in file order and passes it to `visit`.
///
/// `keep_tags` is false when the output cannot hold auxiliary tags, which lets
/// HTSlib skip decoding them.
fn read_records(
    path: &Path,
    mode: ReadMode,
    decode_threads: usize,
    keep_tags: bool,
    mut visit: impl FnMut(&bam::Record) -> Result<(), String>,
) -> Result<(), String> {
    validate_cram_magic(path)?;
    let mut reader = bam::Reader::from_path(path)
        .map_err(|error| format!("Could not open CRAM input '{}': {error}", path.display()))?;
    if !keep_tags {
        skip_auxiliary_tags(&mut reader, path)?;
    }
    if decode_threads > 0 {
        reader.set_threads(decode_threads).map_err(|error| {
            format!(
                "Could not start {decode_threads} HTSlib CRAM decode worker(s) for '{}': {error}",
                path.display()
            )
        })?;
    }
    if mode == ReadMode::Paired {
        validate_query_grouped_header(reader.header().as_bytes())?;
    }

    let mut record = bam::Record::new();
    let mut ordinal = 0usize;
    while let Some(result) = reader.read(&mut record) {
        ordinal += 1;
        result.map_err(|error| {
            format!(
                "CRAM decode error in '{}' at record {ordinal}: {error}",
                path.display()
            )
        })?;
        validate_record(&record, mode, ordinal)?;
        visit(&record)?;
    }
    Ok(())
}

fn skip_auxiliary_tags(reader: &mut bam::Reader, path: &Path) -> Result<(), String> {
    // Every field that record validation, mate grouping, or FASTQ output reads.
    let required_fields = htslib::sam_fields_SAM_QNAME
        | htslib::sam_fields_SAM_FLAG
        | htslib::sam_fields_SAM_RNAME
        | htslib::sam_fields_SAM_POS
        | htslib::sam_fields_SAM_MAPQ
        | htslib::sam_fields_SAM_CIGAR
        | htslib::sam_fields_SAM_RNEXT
        | htslib::sam_fields_SAM_PNEXT
        | htslib::sam_fields_SAM_TLEN
        | htslib::sam_fields_SAM_SEQ
        | htslib::sam_fields_SAM_QUAL;
    for (option, value) in [
        (htslib::hts_fmt_option_CRAM_OPT_DECODE_MD, 0),
        (
            htslib::hts_fmt_option_CRAM_OPT_REQUIRED_FIELDS,
            required_fields,
        ),
    ] {
        reader.set_cram_options(option, value).map_err(|error| {
            format!(
                "Could not limit the CRAM fields decoded from '{}': {error}",
                path.display()
            )
        })?;
    }
    Ok(())
}

/// Joins neighbouring records that share a QNAME into pairs and orphans.
#[derive(Debug)]
struct MateGrouper<R> {
    name: Vec<u8>,
    records: Vec<(bool, R)>,
}

impl<R> Default for MateGrouper<R> {
    fn default() -> Self {
        Self {
            name: Vec::new(),
            records: Vec::with_capacity(2),
        }
    }
}

impl<R> MateGrouper<R> {
    /// Returns the current group if `name` does not belong to it.
    fn switch_to(&mut self, name: &[u8]) -> Result<Option<CramFragment<R>>, String> {
        if !self.records.is_empty() && self.name == name {
            return Ok(None);
        }
        let finished = self.finish()?;
        self.name.clear();
        self.name.extend_from_slice(name);
        Ok(finished)
    }

    fn add(&mut self, is_r1: bool, record: R) -> Result<(), String> {
        self.records.push((is_r1, record));
        if self.records.len() > 2 {
            return Err(format!(
                "CRAM QNAME '{}' contains more than two primary records",
                String::from_utf8_lossy(&self.name)
            ));
        }
        Ok(())
    }

    fn finish(&mut self) -> Result<Option<CramFragment<R>>, String> {
        let second = self.records.pop();
        let first = self.records.pop();
        Ok(match (first, second) {
            (None, None) => None,
            (Some((first_is_r1, first)), Some((second_is_r1, second))) => {
                if first_is_r1 == second_is_r1 {
                    let mate = if first_is_r1 { "R1" } else { "R2" };
                    return Err(format!(
                        "CRAM QNAME '{}' contains duplicate primary {mate} records",
                        String::from_utf8_lossy(&self.name)
                    ));
                }
                let (r1, r2) = if first_is_r1 {
                    (first, second)
                } else {
                    (second, first)
                };
                Some(CramFragment::Pair {
                    r1,
                    r2,
                    r1_first: first_is_r1,
                })
            }
            (_, Some((is_r1, record))) | (Some((is_r1, record)), None) => {
                Some(CramFragment::Orphan {
                    mate: if is_r1 {
                        OutputMate::R1
                    } else {
                        OutputMate::R2
                    },
                    record,
                })
            }
        })
    }
}

/// Checked CRAM reads on their way to the workers.
///
/// One thread reads CRAM and its speed limits the whole pipeline. It therefore
/// only checks each record, finds its mate, and copies the packed bytes, and the
/// workers unpack them.
#[derive(Debug, Default)]
pub(crate) struct PackedReadBlock {
    records: RecordBlock,
    fragments: Vec<CramFragment<u32>>,
}

impl PackedReadBlock {
    /// An empty block with room for about as much data as `self` holds.
    fn next(&self) -> Self {
        let bytes = self.records.bytes.len();
        Self {
            records: RecordBlock {
                bytes: Vec::with_capacity(bytes + bytes / 16),
                records: Vec::with_capacity(self.records.records.len()),
            },
            fragments: Vec::with_capacity(self.fragments.len()),
        }
    }

    /// Reads as single-end items, pairs, or orphans, holding record indexes.
    pub(crate) fn fragments(&self) -> &[CramFragment<u32>] {
        &self.fragments
    }

    /// Passes the name, bases, and Phred+33 qualities of each record to `emit`.
    pub(crate) fn unpack(
        &self,
        mut emit: impl FnMut(&[u8], &[u8], &[u8]) -> Result<(), String>,
    ) -> Result<(), String> {
        let mut bases = Vec::new();
        let mut qualities = Vec::new();
        for index in 0..self.records.records.len() {
            let index = u32::try_from(index).map_err(|_| "CRAM record index exceeds u32")?;
            let record = self.records.get(index)?;
            record.unpack(&mut bases, &mut qualities);
            emit(record.name(), &bases, &qualities)?;
        }
        Ok(())
    }

    /// The FASTQ form of one record.
    pub(crate) fn read(&self, index: u32) -> Result<OwnedFastqRecord, String> {
        let mut read = OwnedFastqRecord::default();
        self.records.get(index)?.unpack_read(&mut read);
        Ok(read)
    }

    /// Replaces `record` with a copy of one record, tags included.
    pub(crate) fn load(&self, index: u32, record: &mut CramOwnedRecord) -> Result<(), String> {
        let view = self.records.get(index)?;
        view.unpack_read(&mut record.read);
        let target: *mut htslib::bam1_t = record.source.inner_mut();
        // SAFETY: both records are valid, and HTSlib grows the target's buffer.
        let copied = view.with_htslib(|source| unsafe { htslib::bam_copy1(target, source) })?;
        if copied.is_null() {
            return Err("Could not allocate a CRAM record".into());
        }
        Ok(())
    }
}

/// Both bases held by each byte of HTSlib's four-bit sequence encoding.
const BASE_PAIRS: [[u8; 2]; 256] = {
    const BASES: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
    let mut pairs = [[0u8; 2]; 256];
    let mut byte = 0;
    while byte < 256 {
        pairs[byte] = [BASES[byte >> 4], BASES[byte & 15]];
        byte += 1;
    }
    pairs
};

fn unpack_bases(packed: &[u8], len: usize, bases: &mut Vec<u8>) {
    bases.clear();
    bases.resize(packed.len() * 2, 0);
    for (pair, byte) in bases.as_chunks_mut::<2>().0.iter_mut().zip(packed) {
        *pair = BASE_PAIRS[usize::from(*byte)];
    }
    bases.truncate(len);
}

/// Reads a CRAM file, `fragments_per_block` reads or pairs at a time.
pub(crate) fn read_packed_blocks(
    path: &Path,
    mode: ReadMode,
    decode_threads: usize,
    keep_tags: bool,
    fragments_per_block: usize,
    mut emit: impl FnMut(PackedReadBlock) -> Result<(), String>,
) -> Result<(), String> {
    let mut block = PackedReadBlock::default();
    let mut mates = MateGrouper::default();
    read_records(path, mode, decode_threads, keep_tags, |record| {
        if mode == ReadMode::Paired
            && let Some(item) = mates.switch_to(record.qname())?
        {
            block.fragments.push(item);
        }
        // Mates always share a block because only complete fragments close one.
        if mates.records.is_empty()
            && (block.fragments.len() >= fragments_per_block
                || block.records.bytes.len() >= PACKED_BLOCK_BYTE_LIMIT)
        {
            let next = block.next();
            emit(std::mem::replace(&mut block, next))?;
        }
        let index = block.records.push(record)?;
        match mode {
            ReadMode::Single => {
                block.fragments.push(CramFragment::Single(index));
                Ok(())
            }
            ReadMode::Paired => mates.add(record.is_first_in_template(), index),
        }
    })?;
    if let Some(item) = mates.finish()? {
        block.fragments.push(item);
    }
    if !block.fragments.is_empty() {
        emit(block)?;
    }
    Ok(())
}

fn validate_record(record: &bam::Record, mode: ReadMode, ordinal: usize) -> Result<(), String> {
    // Built only for a record that fails, because this runs for every read.
    let context = || {
        format!(
            "CRAM record {ordinal} ('{}')",
            String::from_utf8_lossy(record.qname())
        )
    };
    if record.qname().is_empty() {
        return Err(format!("{} has an empty QNAME", context()));
    }
    if record.is_secondary() {
        return Err(format!(
            "{} is secondary; only primary unmapped records are supported",
            context()
        ));
    }
    if record.is_supplementary() {
        return Err(format!(
            "{} is supplementary; only primary unmapped records are supported",
            context()
        ));
    }
    if !record.is_unmapped()
        || record.tid() != -1
        || record.pos() != -1
        || record.mapq() != 0
        || record.cigar_len() != 0
    {
        return Err(format!(
            "{} is aligned or carries alignment coordinates/CIGAR; aligned CRAM is not supported",
            context()
        ));
    }

    match mode {
        ReadMode::Single => {
            const PAIRED_SEMANTICS: u16 = 0x1 | 0x2 | 0x8 | 0x20 | 0x40 | 0x80;
            if record.flags() & PAIRED_SEMANTICS != 0
                || record.mtid() != -1
                || record.mpos() != -1
                || record.insert_size() != 0
            {
                return Err(format!(
                    "{} has paired-end flags or mate fields but --read-mode single was declared",
                    context()
                ));
            }
        }
        ReadMode::Paired => {
            if !record.is_paired() {
                return Err(format!(
                    "{} is not flagged paired but --read-mode paired was declared",
                    context()
                ));
            }
            if !record.is_mate_unmapped() {
                return Err(format!("{} does not mark its mate unmapped", context()));
            }
            let first = record.is_first_in_template();
            let second = record.is_last_in_template();
            if first == second {
                return Err(format!(
                    "{} must set exactly one of READ1 or READ2 in paired mode",
                    context()
                ));
            }
            if record.flags() & 0x2 != 0
                || record.mtid() != -1
                || record.mpos() != -1
                || record.insert_size() != 0
            {
                return Err(format!(
                    "{} has proper-pair or mapped-mate fields incompatible with raw unmapped CRAM",
                    context()
                ));
            }
        }
    }

    if record.seq_len() == 0 {
        return Err(format!("{} has no sequence", context()));
    }
    let qualities = record.qual();
    if qualities.len() != record.seq_len() {
        return Err(format!(
            "{} sequence/quality lengths do not match",
            context()
        ));
    }
    if qualities.iter().copied().max().unwrap_or_default() <= MAX_PHRED {
        return Ok(());
    }
    if qualities.contains(&255) {
        return Err(format!("{} has missing quality values", context()));
    }
    if let Some(quality) = qualities
        .iter()
        .copied()
        .find(|&quality| quality > MAX_PHRED)
    {
        return Err(format!(
            "{} has Phred quality {quality}; the supported SAM/FASTQ range is 0..={MAX_PHRED}",
            context()
        ));
    }
    Ok(())
}

fn validate_cram_magic(path: &Path) -> Result<(), String> {
    use std::io::Read as _;
    let mut file = fs::File::open(path)
        .map_err(|error| format!("Could not open CRAM input '{}': {error}", path.display()))?;
    let mut magic = [0u8; 4];
    file.read_exact(&mut magic)
        .map_err(|error| format!("Could not read CRAM header '{}': {error}", path.display()))?;
    if &magic != CRAM_MAGIC {
        return Err(format!(
            "Input '{}' is not a CRAM file (missing CRAM magic)",
            path.display()
        ));
    }
    Ok(())
}

fn validate_query_grouped_header(header: &[u8]) -> Result<(), String> {
    let hd = header
        .split(|byte| *byte == b'\n')
        .find(|line| line.starts_with(b"@HD\t"))
        .ok_or("Paired CRAM requires @HD SO:queryname or GO:query")?;
    let mut sort_order = None;
    let mut group_order = None;
    for field in hd.split(|byte| *byte == b'\t').skip(1) {
        if let Some(value) = field.strip_prefix(b"SO:") {
            sort_order = Some(value);
        }
        if let Some(value) = field.strip_prefix(b"GO:") {
            group_order = Some(value);
        }
    }
    if sort_order == Some(b"queryname") || group_order == Some(b"query") {
        return Ok(());
    }
    Err(format!(
        "Paired CRAM must be queryname-grouped (@HD SO:queryname or GO:query); found SO={} GO={}",
        sort_order
            .map(String::from_utf8_lossy)
            .as_deref()
            .unwrap_or("unspecified"),
        group_order
            .map(String::from_utf8_lossy)
            .as_deref()
            .unwrap_or("unspecified")
    ))
}

fn unique_program_id(header: &[u8]) -> String {
    let existing = header
        .split(|byte| *byte == b'\n')
        .filter(|line| line.starts_with(b"@PG\t"))
        .flat_map(|line| line.split(|byte| *byte == b'\t'))
        .filter_map(|field| field.strip_prefix(b"ID:"))
        .collect::<Vec<_>>();
    for suffix in 0u32.. {
        let candidate = if suffix == 0 {
            "plexless".to_string()
        } else {
            format!("plexless.{suffix}")
        };
        if !existing.contains(&candidate.as_bytes()) {
            return candidate;
        }
    }
    unreachable!()
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum MetadataAction {
    Preserved,
    Rewritten,
    Removed,
}

impl MetadataAction {
    fn label(self) -> &'static str {
        match self {
            Self::Preserved => "preserved",
            Self::Rewritten => "rewritten",
            Self::Removed => "removed",
        }
    }
}

#[derive(Debug, Default)]
pub(crate) struct MetadataStats {
    counts: BTreeMap<(MetadataAction, [u8; 2]), u64>,
}

impl MetadataStats {
    fn observe(&mut self, action: MetadataAction, tag: &[u8]) -> Result<(), String> {
        let tag: [u8; 2] = tag.try_into().map_err(|_| "Invalid auxiliary tag length")?;
        let count = self.counts.entry((action, tag)).or_default();
        *count = count.checked_add(1).ok_or("Metadata count overflow")?;
        Ok(())
    }

    pub(crate) fn merge(&mut self, other: Self) -> Result<(), String> {
        for (key, value) in other.counts {
            let count = self.counts.entry(key).or_default();
            *count = count.checked_add(value).ok_or("Metadata count overflow")?;
        }
        Ok(())
    }

    pub(crate) fn write_report(&self, output_dir: &Path) -> Result<(), String> {
        let mut report = String::from("Action\tTag\tCount\n");
        for ((action, tag), count) in &self.counts {
            report.push_str(action.label());
            report.push('\t');
            report.push_str(&String::from_utf8_lossy(tag));
            report.push('\t');
            report.push_str(&count.to_string());
            report.push('\n');
        }
        let path = output_dir.join("cram_metadata.tsv");
        fs::write(&path, report)
            .map_err(|error| format!("Could not write '{}': {error}", path.display()))?;

        for action in [
            MetadataAction::Preserved,
            MetadataAction::Rewritten,
            MetadataAction::Removed,
        ] {
            let summary = self
                .counts
                .iter()
                .filter(|((candidate, _), _)| *candidate == action)
                .map(|((_, tag), count)| format!("{}={count}", String::from_utf8_lossy(tag)))
                .collect::<Vec<_>>();
            eprintln!(
                "CRAM metadata {}: {}",
                action.label(),
                if summary.is_empty() {
                    "none".into()
                } else {
                    summary.join(", ")
                }
            );
        }
        Ok(())
    }
}

/// Compression threads shared by every CRAM output file.
///
/// HTSlib limits waiting containers per file, not in total. A long queue lets
/// one busy file use every thread, but long queues for hundreds of files could
/// fill memory when compression falls behind. Files open when their first read
/// arrives, so the busiest ones are almost always among the first. Those get the
/// long queues, and the rest are numerous enough to keep the threads busy.
pub(crate) struct CramEncodePool {
    pool: NonNull<htslib::hts_tpool>,
    deep_queue: i32,
    files_opened: AtomicUsize,
}

// HTSlib thread pools are made to be shared by files on different threads.
unsafe impl Send for CramEncodePool {}
unsafe impl Sync for CramEncodePool {}

impl CramEncodePool {
    /// `memory_budget` limits the containers waiting in long queues.
    pub(crate) fn new(
        threads: usize,
        output_files: usize,
        memory_budget: usize,
    ) -> Result<Arc<Self>, String> {
        let container_bytes = records_per_container(output_files) * WAITING_RECORD_BYTES;
        let deep_files = output_files.clamp(1, DEEP_QUEUE_FILES);
        let deep_queue =
            (memory_budget / deep_files / container_bytes).clamp(SHORT_QUEUE, threads.max(1) * 2);
        let deep_queue =
            i32::try_from(deep_queue).map_err(|_| "CRAM compression queue is too large")?;
        let threads =
            i32::try_from(threads).map_err(|_| "CRAM compression thread count is too large")?;
        let pool = NonNull::new(unsafe { htslib::hts_tpool_init(threads) })
            .ok_or("Could not start the CRAM compression threads")?;
        Ok(Arc::new(Self {
            pool,
            deep_queue,
            files_opened: AtomicUsize::new(0),
        }))
    }

    /// How many containers the next file to open may have waiting.
    fn next_queue(&self) -> i32 {
        if self.files_opened.fetch_add(1, Ordering::Relaxed) < DEEP_QUEUE_FILES {
            self.deep_queue
        } else {
            SHORT_QUEUE as i32
        }
    }
}

impl Drop for CramEncodePool {
    fn drop(&mut self) {
        unsafe { htslib::hts_tpool_destroy(self.pool.as_ptr()) }
    }
}

/// Depends only on the number of files, so that every machine and thread count
/// writes the same containers.
fn records_per_container(output_files: usize) -> usize {
    (RECORDS_BEING_FILLED / output_files.max(1))
        .clamp(MIN_RECORDS_PER_CONTAINER, MAX_RECORDS_PER_CONTAINER)
}

/// CRAM writer wrapper with an explicit, fallible close operation.
///
/// rust-htslib 1.0.1 closes `bam::Writer` only from `Drop` and discards the
/// return value from `hts_close`. CRAM finalization writes buffered containers
/// and the EOF block, so production success must observe that result directly.
struct FinalizingCramWriter {
    file: Option<NonNull<htslib::htsFile>>,
    header: HeaderView,
    path: PathBuf,
    // Closing the file waits for its queued containers, so the pool must
    // outlive it.
    _pool: Option<Arc<CramEncodePool>>,
}

// HTSlib handles may move between threads provided one thread owns and uses a
// handle at a time. This wrapper is moved once into Plexless's writer thread.
unsafe impl Send for FinalizingCramWriter {}

impl FinalizingCramWriter {
    fn open(
        path: PathBuf,
        header: &bam::Header,
        compression_level: u32,
        records_per_container: usize,
        pool: Option<Arc<CramEncodePool>>,
    ) -> Result<Self, String> {
        if compression_level > 9 {
            return Err(format!(
                "Invalid CRAM compression level {compression_level}; expected 0..=9"
            ));
        }
        let encoded_path = CString::new(path.as_os_str().as_encoded_bytes()).map_err(|_| {
            format!(
                "CRAM output path contains an embedded NUL byte: '{}'",
                path.display()
            )
        })?;
        let mode = c"wc";
        let raw = unsafe { htslib::hts_open(encoded_path.as_ptr(), mode.as_ptr()) };
        let file = NonNull::new(raw)
            .ok_or_else(|| format!("Could not create CRAM output '{}'", path.display()))?;
        // From here on, dropping the writer closes the file.
        let writer = Self {
            file: Some(file),
            header: HeaderView::from_header(header),
            path,
            _pool: pool.clone(),
        };
        let level = i32::try_from(compression_level).map_err(|_| "Invalid CRAM level")?;
        let records =
            i32::try_from(records_per_container).map_err(|_| "Invalid CRAM container size")?;
        for (option, value) in [
            (htslib::hts_fmt_option_HTS_OPT_COMPRESSION_LEVEL, level),
            (htslib::hts_fmt_option_CRAM_OPT_SEQS_PER_SLICE, records),
        ] {
            if unsafe { htslib::hts_set_opt(file.as_ptr(), option, value) } != 0 {
                return Err(format!(
                    "Could not set CRAM compression options for '{}'",
                    writer.path.display()
                ));
            }
        }
        if let Some(pool) = pool {
            let mut shared = htslib::htsThreadPool {
                pool: pool.pool.as_ptr(),
                qsize: pool.next_queue(),
            };
            if unsafe { htslib::hts_set_thread_pool(file.as_ptr(), &mut shared) } != 0 {
                return Err(format!(
                    "Could not share the CRAM compression threads with '{}'",
                    writer.path.display()
                ));
            }
        }
        if unsafe { htslib::sam_hdr_write(file.as_ptr(), writer.header.inner_ptr()) } < 0 {
            return Err(format!(
                "Could not write CRAM header to '{}'",
                writer.path.display()
            ));
        }
        Ok(writer)
    }

    fn write(&mut self, record: RecordView<'_>) -> Result<(), String> {
        let file = self.file.ok_or("CRAM writer is already finalized")?;
        // SAFETY: the file and header are open, and HTSlib copies the record.
        let status = record.with_htslib(|record| unsafe {
            htslib::sam_write1(file.as_ptr(), self.header.inner_ptr(), record)
        })?;
        if status < 0 {
            // Closing would also fail to write the end-of-file block, which
            // `close_cram` explains. The run has failed and the process will
            // exit, so leave the file open.
            self.file = None;
            return Err(format!(
                "Could not write CRAM record to '{}'",
                self.path.display()
            ));
        }
        Ok(())
    }

    fn finish(mut self) -> Result<(), String> {
        let file = self.file.take().ok_or("CRAM writer is already finalized")?;
        let status = close_cram(file);
        check_close_status(&self.path, status)
    }
}

/// Closes a CRAM file and returns HTSlib's status.
///
/// If writing the end-of-file block fails, HTSlib 1.19.1 closes the file a
/// second time while already closing it, which can crash or hang. A larger
/// buffer always has room for that block, so a full disk shows up afterwards,
/// when HTSlib flushes the buffer and reports the error correctly.
fn close_cram(file: NonNull<htslib::htsFile>) -> i32 {
    const CLOSING_BUFFER_BYTES: i32 = 4 * 1024 * 1024;
    // SAFETY: callers give up the file, so nothing uses it after it closes.
    unsafe {
        htslib::hts_set_opt(
            file.as_ptr(),
            htslib::hts_fmt_option_HTS_OPT_BLOCK_SIZE,
            CLOSING_BUFFER_BYTES,
        );
        htslib::hts_close(file.as_ptr())
    }
}

fn check_close_status(path: &Path, status: i32) -> Result<(), String> {
    if status != 0 {
        Err(format!(
            "Could not finalize CRAM output '{}': hts_close returned {status}: {}",
            path.display(),
            std::io::Error::last_os_error()
        ))
    } else {
        Ok(())
    }
}

impl Drop for FinalizingCramWriter {
    fn drop(&mut self) {
        if let Some(file) = self.file.take() {
            close_cram(file);
        }
    }
}

const CRAM_DESCRIPTOR_RESERVE: usize = 64;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct DescriptorPlan {
    required_soft: usize,
    raise_soft_to: Option<usize>,
}

fn descriptor_plan(
    writer_count: usize,
    requested_max_open_files: Option<usize>,
    soft_limit: usize,
    hard_limit: usize,
) -> Result<DescriptorPlan, String> {
    if let Some(requested) = requested_max_open_files
        && requested < writer_count
    {
        return Err(format!(
            "CRAM output requires {writer_count} simultaneously open writers, but --max-open-files is {requested}; CRAM append/reopen is not supported"
        ));
    }
    let required_soft = writer_count
        .checked_add(CRAM_DESCRIPTOR_RESERVE)
        .ok_or("CRAM file-descriptor requirement overflow")?;
    if hard_limit < required_soft {
        return Err(format!(
            "CRAM output requires a process file-descriptor limit of at least {required_soft} ({writer_count} writers plus {CRAM_DESCRIPTOR_RESERVE} input/report/safety descriptors), but RLIMIT_NOFILE is soft={soft_limit} hard={hard_limit}; raise the service/user hard limit or reduce the number of sample outputs"
        ));
    }
    Ok(DescriptorPlan {
        required_soft,
        raise_soft_to: (soft_limit < required_soft).then_some(required_soft),
    })
}

#[cfg(unix)]
fn preflight_cram_descriptors(
    writer_count: usize,
    requested_max_open_files: Option<usize>,
) -> Result<(), String> {
    let mut limits = libc::rlimit {
        rlim_cur: 0,
        rlim_max: 0,
    };
    if unsafe { libc::getrlimit(libc::RLIMIT_NOFILE, &mut limits) } != 0 {
        return Err(format!(
            "Could not inspect RLIMIT_NOFILE for CRAM output: {}",
            std::io::Error::last_os_error()
        ));
    }
    let soft = usize::try_from(limits.rlim_cur)
        .map_err(|_| "RLIMIT_NOFILE soft limit does not fit this platform")?;
    let hard = usize::try_from(limits.rlim_max)
        .map_err(|_| "RLIMIT_NOFILE hard limit does not fit this platform")?;
    let plan = descriptor_plan(writer_count, requested_max_open_files, soft, hard)?;
    if let Some(required) = plan.raise_soft_to {
        let raised = libc::rlimit {
            rlim_cur: required as libc::rlim_t,
            rlim_max: limits.rlim_max,
        };
        if unsafe { libc::setrlimit(libc::RLIMIT_NOFILE, &raised) } != 0 {
            return Err(format!(
                "Could not raise RLIMIT_NOFILE soft limit from {soft} to {required} for {writer_count} CRAM writers (hard limit {hard}): {}",
                std::io::Error::last_os_error()
            ));
        }
        eprintln!(
            "CRAM writer descriptors: writers={writer_count} reserve={CRAM_DESCRIPTOR_RESERVE} soft={soft}->{required} hard={hard}"
        );
    } else {
        eprintln!(
            "CRAM writer descriptors: writers={writer_count} reserve={CRAM_DESCRIPTOR_RESERVE} soft={soft} hard={hard}"
        );
    }
    Ok(())
}

#[cfg(not(unix))]
fn preflight_cram_descriptors(
    writer_count: usize,
    requested_max_open_files: Option<usize>,
) -> Result<(), String> {
    const CONSERVATIVE_NON_UNIX_WRITER_LIMIT: usize = 256;
    descriptor_plan(
        writer_count,
        requested_max_open_files,
        CONSERVATIVE_NON_UNIX_WRITER_LIMIT + CRAM_DESCRIPTOR_RESERVE,
        CONSERVATIVE_NON_UNIX_WRITER_LIMIT + CRAM_DESCRIPTOR_RESERVE,
    )
    .map(|_| ())
}

pub(crate) struct CramWriterManager {
    output_dir: PathBuf,
    sample_names: Vec<String>,
    header: bam::Header,
    writers: HashMap<OutputTarget, FinalizingCramWriter>,
    output_paths: HashMap<OutputTarget, PathBuf>,
    write_unassigned: bool,
    compression_level: u32,
    records_per_container: usize,
    pool: Option<Arc<CramEncodePool>>,
    close_threads: usize,
    records_written: u64,
    sample_count: usize,
    shard_index: usize,
    shard_count: usize,
}

impl CramWriterManager {
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn new(
        output_dir: PathBuf,
        samples: &SampleSheet,
        header: CramHeader,
        write_unassigned: bool,
        max_open_files: Option<usize>,
        compression_level: u32,
    ) -> Result<Self, String> {
        Self::new_shards(
            output_dir,
            samples,
            header,
            write_unassigned,
            max_open_files,
            compression_level,
            1,
            None,
        )?
        .pop()
        .ok_or_else(|| "Internal error: CRAM writer setup created no writer".into())
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn new_shards(
        output_dir: PathBuf,
        samples: &SampleSheet,
        header: CramHeader,
        write_unassigned: bool,
        max_open_files: Option<usize>,
        compression_level: u32,
        shard_count: usize,
        encode: Option<(usize, usize)>,
    ) -> Result<Vec<Self>, String> {
        if shard_count == 0 {
            return Err("CRAM writer shard count must be greater than zero".into());
        }
        let target_count = samples
            .samples
            .len()
            .checked_add(usize::from(write_unassigned))
            .ok_or("CRAM output count overflow")?;
        let sample_names = build_sample_names(samples, write_unassigned)?;
        preflight_cram_descriptors(target_count, max_open_files)?;
        prepare_output_dir(&output_dir)?;
        let sample_count = samples.samples.len();
        let pool = encode
            .map(|(threads, budget)| CramEncodePool::new(threads, target_count, budget))
            .transpose()?;
        let close_threads = encode.map_or(1, |(threads, _)| threads);
        Ok((0..shard_count)
            .map(|shard_index| Self {
                output_dir: output_dir.clone(),
                sample_names: sample_names.clone(),
                header: header.header.clone(),
                writers: HashMap::new(),
                output_paths: HashMap::new(),
                write_unassigned,
                compression_level,
                records_per_container: records_per_container(target_count),
                pool: pool.clone(),
                close_threads,
                records_written: 0,
                sample_count,
                shard_index,
                shard_count,
            })
            .collect())
    }

    /// Writes one of the block's outputs.
    pub(crate) fn write(
        &mut self,
        block: &CramOutputBlock,
        output: &CramOutput,
    ) -> Result<(), String> {
        validate_output_target_owner(
            output.target,
            self.sample_count,
            self.write_unassigned,
            self.shard_count,
            self.shard_index,
        )?;
        self.write_record(output.target, block.records.get(output.record)?)
    }

    pub(crate) fn finish(mut self) -> Result<(u64, u64, Duration), String> {
        let finalization_started = Instant::now();
        let writers = self.writers.drain().map(|(_, writer)| writer).collect();
        close_writers(writers, self.close_threads)?;
        let finalization_time = finalization_started.elapsed();
        let records_written = self.records_written;
        let paths = self.output_paths.into_values().collect::<Vec<_>>();
        let output_bytes = paths.iter().try_fold(0u64, |total, path| {
            let bytes = fs::metadata(path)
                .map_err(|error| format!("Could not inspect '{}': {error}", path.display()))?
                .len();
            total
                .checked_add(bytes)
                .ok_or_else(|| "CRAM output size overflow".to_string())
        })?;
        Ok((records_written, output_bytes, finalization_time))
    }

    fn write_record(&mut self, target: OutputTarget, record: RecordView<'_>) -> Result<(), String> {
        if target == OutputTarget::Unassigned && !self.write_unassigned {
            return Ok(());
        }
        if !self.writers.contains_key(&target) {
            self.open_writer(target)?;
        }
        self.writers
            .get_mut(&target)
            .ok_or("CRAM writer cache failure")?
            .write(record)
            .map_err(|error| format!("Could not write CRAM record: {error}"))?;
        self.records_written = self
            .records_written
            .checked_add(1)
            .ok_or("CRAM output record count overflow")?;
        Ok(())
    }

    fn open_writer(&mut self, target: OutputTarget) -> Result<(), String> {
        let name = match target {
            OutputTarget::Merged { .. } | OutputTarget::Auxiliary { .. } => {
                return Err("Extra FASTQ outputs cannot be written as native CRAM".into());
            }
            OutputTarget::Sample { sample_id } => self
                .sample_names
                .get(usize::try_from(sample_id).map_err(|_| "Invalid sample ID")?)
                .ok_or("Unknown sample ID")?
                .as_str(),
            OutputTarget::Unassigned => "unassigned",
        };
        let path = self.output_dir.join(format!("{name}.cram"));
        let writer = FinalizingCramWriter::open(
            path.clone(),
            &self.header,
            self.compression_level,
            self.records_per_container,
            self.pool.clone(),
        )?;
        self.output_paths.insert(target, path);
        self.writers.insert(target, writer);
        Ok(())
    }
}

/// Closes every file and returns the first error.
///
/// Closing compresses a file's last, partly filled container and waits for it.
/// Several threads do this at once so the shared pool stays busy.
fn close_writers(writers: Vec<FinalizingCramWriter>, threads: usize) -> Result<(), String> {
    let threads = threads.min(writers.len());
    if threads < 2 {
        return writers
            .into_iter()
            .map(FinalizingCramWriter::finish)
            .fold(Ok(()), Result::and);
    }
    let writers = Mutex::new(writers);
    let next = || writers.lock().ok().and_then(|mut writers| writers.pop());
    thread::scope(|scope| {
        let handles = (0..threads)
            .map(|_| {
                scope.spawn(|| {
                    let mut result = Ok(());
                    while let Some(writer) = next() {
                        result = result.and(writer.finish());
                    }
                    result
                })
            })
            .collect::<Vec<_>>();
        let mut result = Ok(());
        for handle in handles {
            result = result.and(
                handle
                    .join()
                    .unwrap_or_else(|_| Err("A CRAM file closing thread panicked".into())),
            );
        }
        result
    })
}

pub(crate) fn output_target_shard(
    target: OutputTarget,
    sample_count: usize,
    write_unassigned: bool,
    shard_count: usize,
) -> Result<usize, String> {
    if shard_count == 0 {
        return Err("CRAM writer shard count must be greater than zero".into());
    }
    let target_index = match target {
        OutputTarget::Merged { .. } | OutputTarget::Auxiliary { .. } => {
            return Err("Extra FASTQ outputs cannot be sharded as native CRAM".into());
        }
        OutputTarget::Sample { sample_id } => {
            let index = usize::try_from(sample_id).map_err(|_| "Invalid sample ID")?;
            if index >= sample_count {
                return Err(format!("Unknown sample ID {sample_id}"));
            }
            index
        }
        OutputTarget::Unassigned if write_unassigned => sample_count,
        OutputTarget::Unassigned => return Err("Unassigned output is disabled".into()),
    };
    Ok(target_index % shard_count)
}

fn validate_output_target_owner(
    target: OutputTarget,
    sample_count: usize,
    write_unassigned: bool,
    shard_count: usize,
    shard_index: usize,
) -> Result<(), String> {
    let owner = output_target_shard(target, sample_count, write_unassigned, shard_count)?;
    if owner != shard_index {
        return Err(format!(
            "CRAM destination owner violation: target {target:?} belongs to writer shard {owner}, not {shard_index}"
        ));
    }
    Ok(())
}

// Policy for an assigned record trimmed at either biological boundary:
// - OQ, BQ, E2, and U2 are position-for-position strings and are trimmed identically.
// - R2 and Q2 are rewritten from the transformed mate when both mates exist.
// - MM/ML/MN and alignment/position-dependent standard tags are removed because
//   Plexless cannot safely repair their coordinates/meaning in v1.
// - all other standard and unknown/custom tags are preserved byte-for-byte by
//   rust-htslib Record::set.
const INVALIDATED_TAGS: [&[u8; 2]; 26] = [
    b"MM", b"ML", b"MN", b"MD", b"NM", b"SA", b"MC", b"AS", b"XS", b"UQ", b"MQ", b"AM", b"SM",
    b"CM", b"NH", b"HI", b"IH", b"PT", b"CC", b"CP", b"CG", b"H0", b"H1", b"H2", b"PQ", b"TS",
];

fn transform_record(
    record: &mut CramOwnedRecord,
    bounds: BiologicalBounds,
    trimmed_mate: Option<(&OwnedFastqRecord, BiologicalBounds)>,
    stats: &mut MetadataStats,
) -> Result<(), String> {
    if bounds.start > bounds.end
        || bounds.end > record.read.seq.len()
        || bounds.end > record.read.qual.len()
    {
        return Err("Internal error: CRAM trim prefix exceeds record length".into());
    }
    let tags = record
        .source
        .aux_iter()
        .map(|entry| {
            entry
                .map(|(tag, _)| <[u8; 2]>::try_from(tag).expect("HTS auxiliary tags are two bytes"))
                .map_err(|error| format!("Could not inspect CRAM metadata: {error}"))
        })
        .collect::<Result<Vec<_>, _>>()?;

    let mut rewritten = Vec::<[u8; 2]>::new();
    let mut removed = Vec::<[u8; 2]>::new();
    if bounds.changed(record.read.seq.len()) {
        for tag in [b"OQ", b"BQ", b"E2", b"U2"] {
            if rewrite_trimmed_string(&mut record.source, tag, bounds, record.read.seq.len())? {
                rewritten.push(*tag);
            }
        }
        for tag in INVALIDATED_TAGS {
            if remove_if_present(&mut record.source, tag)? {
                removed.push(*tag);
            }
        }
    }

    if let Some((mate, bounds)) = trimmed_mate {
        if rewrite_string_if_present(&mut record.source, b"R2", &mate.seq[bounds.range()])? {
            rewritten.push(*b"R2");
        }
        if rewrite_string_if_present(&mut record.source, b"Q2", &mate.qual[bounds.range()])? {
            rewritten.push(*b"Q2");
        }
    }

    for tag in tags {
        let action = if removed.contains(&tag) {
            MetadataAction::Removed
        } else if rewritten.contains(&tag) {
            MetadataAction::Rewritten
        } else {
            MetadataAction::Preserved
        };
        stats.observe(action, &tag)?;
    }

    if !bounds.changed(record.read.seq.len()) {
        return Ok(());
    }
    let seq = &record.read.seq[bounds.range()];
    let normalized_qual = &record.read.qual[bounds.range()];
    let numeric_qual = normalized_qual
        .iter()
        .map(|quality| {
            quality
                .checked_sub(33)
                .ok_or("Internal error: normalized CRAM quality below Phred+33")
        })
        .collect::<Result<Vec<_>, _>>()?;
    let qname = record.source.qname().to_vec();
    record.source.set(&qname, None, seq, &numeric_qual);
    Ok(())
}

fn rewrite_trimmed_string(
    record: &mut bam::Record,
    tag: &[u8; 2],
    bounds: BiologicalBounds,
    original_len: usize,
) -> Result<bool, String> {
    let Some(value) = aux_string(record, tag)? else {
        return Ok(false);
    };
    if value.len() != original_len {
        return Err(format!(
            "CRAM tag {} has length {}, expected sequence length {original_len}",
            String::from_utf8_lossy(tag),
            value.len()
        ));
    }
    rewrite_string(record, tag, &value.as_bytes()[bounds.range()])?;
    Ok(true)
}

fn rewrite_string_if_present(
    record: &mut bam::Record,
    tag: &[u8; 2],
    value: &[u8],
) -> Result<bool, String> {
    if aux_string(record, tag)?.is_none() {
        return Ok(false);
    }
    rewrite_string(record, tag, value)?;
    Ok(true)
}

fn rewrite_string(record: &mut bam::Record, tag: &[u8; 2], value: &[u8]) -> Result<(), String> {
    let value = std::str::from_utf8(value).map_err(|_| {
        format!(
            "CRAM tag {} rewrite produced non-UTF-8 text",
            String::from_utf8_lossy(tag)
        )
    })?;
    record.update_aux(tag, Aux::String(value)).map_err(|error| {
        format!(
            "Could not rewrite CRAM tag {}: {error}",
            String::from_utf8_lossy(tag)
        )
    })
}

fn aux_string(record: &bam::Record, tag: &[u8; 2]) -> Result<Option<String>, String> {
    match record.aux(tag) {
        Ok(Aux::String(value)) => Ok(Some(value.to_string())),
        Ok(_) => Err(format!(
            "CRAM tag {} must have SAM type Z",
            String::from_utf8_lossy(tag)
        )),
        Err(rust_htslib::errors::Error::BamAuxTagNotFound) => Ok(None),
        Err(error) => Err(format!(
            "Could not read CRAM tag {}: {error}",
            String::from_utf8_lossy(tag)
        )),
    }
}

fn remove_if_present(record: &mut bam::Record, tag: &[u8; 2]) -> Result<bool, String> {
    match record.remove_aux(tag) {
        Ok(()) => Ok(true),
        Err(rust_htslib::errors::Error::BamAuxTagNotFound) => Ok(false),
        Err(error) => Err(format!(
            "Could not remove invalidated CRAM tag {}: {error}",
            String::from_utf8_lossy(tag)
        )),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// See `close_cram`. HTSlib's buffer is one filesystem block, usually 4 KiB.
    /// Files grow past that size in steps smaller than the end-of-file block, so
    /// in some of them it is that block that no longer fits.
    #[test]
    #[cfg(target_os = "linux")]
    fn full_disk_fails_without_hanging_or_crashing() {
        use std::os::fd::AsRawFd;

        let path = std::env::temp_dir().join(format!("plexless-full-{}", std::process::id()));
        let full = fs::File::options().write(true).open("/dev/full").unwrap();
        let mut state = 1u64;
        let mut bases = |count: usize| {
            (0..count)
                .map(|_| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                    b"ACGT"[(state >> 33) as usize % 4]
                })
                .collect::<Vec<_>>()
        };
        let mut record = bam::Record::new();
        let pool = CramEncodePool::new(2, 1, 1 << 28).unwrap();
        for step in 1..=400usize {
            // Four bases compress to one byte.
            let bases = bases(64 * step);
            record.set(b"read", None, &bases, &vec![30; bases.len()]);
            let mut block = RecordBlock::default();
            let index = block.push(&record).unwrap();

            let pool = Some(Arc::clone(&pool));
            let mut writer =
                FinalizingCramWriter::open(path.clone(), &bam::Header::new(), 1, 2_000, pool)
                    .unwrap();
            // The header is written, so replace the open file with a full disk.
            let descriptor = fs::read_dir("/proc/self/fd")
                .unwrap()
                .flatten()
                .find(|entry| fs::read_link(entry.path()).is_ok_and(|target| target == path))
                .and_then(|entry| entry.file_name().to_str()?.parse().ok())
                .unwrap();
            assert!(unsafe { libc::dup2(full.as_raw_fd(), descriptor) } >= 0);

            writer.write(block.get(index).unwrap()).unwrap();
            assert!(writer.finish().is_err());
        }
        fs::remove_file(path).unwrap();
    }

    #[test]
    fn only_the_first_files_get_long_compression_queues() {
        let pool = CramEncodePool::new(4, 768, 1 << 30).unwrap();
        let queues = (0..DEEP_QUEUE_FILES + 2)
            .map(|_| pool.next_queue())
            .collect::<Vec<_>>();
        assert_eq!(queues[..DEEP_QUEUE_FILES], [8; DEEP_QUEUE_FILES]);
        assert_eq!(queues[DEEP_QUEUE_FILES..], [2, 2]);

        // 16 files of 2 MB containers leave room for four each in 128 MB.
        let limited = CramEncodePool::new(24, 100, 128 << 20).unwrap();
        assert_eq!(limited.next_queue(), 4);
    }

    #[test]
    fn containers_shrink_as_output_files_multiply() {
        for (files, records) in [
            (1, 2_000),
            (128, 2_000),
            (256, 1_000),
            (768, 500),
            (9_999, 500),
        ] {
            assert_eq!(records_per_container(files), records, "{files} files");
        }
    }

    #[test]
    fn packed_blocks_unpack_to_the_bases_and_qualities_htslib_reports() {
        let every_base = b"=ACMGRSVTWYHKDBN";
        let mut block = PackedReadBlock::default();
        let mut expected = Vec::new();
        // Odd lengths leave half of the last packed byte unused.
        for len in 1..=33usize {
            let name = format!("read{len}");
            let seq = (0..len)
                .map(|offset| every_base[(len + offset * 3) % 16])
                .collect::<Vec<_>>();
            let qual = (0..len)
                .map(|offset| ((len * 31 + offset * 7) % 94) as u8)
                .collect::<Vec<_>>();
            let mut record = bam::Record::new();
            record.set(name.as_bytes(), None, &seq, &qual);
            assert_eq!(block.records.push(&record), Ok(len as u32 - 1));
            expected.push((
                record.qname().to_vec(),
                record.seq().as_bytes(),
                qual.iter().map(|quality| quality + 33).collect::<Vec<_>>(),
            ));
        }
        let mut unpacked = Vec::new();
        block
            .unpack(|name, bases, qualities| {
                unpacked.push((name.to_vec(), bases.to_vec(), qualities.to_vec()));
                Ok(())
            })
            .unwrap();
        assert_eq!(unpacked, expected);

        let mut loaded = CramOwnedRecord::default();
        for (index, (name, bases, qualities)) in expected.iter().enumerate().rev() {
            block.load(index as u32, &mut loaded).unwrap();
            assert_eq!(loaded.source.qname(), name);
            assert_eq!(&loaded.source.seq().as_bytes(), bases);
            assert_eq!((&loaded.read.id, &loaded.read.seq), (name, bases));
            assert_eq!(&loaded.read.qual, qualities);
        }
    }

    #[test]
    fn cram_output_targets_have_one_stable_writer_owner() {
        let owners = (0..6)
            .map(|sample_id| {
                output_target_shard(OutputTarget::Sample { sample_id }, 6, true, 4).unwrap()
            })
            .collect::<Vec<_>>();
        assert_eq!(owners, vec![0, 1, 2, 3, 0, 1]);
        assert_eq!(
            output_target_shard(OutputTarget::Unassigned, 6, true, 4).unwrap(),
            2
        );
    }

    #[test]
    fn cram_output_target_owner_rejects_invalid_destinations() {
        assert!(output_target_shard(OutputTarget::Sample { sample_id: 2 }, 2, true, 2).is_err());
        assert!(output_target_shard(OutputTarget::Unassigned, 2, false, 2).is_err());
        assert!(output_target_shard(OutputTarget::Sample { sample_id: 0 }, 2, true, 0).is_err());
    }

    #[test]
    fn exactly_one_writer_accepts_each_cram_destination() {
        for target in [
            OutputTarget::Sample { sample_id: 0 },
            OutputTarget::Sample { sample_id: 1 },
            OutputTarget::Sample { sample_id: 2 },
            OutputTarget::Unassigned,
        ] {
            let accepted = (0..3)
                .filter(|shard_index| {
                    validate_output_target_owner(target, 3, true, 3, *shard_index).is_ok()
                })
                .count();
            assert_eq!(accepted, 1, "target {target:?}");
        }
    }

    #[test]
    fn descriptor_preflight_raises_only_the_soft_limit() {
        let plan = descriptor_plan(1_500, None, 256, 4_096).unwrap();
        assert_eq!(plan.required_soft, 1_564);
        assert_eq!(plan.raise_soft_to, Some(1_564));

        let adequate = descriptor_plan(1_500, None, 2_048, 4_096).unwrap();
        assert_eq!(adequate.required_soft, 1_564);
        assert_eq!(adequate.raise_soft_to, None);
    }

    #[test]
    fn descriptor_preflight_rejects_insufficient_hard_limit() {
        let error = descriptor_plan(1_500, None, 256, 1_563).unwrap_err();
        assert!(error.contains("requires a process file-descriptor limit of at least 1564"));
        assert!(error.contains("soft=256 hard=1563"));
    }

    #[test]
    fn descriptor_preflight_honors_explicit_max_open_files() {
        let error = descriptor_plan(1_500, Some(750), 4_096, 4_096).unwrap_err();
        assert!(error.contains("--max-open-files is 750"));
        assert!(error.contains("append/reopen is not supported"));
    }

    #[test]
    fn explicit_finalization_status_is_fallible() {
        assert!(check_close_status(Path::new("success.cram"), 0).is_ok());
        let error = check_close_status(Path::new("failed.cram"), -1).unwrap_err();
        assert!(error.contains("Could not finalize CRAM output 'failed.cram'"));
        assert!(error.contains("hts_close returned -1"));
    }

    #[test]
    fn header_grouping_accepts_standard_queryname_declarations() {
        assert!(validate_query_grouped_header(b"@HD\tVN:1.6\tSO:queryname\n").is_ok());
        assert!(validate_query_grouped_header(b"@HD\tVN:1.6\tSO:unsorted\tGO:query\n").is_ok());
        assert!(validate_query_grouped_header(b"@HD\tVN:1.6\tSO:coordinate\n").is_err());
        assert!(validate_query_grouped_header(b"@RG\tID:one\n").is_err());
    }

    #[test]
    fn program_id_does_not_collide() {
        assert_eq!(unique_program_id(b"@HD\tVN:1.6\n"), "plexless");
        assert_eq!(
            unique_program_id(b"@PG\tID:plexless\n@PG\tID:plexless.1\n"),
            "plexless.2"
        );
    }
}
