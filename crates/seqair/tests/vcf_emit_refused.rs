//! A record `emit` refuses reaches neither the output nor the index
//! (`r[record_encoder.emit+2]`): a record out of order, into an indexed
//! output, written as a new record, copied in a loop, or by `copy_all`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    clippy::cast_possible_truncation,
    reason = "test code"
)]

#[allow(
    clippy::unwrap_used,
    clippy::arithmetic_side_effects,
    clippy::format_push_string,
    clippy::cast_possible_truncation,
    clippy::print_stderr,
    clippy::exit,
    dead_code,
    reason = "test helpers; each includer uses its part"
)]
#[path = "support/copy_all.rs"]
mod copy_all;
#[path = "../src/pinned.rs"]
mod pinned;

use copy_all::{many_records, n};
use hegel::prelude::*;
use seqair::io::{BgzfWriter, IndexError};
use seqair::vcf::{Alleles, Keep, Locus, OutputFormat, Raw, VcfError, VcfFile, Writer};
use seqair_types::Base;
use std::io::Read as _;

const INDEXED: [OutputFormat; 2] = [OutputFormat::VcfGz, OutputFormat::Bcf];

/// The output and its index, after the header.
type Written = (Vec<u8>, Vec<u8>);

fn file_of(lines: &[&str]) -> VcfFile {
    VcfFile::from_bytes((lines.join("\n") + "\n").into_bytes(), None).unwrap()
}

fn index_bytes(index: Option<seqair::vcf::CoordinateIndex>) -> Vec<u8> {
    let mut bytes = Vec::new();
    index.unwrap().write(&mut bytes).unwrap();
    bytes
}

/// Copy every record, going on past those `emit` refuses; their errors.
fn copy_past_errors(file: &VcfFile, format: OutputFormat) -> (Written, Vec<VcfError>) {
    let mut out = Vec::new();
    let mut errors = Vec::new();
    let mut writer = Writer::new(&mut out, format).write_header(file.header()).unwrap();
    let mut reader = file.reader::<Raw>().open().unwrap();
    while let Some(raw) = reader.next_record().unwrap() {
        if let Err(e) = writer.copy_record(raw).unwrap().emit() {
            errors.push(e);
        }
    }
    let index = index_bytes(writer.finish().unwrap().1);
    ((out, index), errors)
}

/// Write every record anew, as a site with its contig and POS, going on
/// past those `emit` refuses; their errors.
fn write_past_errors(file: &VcfFile, format: OutputFormat) -> (Written, Vec<VcfError>) {
    let (mut out, mut errors) = (Vec::new(), Vec::new());
    let header = file.header();
    let mut writer = Writer::new(&mut out, format).write_header(header).unwrap();
    let alleles = Alleles::snv(Base::A, Base::C).unwrap();
    let mut reader = file.reader::<Locus>().open().unwrap();
    while let Some(locus) = reader.next_record().unwrap() {
        let contig = header.contig(locus.contig().name()).unwrap();
        let pos = locus.start().pos1().unwrap();
        let record = writer.begin_record(&contig, pos, &alleles, None).unwrap();
        if let Err(e) = record.filter_pass().emit() {
            errors.push(e);
        }
    }
    let index = index_bytes(writer.finish().unwrap().1);
    ((out, index), errors)
}

/// `copy_all` of every record, failing at the refused one: what the
/// dropped writer left.
fn copy_all_until_error(file: &VcfFile, format: OutputFormat, threads: usize) -> Vec<u8> {
    let mut out = Vec::new();
    let writer = Writer::new(&mut out, format).write_header(file.header()).unwrap();
    let mut copy = writer.copy_all(file.reader::<Raw>().open().unwrap()).batch_bytes(512);
    if threads > 0 {
        copy = copy.threads(n(threads));
    }
    let error = copy.run(|| (), |(), (), _| Ok(Keep::Yes)).err().unwrap();
    assert_is_unsorted(&error);
    out
}

/// Copy every record, then drop the writer unfinished.
fn copy_then_drop(file: &VcfFile, format: OutputFormat) -> Vec<u8> {
    let mut out = Vec::new();
    let mut writer = Writer::new(&mut out, format).write_header(file.header()).unwrap();
    let mut reader = file.reader::<Raw>().open().unwrap();
    while let Some(raw) = reader.next_record().unwrap() {
        writer.copy_record(raw).unwrap().emit().unwrap();
    }
    drop(writer);
    out
}

#[track_caller]
fn assert_is_unsorted(error: &VcfError) {
    assert!(
        matches!(error.without_record(), VcfError::Index(IndexError::UnsortedInput { .. })),
        "{error:?}"
    );
}

// r[verify record_encoder.emit+2]
// r[verify vcf_passthrough.edit.emit]
/// One record out of order at a random index: its `emit` fails, and the
/// output and index are those of the records without it, written anew or
/// copied; `copy_all` stops there, with the output the records before it
/// leave.
#[hegel::test(test_cases = pinned::cases(40))]
fn a_record_the_index_refuses_is_not_written(tc: TestCase) {
    let records = tc.draw(gs::integers::<usize>().min_value(6).max_value(400));
    let text = many_records(
        records,
        tc.draw(gs::integers::<usize>().max_value(2)),
        tc.draw(gs::integers::<u64>()),
    );
    let lines: Vec<&str> = text.lines().collect();
    let first = lines.iter().position(|l| !l.starts_with('#')).unwrap();
    // Two or more into the second contig's half: the record before it is
    // on its contig past POS 1.
    let k =
        first + tc.draw(gs::integers::<usize>().min_value(records / 2 + 2).max_value(records - 1));
    let unsorted =
        lines[k].replacen(&format!("\t{}\t", lines[k].split('\t').nth(1).unwrap()), "\t1\t", 1);
    let mut damaged = lines.clone();
    damaged[k] = &unsorted;
    let damaged = file_of(&damaged);
    let mut without = lines.clone();
    without.remove(k);
    let without = file_of(&without);
    let before = file_of(&lines[..k]);
    for format in INDEXED {
        let (got, errors) = copy_past_errors(&damaged, format);
        assert_eq!(errors.len(), 1, "{format:?}");
        assert_is_unsorted(&errors[0]);
        assert!(got == copy_past_errors(&without, format).0, "{format:?}: copied");

        let (got, errors) = write_past_errors(&damaged, format);
        assert_eq!(errors.len(), 1, "{format:?}");
        assert_is_unsorted(&errors[0]);
        assert!(got == write_past_errors(&without, format).0, "{format:?}: written anew");

        let expected = copy_then_drop(&before, format);
        for threads in [0, 1, 4] {
            let got = copy_all_until_error(&damaged, format, threads);
            assert!(got == expected, "{format:?}: copy_all on {threads} threads");
        }
    }
}

/// The minimal case: a BCF of `chr2:1` then `chr1:1`, copied to VCF.gz:
/// the second record's `emit` fails, and the output holds the first only.
#[test]
fn a_record_on_an_earlier_contig_is_not_written() {
    let header = "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=100>\n\
                  ##contig=<ID=chr2,length=100>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
    let sorted = format!("{header}\nchr1\t1\t.\tA\tC\t.\tPASS\t.\nchr2\t1\t.\tA\tC\t.\tPASS\t.\n");
    let sorted = VcfFile::from_bytes(sorted.into_bytes(), None).unwrap();
    let ((bgzf, _), errors) = copy_past_errors(&sorted, OutputFormat::Bcf);
    assert!(errors.is_empty());
    // Swap the two records' CHROM: the BCF holds chr2:1, then chr1:1.
    let mut bcf = Vec::new();
    noodles::bgzf::io::Reader::new(bgzf.as_slice()).read_to_end(&mut bcf).unwrap();
    let mut at = 9 + u32::from_le_bytes(bcf[5..9].try_into().unwrap()) as usize;
    for tid in [1i32, 0] {
        let l_shared = u32::from_le_bytes(bcf[at..at + 4].try_into().unwrap()) as usize;
        let l_indiv = u32::from_le_bytes(bcf[at + 4..at + 8].try_into().unwrap()) as usize;
        bcf[at + 8..at + 12].copy_from_slice(&tid.to_le_bytes());
        at += 8 + l_shared + l_indiv;
    }
    let mut unsorted = BgzfWriter::new(Vec::new());
    unsorted.write_all(&bcf).unwrap();
    let file = VcfFile::from_bytes(unsorted.finish().unwrap(), None).unwrap();

    let ((out, _), errors) = copy_past_errors(&file, OutputFormat::VcfGz);
    assert_eq!(errors.len(), 1);
    assert_is_unsorted(&errors[0]);
    assert_eq!(errors[0].to_string().split(": ").next(), Some("chr1:1"));
    let mut text = String::new();
    noodles::bgzf::io::Reader::new(out.as_slice()).read_to_string(&mut text).unwrap();
    assert!(text.contains("chr2\t1\t"), "{text}");
    assert!(!text.contains("chr1\t1\t"), "{text}");
}
