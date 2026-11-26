//! A copy's errors name the record they concern
//! (`r[vcf_passthrough.error_position]`): in the loop over `copy_record`
//! and in `copy_all` at any thread count, from a VCF text or a BCF input,
//! into every output format.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    clippy::cast_possible_truncation,
    reason = "test code patching records"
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
use seqair::io::BgzfWriter;
use seqair::vcf::record_encoder::FormatFieldDef;
use seqair::vcf::{
    Arr, Genotype, Keep, Locus, Number, OptArr, OutputFormat, Raw, Scalar, Str, VcfError, VcfFile,
    Writer,
};
use std::io::{Read as _, Write};

const FORMATS: [OutputFormat; 3] = [OutputFormat::Vcf, OutputFormat::VcfGz, OutputFormat::Bcf];

/// What is wrong with the record the test picks.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Damage {
    /// An INFO key no header declares.
    Undeclared,
    /// POS 1 after a record further along its contig: an indexed output
    /// refuses it.
    Unsorted,
    /// Fine, but `each` fails on it.
    Each,
}

/// The records' text with record `k` damaged, and its CHROM and POS.
fn damaged_text(text: &str, k: usize, damage: Damage) -> (String, String, u64) {
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let first = lines.iter().position(|l| !l.starts_with('#')).unwrap();
    let line = &mut lines[first + k];
    let mut cols: Vec<String> = line.split('\t').map(str::to_owned).collect();
    match damage {
        Damage::Undeclared => cols[7].push_str(";XX=1"),
        Damage::Unsorted => cols[1] = "1".to_owned(),
        Damage::Each => {}
    }
    let (chrom, pos) = (cols[0].clone(), cols[1].parse().unwrap());
    *line = cols.join("\t");
    (lines.join("\n") + "\n", chrom, pos)
}

/// `text`, sorted and undamaged, as BCF, with record `k` damaged in its
/// bytes as [`damaged_text`] damages a line: its DP key made an index the
/// dictionary does not hold, or its POS 1.
fn damaged_bcf(text: &str, k: usize, damage: Damage) -> VcfFile {
    let file = VcfFile::from_bytes(text.as_bytes().to_vec(), None).unwrap();
    let mut writer =
        Writer::new(Vec::new(), OutputFormat::Bcf).write_header(file.header()).unwrap();
    let mut reader = file.reader::<Raw>().open().unwrap();
    while let Some(raw) = reader.next_record().unwrap() {
        writer.copy_record(raw).unwrap().emit().unwrap();
    }
    let (bgzf, _) = writer.finish().unwrap();
    let mut bcf = Vec::new();
    noodles::bgzf::io::Reader::new(bgzf.as_slice()).read_to_end(&mut bcf).unwrap();
    let l_text = u32::from_le_bytes(bcf[5..9].try_into().unwrap()) as usize;
    let mut at = 9 + l_text;
    for _ in 0..k {
        let l_shared = u32::from_le_bytes(bcf[at..at + 4].try_into().unwrap()) as usize;
        let l_indiv = u32::from_le_bytes(bcf[at + 4..at + 8].try_into().unwrap()) as usize;
        at += 8 + l_shared + l_indiv;
    }
    let shared = at + 8;
    match damage {
        Damage::Undeclared => {
            // Fixed fields (24 bytes), the missing ID, alleles A and C, one
            // filter: the first INFO key, DP, is an int8 at byte 32.
            assert_eq!(bcf[shared + 31], 0x11, "the first INFO key's type");
            bcf[shared + 32] = 0x7f;
        }
        Damage::Unsorted => bcf[shared + 4..shared + 8].copy_from_slice(&0i32.to_le_bytes()),
        Damage::Each => {}
    }
    let mut out = BgzfWriter::new(Vec::new());
    out.write_all(&bcf).unwrap();
    VcfFile::from_bytes(out.finish().unwrap(), None).unwrap()
}

/// The loop over `copy_record`.
fn copy_loop(file: &VcfFile, format: OutputFormat) -> Result<(), VcfError> {
    let mut writer = Writer::new(Vec::new(), format).write_header(file.header())?;
    let mut reader = file.reader::<Raw>().open()?;
    while let Some(raw) = reader.next_record()? {
        writer.copy_record(raw)?.emit()?;
    }
    writer.finish()?;
    Ok(())
}

/// `copy_all` on `threads` (0: the calling thread) in batches of about
/// `batch` bytes, its `each` failing on the record at `fail`.
fn copy_all(
    file: &VcfFile,
    format: OutputFormat,
    threads: usize,
    batch: usize,
    fail: Option<(&str, u64)>,
) -> Result<(), VcfError> {
    let writer = Writer::new(Vec::new(), format).write_header(file.header())?;
    let mut copy = writer.copy_all(file.reader::<(Locus, Raw)>().open()?).batch_bytes(batch);
    if threads > 0 {
        copy = copy.threads(n(threads));
    }
    copy.run(
        || (),
        |(), locus, _| {
            let here = (locus.contig().name().as_str(), locus.start().to_string());
            match fail {
                Some((chrom, pos)) if here == (chrom, pos.to_string()) => {
                    Err(VcfError::EmptyFilterList)
                }
                _ => Ok(Keep::Yes),
            }
        },
    )?;
    Ok(())
}

/// That `result` failed naming record `k` at `chrom:pos`, and says so first.
#[track_caller]
fn assert_names(result: Result<(), VcfError>, k: usize, chrom: &str, pos: u64, context: &str) {
    let error = result.expect_err(context);
    let at = error.record_at().unwrap_or_else(|| panic!("{context}: {error:?}"));
    let (name, start) = at.locus.as_ref().unwrap();
    assert_eq!((name.as_str(), start.to_string()), (chrom, pos.to_string()), "{context}: {error}");
    assert_eq!(at.number, Some(k as u64 + 1), "{context}: {error}");
    let text = error.to_string();
    let prefix = format!("{chrom}:{pos}: ");
    let wrapped = matches!(error, VcfError::AtRecord(_));
    assert!(!wrapped || text.starts_with(&prefix), "{context}: {text}");
}

// r[verify vcf_passthrough.error_position]
// r[verify vcf_passthrough.copy_all.failure+2]
/// One record of a VCF text or BCF input, at any index, carries an
/// undeclared key, is out of order, or fails `each`: the copy's error
/// names that record, its contig, POS and number, in the loop over
/// `copy_record` and in `copy_all` on any number of threads and batches,
/// into every output format (an out-of-order record only into an indexed
/// one; plain VCF takes it).
#[hegel::test(test_cases = pinned::cases(60))]
fn a_copy_error_names_its_record(tc: TestCase) {
    let damage =
        tc.draw(gs::sampled_from(vec![Damage::Undeclared, Damage::Unsorted, Damage::Each]));
    let records = tc.draw(gs::integers::<usize>().min_value(6).max_value(300));
    let n_samples = tc.draw(gs::integers::<usize>().max_value(2));
    let text = many_records(records, n_samples, tc.draw(gs::integers::<u64>()));
    // An unsorted record is two or more into the second contig's half, so
    // the record before it is on its contig past POS 1.
    let lowest = if damage == Damage::Unsorted { records / 2 + 2 } else { 0 };
    let k = tc.draw(gs::integers::<usize>().min_value(lowest).max_value(records - 1));
    let (damaged, chrom, pos) = damaged_text(&text, k, damage);
    let file = if tc.draw(gs::booleans()) {
        damaged_bcf(&text, k, damage)
    } else {
        VcfFile::from_bytes(damaged.into_bytes(), None).unwrap()
    };
    let fail = (damage == Damage::Each).then_some((chrom.as_str(), pos));
    for format in FORMATS {
        let refused = damage != Damage::Unsorted || format != OutputFormat::Vcf;
        if damage != Damage::Each {
            let result = copy_loop(&file, format);
            if refused {
                assert_names(result, k, &chrom, pos, &format!("loop {format:?}"));
            } else {
                result.unwrap();
            }
        }
        for threads in [0, 1, 3, 8] {
            let batch = tc.draw(gs::integers::<usize>().min_value(1).max_value(8192));
            let result = copy_all(&file, format, threads, batch, fail);
            let context = format!("copy_all {format:?} on {threads} threads, batch {batch}");
            if refused {
                assert_names(result, k, &chrom, pos, &context);
            } else {
                result.unwrap();
            }
        }
    }
}

/// A sink that takes `room` bytes and fails every write after.
struct Full {
    room: usize,
}

impl Write for Full {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        if self.room == 0 {
            return Err(std::io::ErrorKind::StorageFull.into());
        }
        let n = buf.len().min(self.room);
        self.room -= n;
        Ok(n)
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

// r[verify vcf_passthrough.error_position]
/// An output that fails to write fails the copy with that I/O error, not
/// with a record named: the record is not what is wrong.
#[test]
fn a_failed_write_names_no_record() {
    let text = many_records(5_000, 1, 7);
    let file = VcfFile::from_bytes(text.into_bytes(), None).unwrap();
    for format in FORMATS {
        let mut failed = Vec::new();
        let writer = Writer::new(Full { room: 2_000 }, format).write_header(file.header()).unwrap();
        let mut writer = Some(writer);
        let mut reader = file.reader::<Raw>().open().unwrap();
        while let Some(raw) = reader.next_record().unwrap() {
            if let Err(e) = writer.as_mut().unwrap().copy_record(raw).unwrap().emit() {
                failed.push(e);
                break;
            }
        }
        if failed.is_empty() {
            failed.push(writer.take().unwrap().finish().err().unwrap());
        }
        let writer = Writer::new(Full { room: 2_000 }, format).write_header(file.header()).unwrap();
        let reader = file.reader::<Raw>().open().unwrap();
        failed.push(
            writer
                .copy_all(reader)
                .threads(n(4))
                .run(|| (), |(), _, _| Ok(Keep::Yes))
                .err()
                .unwrap(),
        );
        for error in failed {
            assert!(error.record_at().is_none(), "{format:?}: {error:?}");
            assert!(matches!(error, VcfError::Io(_) | VcfError::Bgzf(_)), "{format:?}: {error:?}");
        }
    }
}

// r[verify vcf_passthrough.error_position]
// r[verify record_encoder.format_methods+3]
/// A FORMAT edit with a value too many or too few, in the loop over
/// `copy_record`, fails with `SampleCountMismatch` naming the record it was
/// made on, whichever FORMAT handle made it: scalars and their `_opt`
/// forms, GT, arrays, arrays with missing elements, strings, and a single
/// sample's values on a record of several.
#[hegel::test(test_cases = pinned::cases(60))]
fn a_sample_count_mismatch_names_its_record(tc: TestCase) {
    let handle = tc.draw(gs::integers::<u8>().max_value(12));
    // A single sample's values are wrong only where there are several.
    let fewest = if handle >= 10 { 2 } else { 1 };
    let n_samples = tc.draw(gs::integers::<usize>().min_value(fewest).max_value(3));
    let records = tc.draw(gs::integers::<usize>().min_value(1).max_value(50));
    let text = many_records(records, n_samples, tc.draw(gs::integers::<u64>()));
    let k = tc.draw(gs::integers::<usize>().max_value(records - 1));
    let wrong = if tc.draw(gs::booleans()) { n_samples + 1 } else { n_samples - 1 };
    let file = VcfFile::from_bytes(text.into_bytes(), None).unwrap();
    let mut b = file.header().to_builder().formats();
    let ff = b.register_format(&FormatFieldDef::<Scalar<f32>>::new("FF", "f")).unwrap();
    let any = Number::Unknown;
    let ia = b.register_format(&FormatFieldDef::<Arr<i32>>::with_number("IA", any, "f")).unwrap();
    let fa = b.register_format(&FormatFieldDef::<Arr<f32>>::with_number("FA", any, "f")).unwrap();
    let oi =
        b.register_format(&FormatFieldDef::<OptArr<i32>>::with_number("OI", any, "f")).unwrap();
    let of =
        b.register_format(&FormatFieldDef::<OptArr<f32>>::with_number("OF", any, "f")).unwrap();
    let ss = b.register_format(&FormatFieldDef::<Str>::with_number("SS", any, "f")).unwrap();
    let header = b.build().unwrap();
    let dp: seqair::vcf::FormatInt = header.format_key("DP").unwrap();
    let gt: seqair::vcf::FormatGt = header.format_key("GT").unwrap();
    for format in FORMATS {
        let mut writer = Writer::new(Vec::new(), format).write_header(&header).unwrap();
        let mut reader = file.reader::<(Locus, Raw)>().open().unwrap();
        let mut i = 0;
        let mut failed = None;
        while let Some((locus, raw)) = reader.next_record().unwrap() {
            let mut edit = writer.copy_record(raw).unwrap();
            if i == k {
                let e = &mut edit;
                let result = match handle {
                    0 => dp.encode(e, &vec![1; wrong]),
                    1 => dp.encode_opt(e, &vec![None; wrong]),
                    2 => gt.encode(e, &vec![Genotype::haploid(0); wrong]),
                    3 => ff.encode(e, &vec![0.5; wrong]),
                    4 => ff.encode_opt(e, &vec![Some(0.5); wrong]),
                    5 => ia.encode(e, &vec![&[1, 2][..]; wrong]),
                    6 => fa.encode(e, &vec![&[0.5][..]; wrong]),
                    7 => oi.encode(e, &vec![&[Some(1), None][..]; wrong]),
                    8 => of.encode(e, &vec![&[None][..]; wrong]),
                    9 => ss.encode(e, &vec!["x"; wrong]),
                    10 => ia.encode_single_sample(e, &[1]),
                    11 => fa.encode_single_sample(e, &[0.5]),
                    _ => of.encode_single_sample(e, &[Some(0.5)]),
                };
                let error = result.unwrap_err();
                failed = Some((error, locus.contig().name().clone(), locus.start().to_string()));
            }
            edit.emit().unwrap();
            i += 1;
        }
        let (error, chrom, pos) = failed.unwrap();
        assert!(
            matches!(error.without_record(), VcfError::SampleCountMismatch { .. }),
            "{error:?}"
        );
        let at = error.record_at().unwrap_or_else(|| panic!("{format:?}: {error:?}"));
        assert_eq!(at.number, Some(k as u64 + 1), "{error}");
        assert!(error.to_string().starts_with(&format!("{chrom}:{pos}: ")), "{error}");
    }
}
