//! Passthrough copy throughput: every record of a VCF/BCF copied into a new
//! file with `Writer::copy_record`. A measurement tool, not a test.
//!
//! `vcf_copy <in> <out.vcf|out.vcf.gz|out.bcf> [threads]`
//!
//! `threads` (default 1) decode the input; as many again compress the
//! output. Prints the records, how many of them were transferred instead of
//! re-encoded, and the seconds. `REENCODE=1` re-encodes every record (the
//! path an edit takes), `FULL_RECORD=1` reads `FullRecord`s instead of
//! `Raw`, and `READ_ONLY=1` reads the records without copying them.
#![allow(clippy::print_stdout, reason = "measurement tool")]

use seqair::vcf::{CopySource, Fields, FullRecord, OutputFormat, Raw, VcfFile, Writer};
use std::num::NonZeroUsize;
use std::time::Instant;

type Counts = (u64, u64);

fn copy<F: Fields + CopySource>(
    file: &VcfFile,
    output: &str,
    threads: usize,
) -> Result<Counts, Box<dyn std::error::Error>> {
    let format = if output.ends_with(".bcf") {
        OutputFormat::Bcf
    } else if output.ends_with(".gz") {
        OutputFormat::VcfGz
    } else {
        OutputFormat::Vcf
    };
    let mut records = file
        .reader::<F>()
        .threads(NonZeroUsize::new(threads).unwrap_or(NonZeroUsize::MIN))
        .open()?;
    let out = std::io::BufWriter::new(std::fs::File::create(output)?);
    let mut writer = Writer::new(out, format)
        .compression_threads(threads.saturating_sub(1))
        .write_header(records.header())?;
    let mut n = 0u64;
    let read_only = std::env::var_os("READ_ONLY").is_some();
    let reencode = std::env::var_os("REENCODE").is_some();
    while let Some(record) = records.next_record()? {
        if !read_only {
            let mut copy = writer.copy_record(record)?;
            if reencode {
                copy.reencode()?;
            }
            copy.emit()?;
        }
        n = n.saturating_add(1);
    }
    let transferred = writer.transferred_records();
    writer.finish()?;
    Ok((n, transferred))
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let (Some(input), Some(output)) = (args.next(), args.next()) else {
        return Err("usage: vcf_copy <in> <out> [threads]".into());
    };
    let threads: usize = args.next().map_or(Ok(1), |t| t.parse())?;
    let start = Instant::now();
    let file = VcfFile::open(&input)?;
    let (n, transferred) = if std::env::var_os("FULL_RECORD").is_some() {
        copy::<FullRecord>(&file, &output, threads)?
    } else {
        copy::<Raw>(&file, &output, threads)?
    };
    println!("{n}\t{transferred}\t{:.3}", start.elapsed().as_secs_f64());
    Ok(())
}
