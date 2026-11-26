//! Passthrough copy throughput: every record of a VCF/BCF copied into a new
//! file with `Writer::copy_record`. A measurement tool, not a test.
//!
//! `vcf_copy <in> <out.vcf|out.vcf.gz|out.bcf> [threads]`
//!
//! `threads` (default 1) decode the input; as many again compress the
//! output. Prints the records and the seconds. `EDIT=format` rewrites GT
//! and FORMAT DP of every record (which the input must declare),
//! `EDIT=remove` removes INFO DP; `FULL_RECORD=1` reads `FullRecord`s
//! instead of `Raw`, and `READ_ONLY=1` reads the records without copying them.
#![allow(clippy::print_stdout, reason = "measurement tool")]

use seqair::vcf::{
    CopySource, Fields, FormatGt, FormatInt, FullRecord, Genotype, InfoInt, OutputFormat, Raw,
    VcfFile, Writer,
};
use std::num::NonZeroUsize;
use std::time::Instant;

fn copy<F: Fields + CopySource>(
    file: &VcfFile,
    output: &str,
    threads: usize,
) -> Result<u64, Box<dyn std::error::Error>> {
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
    let header = records.header().clone();
    let out = std::io::BufWriter::new(std::fs::File::create(output)?);
    let mut writer = Writer::new(out, format)
        .compression_threads(threads.saturating_sub(1))
        .write_header(&header)?;
    let edit = std::env::var("EDIT").unwrap_or_default();
    let read_only = std::env::var_os("READ_ONLY").is_some();
    let keys = match edit.as_str() {
        "format" => {
            let gt: FormatGt = header.format_key("GT")?;
            let dp: FormatInt = header.format_key("DP")?;
            Some((gt, dp))
        }
        _ => None,
    };
    let info_dp: Option<InfoInt> = (edit == "remove").then(|| header.info_key("DP")).transpose()?;
    let genotype = Genotype { alleles: [Some(0), Some(1)].into(), phased: [true].into() };
    let genotypes = vec![genotype; header.samples().len()];
    let depths = vec![7; header.samples().len()];
    let mut n = 0u64;
    while let Some(record) = records.next_record()? {
        if !read_only {
            let mut copy = writer.copy_record(record)?;
            if let Some((gt, dp)) = &keys {
                gt.encode(&mut copy, &genotypes)?;
                dp.encode(&mut copy, &depths)?;
            }
            if let Some(dp) = &info_dp {
                copy.remove_info(dp)?;
            }
            copy.emit()?;
        }
        n = n.saturating_add(1);
    }
    writer.finish()?;
    Ok(n)
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let (Some(input), Some(output)) = (args.next(), args.next()) else {
        return Err("usage: vcf_copy <in> <out> [threads]".into());
    };
    let threads: usize = args.next().map_or(Ok(1), |t| t.parse())?;
    let start = Instant::now();
    let file = VcfFile::open(&input)?;
    let n = if std::env::var_os("FULL_RECORD").is_some() {
        copy::<FullRecord>(&file, &output, threads)?
    } else {
        copy::<Raw>(&file, &output, threads)?
    };
    println!("{n}\t{:.3}", start.elapsed().as_secs_f64());
    Ok(())
}
