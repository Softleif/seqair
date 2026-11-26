//! Passthrough copy throughput: every record of a VCF/BCF copied into a new
//! file with `Writer::copy_record`. A measurement tool, not a test.
//!
//! `vcf_copy <in> <out.vcf|out.vcf.gz|out.bcf> [threads]`
//!
//! With `threads` (default 1) above 1, the input is decoded and the output
//! compressed on a rayon pool of that many threads, besides the calling
//! thread. Prints the records and the seconds. `EDIT=format` rewrites GT
//! and FORMAT DP of every record (which the input must declare),
//! `EDIT=remove` removes INFO DP; `FULL_RECORD=1` reads `FullRecord`s
//! instead of `Raw`, `READ_ONLY=1` reads the records without copying them,
//! and `COPY_ALL=1` copies with `Writer::copy_all`, on the pool too.
//! `OWN_COMPRESSION=1` compresses the `copy_record` loop's output on the
//! writer's own threads (`compression_threads`) instead of the pool.
#![allow(clippy::print_stdout, reason = "measurement tool")]

use rayon_core::ThreadPool;
use seqair::vcf::{
    CopySource, Fields, FormatGt, FormatInt, FullRecord, Genotype, InfoInt, Keep, OutputFormat,
    Raw, RecordEdit, VcfError, VcfFile, Writer,
};
use std::num::NonZeroUsize;
use std::sync::Arc;
use std::time::Instant;

/// The edits `EDIT` asks for, made on every copy.
struct Edits {
    format: Option<(FormatGt, FormatInt)>,
    info_dp: Option<InfoInt>,
    genotypes: Vec<Genotype>,
    depths: Vec<i32>,
}

impl Edits {
    fn apply(&self, copy: &mut RecordEdit<'_>) -> Result<(), VcfError> {
        if let Some((gt, dp)) = &self.format {
            gt.encode(copy, &self.genotypes)?;
            dp.encode(copy, &self.depths)?;
        }
        if let Some(dp) = &self.info_dp {
            copy.remove_info(dp)?;
        }
        Ok(())
    }
}

fn copy<F: Fields + CopySource>(
    file: &VcfFile,
    output: &str,
    pool: Option<&Arc<ThreadPool>>,
) -> Result<u64, Box<dyn std::error::Error>> {
    let format = if output.ends_with(".bcf") {
        OutputFormat::Bcf
    } else if output.ends_with(".gz") {
        OutputFormat::VcfGz
    } else {
        OutputFormat::Vcf
    };
    let threads = pool.map_or(NonZeroUsize::MIN, |p| {
        NonZeroUsize::new(p.current_num_threads()).unwrap_or(NonZeroUsize::MIN)
    });
    let builder = file.reader::<F>();
    let builder = match pool {
        Some(pool) => builder.threads_in(threads, Arc::clone(pool)),
        None => builder,
    };
    let mut records = builder.open()?;
    let header = records.header().clone();
    let out = std::io::BufWriter::new(std::fs::File::create(output)?);
    let writer = Writer::new(out, format);
    let writer = match pool {
        Some(_) if std::env::var_os("OWN_COMPRESSION").is_some() => {
            writer.compression_threads(threads.get())
        }
        Some(pool) => writer.compression_threads_in(threads.get(), Arc::clone(pool)),
        None => writer,
    };
    let mut writer = writer.write_header(&header)?;
    let edit = std::env::var("EDIT").unwrap_or_default();
    let read_only = std::env::var_os("READ_ONLY").is_some();
    let format_keys = match edit.as_str() {
        "format" => {
            let gt: FormatGt = header.format_key("GT")?;
            let dp: FormatInt = header.format_key("DP")?;
            Some((gt, dp))
        }
        _ => None,
    };
    let genotype = Genotype { alleles: [Some(0), Some(1)].into(), phased: [true].into() };
    let edits = Edits {
        format: format_keys,
        info_dp: (edit == "remove").then(|| header.info_key("DP")).transpose()?,
        genotypes: vec![genotype; header.samples().len()],
        depths: vec![7; header.samples().len()],
    };
    let mut n = 0u64;
    while let Some(record) = records.next_record()? {
        if !read_only {
            let mut copy = writer.copy_record(record)?;
            edits.apply(&mut copy)?;
            copy.emit()?;
        }
        n = n.saturating_add(1);
    }
    writer.finish()?;
    Ok(n)
}

/// The copy through `Writer::copy_all`, reading `Raw`.
fn copy_all(
    file: &VcfFile,
    output: &str,
    pool: Option<&Arc<ThreadPool>>,
) -> Result<u64, Box<dyn std::error::Error>> {
    let format = if output.ends_with(".bcf") {
        OutputFormat::Bcf
    } else if output.ends_with(".gz") {
        OutputFormat::VcfGz
    } else {
        OutputFormat::Vcf
    };
    let threads = pool.map_or(NonZeroUsize::MIN, |p| {
        NonZeroUsize::new(p.current_num_threads()).unwrap_or(NonZeroUsize::MIN)
    });
    let builder = file.reader::<Raw>();
    let records = match pool {
        Some(pool) => builder.threads_in(threads, Arc::clone(pool)),
        None => builder,
    }
    .open()?;
    let header = records.header().clone();
    let out = std::io::BufWriter::new(std::fs::File::create(output)?);
    let writer = Writer::new(out, format);
    let writer = match pool {
        Some(pool) => writer.compression_threads_in(threads.get(), Arc::clone(pool)),
        None => writer,
    };
    let edit = std::env::var("EDIT").unwrap_or_default();
    let format_keys = match edit.as_str() {
        "format" => Some((header.format_key("GT")?, header.format_key("DP")?)),
        _ => None,
    };
    let genotype = Genotype { alleles: [Some(0), Some(1)].into(), phased: [true].into() };
    let edits = Edits {
        format: format_keys,
        info_dp: (edit == "remove").then(|| header.info_key("DP")).transpose()?,
        genotypes: vec![genotype; header.samples().len()],
        depths: vec![7; header.samples().len()],
    };
    let n = std::sync::atomic::AtomicU64::new(0);
    let copy = writer.write_header(&header)?.copy_all(records);
    let copy = match pool {
        Some(pool) => copy.threads_in(threads, Arc::clone(pool)),
        None => copy,
    };
    copy.run(
        || (),
        |(), (), edit| {
            edits.apply(edit)?;
            n.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            Ok(Keep::Yes)
        },
    )?;
    Ok(n.into_inner())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let (Some(input), Some(output)) = (args.next(), args.next()) else {
        return Err("usage: vcf_copy <in> <out> [threads]".into());
    };
    let threads: usize = args.next().map_or(Ok(1), |t| t.parse())?;
    let pool = match threads {
        0 | 1 => None,
        n => Some(Arc::new(rayon_core::ThreadPoolBuilder::new().num_threads(n).build()?)),
    };
    let start = Instant::now();
    let file = VcfFile::open(&input)?;
    let n = if std::env::var_os("COPY_ALL").is_some() {
        copy_all(&file, &output, pool.as_ref())?
    } else if std::env::var_os("FULL_RECORD").is_some() {
        copy::<FullRecord>(&file, &output, pool.as_ref())?
    } else {
        copy::<Raw>(&file, &output, pool.as_ref())?
    };
    println!("{n}\t{:.3}", start.elapsed().as_secs_f64());
    Ok(())
}
