//! A VCF.gz or BCF whose header spans BGZF blocks of any size, with or
//! without records, reads as bcftools reads it (`r[vcf_reader.formats+2]`,
//! `r[bgzf.stream.virtual_offset+2]`).
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::cast_sign_loss,
    clippy::cast_possible_truncation,
    reason = "test code; htslib's offsets are C integers"
)]

use rust_htslib::htslib;
use seqair::bam::bgzf::{BgzfStream, EofMarker};
use seqair::io::BgzfWriter;
use seqair::vcf::{Locus, OutputFormat, Raw, VcfFile, VcfReadError, VcfStream, Writer};
use std::io::{Cursor, Read as _, Seek as _, SeekFrom};

const HEADER: &str = "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=100>\n\
                      #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
const RECORD: &str = "chr1\t7\t.\tA\tC\t.\tPASS\t.\n";

/// `data` in BGZF blocks of `size` bytes (the last shorter), then the EOF
/// marker.
fn blocks(data: &[u8], size: usize) -> Vec<u8> {
    let mut writer = BgzfWriter::new(Vec::new());
    for chunk in data.chunks(size) {
        writer.write_all(chunk).unwrap();
        writer.flush_if_needed(usize::MAX).unwrap();
    }
    writer.finish().unwrap()
}

/// The decompressed bytes of the file `text` is, as VCF.gz or BCF.
fn decompressed(text: &str, format: OutputFormat) -> Vec<u8> {
    let file = VcfFile::from_bytes(text.as_bytes().to_vec(), None).unwrap();
    let mut writer = Writer::new(Vec::new(), format).write_header(file.header()).unwrap();
    let mut reader = file.reader::<Raw>().open().unwrap();
    while let Some(raw) = reader.next_record().unwrap() {
        writer.copy_record(raw).unwrap().emit().unwrap();
    }
    let (bgzf, _) = writer.finish().unwrap();
    let mut data = Vec::new();
    noodles::bgzf::io::Reader::new(bgzf.as_slice()).read_to_end(&mut data).unwrap();
    data
}

fn starts(mut read: impl FnMut() -> Result<Option<Locus>, VcfReadError>) -> Vec<String> {
    let mut starts = Vec::new();
    while let Some(locus) = read().unwrap() {
        starts.push(locus.start().to_string());
    }
    starts
}

/// The POS of every record, read from a file and from a stream of `bytes`.
fn positions(bytes: Vec<u8>) -> [Vec<String>; 2] {
    let file = VcfFile::from_bytes(bytes.clone(), None).unwrap();
    let mut from_file = file.reader::<Locus>().open().unwrap();
    let stream = VcfStream::new(std::io::Cursor::new(bytes));
    let mut from_stream = stream.reader::<Locus>().open().unwrap();
    [starts(|| from_file.read()), starts(|| from_stream.read())]
}

// r[verify vcf_reader.formats+2]
// r[verify bgzf.stream.virtual_offset+2]
/// The whole file, header and record, cut into blocks of every size from
/// one byte to all of it: a file and a stream read the same records,
/// none or one, as from one block.
#[test]
fn a_header_in_blocks_of_any_size_reads() {
    for format in [OutputFormat::VcfGz, OutputFormat::Bcf] {
        for records in ["", RECORD] {
            let data = decompressed(&format!("{HEADER}{records}"), format);
            let expected: Vec<String> = if records.is_empty() { vec![] } else { vec!["7".into()] };
            for size in 1..=data.len() {
                let got = positions(blocks(&data, size));
                let context = format!("{format:?}, {} records, blocks of {size}", expected.len());
                assert_eq!(got, [expected.clone(), expected.clone()], "{context}");
            }
        }
    }
}

/// htslib's `bgzf_tell` after reading `bytes` to the end.
fn htslib_tell_at_end(bytes: &[u8]) -> (u64, u16) {
    let file = tempfile::NamedTempFile::new().unwrap();
    std::fs::write(file.path(), bytes).unwrap();
    let path = std::ffi::CString::new(file.path().to_str().unwrap()).unwrap();
    // SAFETY: htslib's C API on a path it opens; the handle is closed below
    // and read only between.
    unsafe {
        let fp = htslib::bgzf_open(path.as_ptr(), c"r".as_ptr());
        assert!(!fp.is_null());
        let mut buf = [0u8; 4096];
        while htslib::bgzf_read(fp, buf.as_mut_ptr().cast(), buf.len()) > 0 {}
        // The `bgzf_tell` macro.
        let tell = ((*fp).block_address as u64, ((*fp).block_offset & 0xFFFF) as u16);
        assert_eq!(htslib::bgzf_close(fp), 0);
        tell
    }
}

// r[verify bgzf.stream.virtual_offset+2]
/// After a whole VCF.gz or BCF is read, with records or without and in
/// blocks of any size, the stream's virtual offset is htslib's `bgzf_tell`
/// at the end (the EOF marker's start), and a stream started there, which
/// requires the marker, ends cleanly.
#[test]
fn the_offset_at_the_end_is_htslibs_and_starts_a_clean_end() {
    for format in [OutputFormat::VcfGz, OutputFormat::Bcf] {
        for n in [0usize, 1, 2000] {
            let records: String =
                (1..=n).map(|pos| RECORD.replacen("\t7\t", &format!("\t{pos}\t"), 1)).collect();
            let data = decompressed(&format!("{HEADER}{records}"), format);
            for size in [1, 13, 64, 1000, data.len()] {
                let bytes = blocks(&data, size);
                let context = format!("{format:?}, {n} records, blocks of {size}");
                let mut stream = BgzfStream::builder(Cursor::new(bytes.clone()))
                    .eof_marker(EofMarker::Required)
                    .build();
                let mut read = 0;
                loop {
                    let n = stream.fill().unwrap().len();
                    if n == 0 {
                        break;
                    }
                    stream.advance(n);
                    read += n;
                }
                assert_eq!(read, data.len(), "{context}");
                let end = stream.virtual_offset().unwrap();
                let at = (end.block_offset(), end.within_block());
                assert_eq!(at, htslib_tell_at_end(&bytes), "{context}");

                let mut input = Cursor::new(bytes);
                input.seek(SeekFrom::Start(end.block_offset())).unwrap();
                let mut rest = BgzfStream::builder(input).eof_marker(EofMarker::Required).build();
                assert!(rest.fill().unwrap().is_empty(), "{context}");
                assert!(rest.is_finished(), "{context}");
            }
        }
    }
}
