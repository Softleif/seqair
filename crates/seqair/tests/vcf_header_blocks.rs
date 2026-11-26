//! A VCF.gz or BCF whose header spans BGZF blocks of any size, with or
//! without records, reads as bcftools reads it (`r[vcf_reader.formats+2]`,
//! `r[bgzf.stream.virtual_offset+2]`).
#![allow(clippy::unwrap_used, clippy::panic, reason = "test code")]

use seqair::io::BgzfWriter;
use seqair::vcf::{Locus, OutputFormat, Raw, VcfFile, VcfReadError, VcfStream, Writer};
use std::io::Read as _;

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
