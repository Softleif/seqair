// Edited copies pinned to what seqair 0.11.0 wrote. The same file, word
// for word, ran against a build of the `seqair-v0.11.0` tag to take the
// pins, so it uses only API that version has.

use seqair::vcf::{
    FieldMap, FormatFloat, FormatFloats, FormatGt, FormatInt, FormatInts, FormatString, FullRecord,
    Genotype, IndexKind, InfoFlag, InfoInt, InfoString, OutputFormat, RecordEdit, VcfError,
    VcfFile, VcfHeader, Writer,
};
use std::fmt::Write as _;

const HEADER: &str = "##fileformat=VCFv4.3
##FILTER=<ID=q10,Description=\"q\">
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">
##INFO=<ID=AF,Number=A,Type=Float,Description=\"a\">
##INFO=<ID=DB,Number=0,Type=Flag,Description=\"f\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">
##INFO=<ID=S1,Number=.,Type=String,Description=\"s\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">
##FORMAT=<ID=GL,Number=G,Type=Float,Description=\"g\">
##FORMAT=<ID=XS,Number=1,Type=String,Description=\"x\">
##contig=<ID=chr1,length=100000>
##contig=<ID=chr2,length=100000>
";

const RECORDS: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB
chr1\t10\t.\tA\tG\t30\tPASS\tDP=3;AF=0.5;DB\tGT:DP:AD:GL\t0/1:3:1,2:1,2,3\t1|1:.:.:.
chr1\t20\trs2;rs3\tAC\tA,<DEL>\t.\tq10\tEND=120;AF=0.25,.\tGT:XS\t0/2:ab\t1:.
chr1\t30\t.\tT\t<*>\t1.5\t.\tEND=40\tGT:DP\t0/0:11\t.:.
chr1\t300\t.\tG\t.\t.\tPASS\t.
chr2\t5\t.\tG\tT\t.\tPASS\tS1=x\tDP:GT\t7:0|1\t.:1
";

/// What a scenario does to record `i` of its input, noting each edit's
/// result in the log; `false` drops the copy without emitting it.
type Edits = fn(i: usize, copy: &mut RecordEdit<'_>, out: &VcfHeader, log: &mut String) -> bool;

/// Edits of every record of an input, copied through one writer under a
/// map to an output header.
pub struct Scenario {
    pub name: &'static str,
    input: fn() -> String,
    output: fn() -> String,
    edits: Edits,
    /// Whether the input is copied to BCF as well, as a second input: not
    /// one a copy refuses records of.
    pub from_bcf: bool,
}

fn note<T: std::fmt::Debug>(log: &mut String, what: &str, result: Result<T, VcfError>) {
    write!(log, "{what}={:?};", result.map_err(drop)).unwrap();
}

fn standard() -> String {
    format!("{HEADER}{RECORDS}")
}

fn standard_header() -> String {
    format!("{HEADER}{}\n", RECORDS.lines().next().unwrap())
}

/// The standard header with INFO NEW before DP and FORMAT NF after GT:
/// every later field takes another dictionary index.
fn added_header() -> String {
    standard_header()
        .replace(
            "##INFO=<ID=DP,",
            "##INFO=<ID=NEW,Number=1,Type=Integer,Description=\"n\">\n##INFO=<ID=DP,",
        )
        .replace(
            "##FORMAT=<ID=DP,",
            "##FORMAT=<ID=NF,Number=1,Type=Float,Description=\"n\">\n##FORMAT=<ID=DP,",
        )
}

/// A record of 255 FORMAT fields, F1 to F255, in a header that declares
/// one more (NEW); a record of 254 of them; and one of none.
fn full_format() -> String {
    let mut text = String::from("##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n");
    for name in (1..=255).map(|i| format!("F{i}")).chain(["NEW".to_owned()]) {
        writeln!(text, "##FORMAT=<ID={name},Number=1,Type=Integer,Description=\"f\">").unwrap();
    }
    text.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n");
    for (pos, n) in [(10, 255), (20, 255), (30, 254), (40, 255)] {
        let keys: Vec<String> = (1..=n).map(|i| format!("F{i}")).collect();
        let values: Vec<String> = (1..=n).map(|i| i.to_string()).collect();
        let (keys, values) = (keys.join(":"), values.join(":"));
        writeln!(text, "chr1\t{pos}\t.\tA\tG\t.\tPASS\t.\t{keys}\t{values}\t{values}").unwrap();
    }
    text
}

/// A record of 256 FORMAT fields, F1 to F255 and NEW, which no copy
/// writes, then one of 255.
fn over_format() -> String {
    let mut text = full_format_header();
    for (pos, extra) in [(10, ":NEW"), (20, "")] {
        let keys: Vec<String> = (1..=255).map(|i| format!("F{i}")).collect();
        let values: Vec<String> = (1..=255).map(|i| i.to_string()).collect();
        let (keys, values) = (keys.join(":"), values.join(":"));
        let values = format!("{values}{}", if extra.is_empty() { "" } else { ":0" });
        writeln!(text, "chr1\t{pos}\t.\tA\tG\t.\tPASS\t.\t{keys}{extra}\t{values}\t{values}")
            .unwrap();
    }
    text
}

fn full_format_header() -> String {
    let text = full_format();
    let end = text.find("chr1\t10").unwrap();
    text[..end].to_owned()
}

fn genotypes(gts: [Genotype; 2]) -> Vec<Genotype> {
    gts.to_vec()
}

pub fn scenarios() -> Vec<Scenario> {
    vec![
        Scenario {
            name: "replace",
            input: standard,
            output: standard_header,
            from_bcf: true,
            edits: |i, copy, out, log| {
                let dp: InfoInt = out.info_key("DP").unwrap();
                let fdp: FormatInt = out.format_key("DP").unwrap();
                let ad: FormatInts = out.format_key("AD").unwrap();
                let gt: FormatGt = out.format_key("GT").unwrap();
                let xs: FormatString = out.format_key("XS").unwrap();
                let s1: InfoString = out.info_key("S1").unwrap();
                match i {
                    0 => {
                        note(log, "DP", dp.encode(copy, 99));
                        note(log, "AD", ad.encode(copy, &[&[4, 5], &[6, 7]]));
                        let gts = [Genotype::phased_diploid(0, 1), Genotype::unphased(0, 0)];
                        note(log, "GT", gt.encode(copy, &genotypes(gts)));
                    }
                    1 => note(log, "XS", xs.encode(copy, &["x", "y"])),
                    2 => note(log, "DP", fdp.encode(copy, &[1, 2])),
                    4 => {
                        note(log, "S1", s1.encode(copy, "y"));
                        note(log, "DP", fdp.encode(copy, &[8, 9]));
                    }
                    _ => {}
                }
                true
            },
        },
        Scenario {
            name: "append",
            input: standard,
            output: standard_header,
            from_bcf: true,
            edits: |i, copy, out, log| {
                let dp: InfoInt = out.info_key("DP").unwrap();
                let db: InfoFlag = out.info_key("DB").unwrap();
                let s1: InfoString = out.info_key("S1").unwrap();
                let fdp: FormatInt = out.format_key("DP").unwrap();
                let xs: FormatString = out.format_key("XS").unwrap();
                match i {
                    0 => {
                        note(log, "S1", s1.encode(copy, "new"));
                        note(log, "XS", xs.encode(copy, &["p", "q"]));
                    }
                    1 => {
                        note(log, "DP", dp.encode(copy, 4));
                        note(log, "DB", db.encode(copy));
                        note(log, "DP", fdp.encode(copy, &[1, 2]));
                    }
                    3 => note(log, "DP", fdp.encode(copy, &[3, 4])),
                    4 => note(log, "DB", db.encode(copy)),
                    _ => {}
                }
                true
            },
        },
        Scenario {
            name: "remove",
            input: standard,
            output: standard_header,
            from_bcf: true,
            edits: |i, copy, out, log| {
                let info = |name| out.info_key::<seqair::vcf::Any>(name).unwrap();
                let format = |name| out.format_key::<seqair::vcf::Any>(name).unwrap();
                let fields: &[(bool, &str)] = match i {
                    0 => &[(true, "AF"), (true, "S1"), (false, "AD"), (false, "GT")],
                    1 => &[(true, "END"), (false, "XS")],
                    2 => &[(false, "DP"), (false, "GT")],
                    3 => &[(true, "DP"), (false, "GT")],
                    _ => &[(false, "GT"), (true, "S1")],
                };
                for &(is_info, name) in fields {
                    let removed = if is_info {
                        copy.remove_info(&info(name))
                    } else {
                        copy.remove_format(&format(name))
                    };
                    note(log, name, removed);
                }
                true
            },
        },
        Scenario {
            name: "remove then encode again",
            input: standard,
            output: standard_header,
            from_bcf: true,
            edits: |i, copy, out, log| {
                let dp: InfoInt = out.info_key("DP").unwrap();
                let end: InfoInt = out.info_key("END").unwrap();
                let gt: FormatGt = out.format_key("GT").unwrap();
                let fdp: FormatInt = out.format_key("DP").unwrap();
                let xs: FormatString = out.format_key("XS").unwrap();
                match i {
                    0 => {
                        note(log, "-DP", copy.remove_info(&dp));
                        note(log, "DP", dp.encode(copy, 1));
                        note(log, "-GT", copy.remove_format(&gt));
                        let gts = [Genotype::haploid(1), Genotype::unphased(1, 1)];
                        note(log, "GT", gt.encode(copy, &genotypes(gts)));
                    }
                    1 => {
                        note(log, "XS", xs.encode(copy, &["a", "b"]));
                        note(log, "-XS", copy.remove_format(&xs));
                        note(log, "XS", xs.encode(copy, &["c", "d"]));
                    }
                    2 => {
                        note(log, "-END", copy.remove_info(&end));
                        note(log, "END", end.encode(copy, 35));
                    }
                    4 => {
                        note(log, "-DP", copy.remove_format(&fdp));
                        note(log, "DP", fdp.encode(copy, &[5, 6]));
                    }
                    _ => {}
                }
                true
            },
        },
        Scenario {
            name: "GT and a Number=G field",
            input: standard,
            output: standard_header,
            from_bcf: true,
            edits: |i, copy, out, log| {
                let gt: FormatGt = out.format_key("GT").unwrap();
                let gl: FormatFloats = out.format_key("GL").unwrap();
                match i {
                    0 => {
                        // Counted by the stored GT, then by the one encoded.
                        note(log, "GL", gl.encode(copy, &[&[0.1, 0.2, 0.3], &[-1.0, -2.0, -3.0]]));
                        let gts = [Genotype::haploid(1), Genotype::unphased(0, 1)];
                        note(log, "GT", gt.encode(copy, &genotypes(gts)));
                        note(log, "GL", gl.encode(copy, &[&[0.5, 0.6], &[1.0, 2.0, 3.0]]));
                        note(log, "GL", gl.encode(copy, &[&[0.5, 0.6, 0.7], &[1.0, 2.0, 3.0]]));
                    }
                    1 => {
                        note(log, "GL", gl.encode(copy, &[&[1.0, 2.0, 3.0], &[1.0, 2.0]]));
                        let six = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
                        note(log, "GL", gl.encode(copy, &[&six, &[1.0, 2.0, 3.0]]));
                    }
                    2 => {
                        note(log, "-GT", copy.remove_format(&gt));
                        note(log, "GL", gl.encode(copy, &[&[1.0, 2.0, 3.0], &[1.0, 2.0, 3.0]]));
                    }
                    4 => note(log, "GL", gl.encode(copy, &[&[1.0, 2.0, 3.0], &[4.0, 5.0]])),
                    _ => {}
                }
                true
            },
        },
        Scenario {
            name: "END",
            input: standard,
            output: standard_header,
            from_bcf: true,
            edits: |i, copy, out, log| {
                let end: InfoInt = out.info_key("END").unwrap();
                match i {
                    0 => note(log, "END", end.encode(copy, 5000)),
                    1 => note(log, "END", end.encode(copy, 150)),
                    2 => note(log, "-END", copy.remove_info(&end)),
                    3 => note(log, "END", end.encode(copy, 70_000)),
                    _ => {}
                }
                true
            },
        },
        Scenario {
            name: "fields the output header adds",
            input: standard,
            output: added_header,
            from_bcf: true,
            edits: |i, copy, out, log| {
                let new: InfoInt = out.info_key("NEW").unwrap();
                let nf: FormatFloat = out.format_key("NF").unwrap();
                let dp: InfoInt = out.info_key("DP").unwrap();
                note(log, "NEW", new.encode(copy, 7));
                note(log, "NF", nf.encode(copy, &[0.5, 1.5]));
                if i == 0 {
                    note(log, "DP", dp.encode(copy, 2));
                }
                true
            },
        },
        Scenario {
            name: "copies dropped between records",
            input: standard,
            output: standard_header,
            from_bcf: true,
            edits: |i, copy, out, log| {
                let dp: InfoInt = out.info_key("DP").unwrap();
                let gt: FormatGt = out.format_key("GT").unwrap();
                let fdp: FormatInt = out.format_key("DP").unwrap();
                match i {
                    0 => note(log, "DP", dp.encode(copy, 1)),
                    1 => {
                        note(log, "DP", dp.encode(copy, 2));
                        note(log, "-GT", copy.remove_format(&gt));
                        return false;
                    }
                    2 => return false,
                    3 => note(log, "-DP", copy.remove_info(&dp)),
                    _ => note(log, "DP", fdp.encode(copy, &[3, 4])),
                }
                true
            },
        },
        Scenario {
            name: "255 FORMAT fields",
            input: full_format,
            output: full_format_header,
            from_bcf: true,
            edits: |i, copy, out, log| {
                let new: FormatInt = out.format_key("NEW").unwrap();
                let f1: FormatInt = out.format_key("F1").unwrap();
                let f7: FormatInt = out.format_key("F7").unwrap();
                let f255: FormatInt = out.format_key("F255").unwrap();
                match i {
                    0 => note(log, "NEW", new.encode(copy, &[1, 2])),
                    1 => {
                        note(log, "-F1", copy.remove_format(&f1));
                        note(log, "NEW", new.encode(copy, &[1, 2]));
                        note(log, "F1", f1.encode(copy, &[3, 4]));
                        note(log, "F7", f7.encode(copy, &[5, 6]));
                    }
                    2 => {
                        note(log, "NEW", new.encode(copy, &[1, 2]));
                        note(log, "F255", f255.encode(copy, &[3, 4]));
                    }
                    _ => note(log, "F7", f7.encode(copy, &[5, 6])),
                }
                true
            },
        },
        Scenario {
            name: "256 FORMAT fields",
            input: over_format,
            output: full_format_header,
            from_bcf: false,
            edits: |i, copy, out, log| {
                let f1: FormatInt = out.format_key("F1").unwrap();
                let new: FormatInt = out.format_key("NEW").unwrap();
                // What an edit of the first record finds depends on when
                // a version reads it; only whether it is written is pinned.
                let removed = copy.remove_format(&f1);
                if i > 0 {
                    note(log, "-F1", removed);
                    note(log, "NEW", new.encode(copy, &[1, 2]));
                }
                true
            },
        },
    ]
}

/// FNV-1a, 64 bits.
pub fn digest(bytes: &[u8]) -> u64 {
    bytes
        .iter()
        .fold(0xcbf2_9ce4_8422_2325, |h, &b| (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3))
}

/// The digests of what `scenario` does to its input, read from VCF text
/// (`bcf` false) or from a BCF copy of it: the log and the file of VCF
/// text, the file and its CSI index and the TBI index of BGZF VCF, and
/// the log, the file and its CSI index of BCF.
pub fn run(scenario: &Scenario, bcf: bool) -> [u64; 8] {
    let text = VcfFile::from_bytes((scenario.input)().into_bytes(), None).unwrap();
    let input = if bcf { bcf_of(&text) } else { text };
    let output = VcfFile::from_bytes((scenario.output)().into_bytes(), None).unwrap();
    let output = output.header();
    let map = FieldMap::new(&input, output).unwrap();
    let records: Vec<FullRecord> =
        input.reader::<FullRecord>().open().unwrap().into_iter().map(Result::unwrap).collect();
    let write = |format: OutputFormat, kind: Option<IndexKind>, log: &mut String| {
        log.clear();
        let mut bytes = Vec::new();
        let writer = Writer::new(&mut bytes, format);
        let writer = match kind {
            Some(kind) => writer.index_kind(kind),
            None => writer,
        };
        let mut writer = writer.write_header(output).unwrap();
        for (i, record) in records.iter().enumerate() {
            write!(log, "{i}:").unwrap();
            // Refused here or by `emit`: either way not written.
            let Ok(mut copy) = writer.copy_record_with(&map, record) else {
                log.push_str("emit=Err(());\n");
                continue;
            };
            if (scenario.edits)(i, &mut copy, output, log) {
                note(log, "emit", copy.emit());
            }
            log.push('\n');
        }
        let (_, coordinates) = writer.finish().unwrap();
        let mut index = Vec::new();
        if let Some(coordinates) = coordinates.filter(|_| kind.is_some()) {
            coordinates.write(&mut index).unwrap();
        }
        [digest(&bytes), digest(&index)]
    };
    let mut log = String::new();
    let [vcf, _] = write(OutputFormat::Vcf, None, &mut log);
    let text_log = digest(log.as_bytes());
    let [gz, csi] = write(OutputFormat::VcfGz, Some(IndexKind::Csi), &mut log);
    let [gz_tbi, tbi] = write(OutputFormat::VcfGz, Some(IndexKind::Tbi), &mut log);
    let [bcf, bcf_csi] = write(OutputFormat::Bcf, Some(IndexKind::Csi), &mut log);
    assert_eq!(gz, gz_tbi, "{}", scenario.name);
    [text_log, vcf, gz, csi, tbi, digest(log.as_bytes()), bcf, bcf_csi]
}

/// `file` copied to BCF as it is.
fn bcf_of(file: &VcfFile) -> VcfFile {
    let mut writer =
        Writer::new(Vec::new(), OutputFormat::Bcf).write_header(file.header()).unwrap();
    for record in file.reader::<FullRecord>().open().unwrap() {
        writer.copy_record(&record.unwrap()).unwrap().emit().unwrap();
    }
    VcfFile::from_bytes(writer.finish().unwrap().0, None).unwrap()
}
