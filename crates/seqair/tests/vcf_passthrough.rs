//! Passthrough writing (`docs/spec/5-vcf-passthrough.md`): records read by the
//! reader, copied through a `FieldMap` into every output format, and edited.
//! The oracle is bcftools: `bcftools view` of a copy prints what it prints for
//! the input, and `bcftools annotate -x` removes what a removal removes.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    clippy::format_push_string,
    clippy::format_collect,
    reason = "test code building VCF text"
)]

#[path = "support/edit_pins.rs"]
mod edit_pins;
#[path = "../src/pinned.rs"]
mod pinned;
#[allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    clippy::format_push_string,
    clippy::format_collect,
    dead_code,
    reason = "test code building VCF text; each includer uses its part"
)]
#[path = "support/vcf_text.rs"]
mod vcf_text;

use vcf_text::{FORMAT, INFO, vcf_text, vcf_text_with};

use hegel::prelude::*;
use seqair::vcf::record_encoder::{FormatFieldDef, InfoFieldDef};
use seqair::vcf::{
    CopySource, FieldMap, FieldMapError, Fields, FormatGt, FullRecord, Genotype, IndexKind,
    KeyKind, Number, OutputFormat, Raw, Scalar, Str, VcfError, VcfFile, VcfHeader, Writer,
};
use std::path::{Path, PathBuf};
use std::process::Command;

const FORMATS: [OutputFormat; 3] = [OutputFormat::Vcf, OutputFormat::VcfGz, OutputFormat::Bcf];

fn bcftools() -> bool {
    Command::new("bcftools").arg("--version").output().is_ok()
}

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/vcf").join(name)
}

fn suffix(format: OutputFormat) -> &'static str {
    match format {
        OutputFormat::Vcf => ".vcf",
        OutputFormat::VcfGz => ".vcf.gz",
        OutputFormat::Bcf => ".bcf",
    }
}

/// `bcftools <args> <path>`'s standard output; panics on failure.
fn run(args: &[&str], path: &Path) -> String {
    let out = Command::new("bcftools").args(args).arg(path).output().unwrap();
    assert!(out.status.success(), "bcftools {args:?}: {}", String::from_utf8_lossy(&out.stderr));
    String::from_utf8(out.stdout).unwrap()
}

/// The records `bcftools view` prints for `path`.
fn view(path: &Path) -> String {
    run(&["view", "-H"], path)
}

fn persist(bytes: &[u8], format: OutputFormat) -> tempfile::NamedTempFile {
    let file = tempfile::Builder::new().suffix(suffix(format)).tempfile().unwrap();
    std::fs::write(file.path(), bytes).unwrap();
    file
}

/// Copy every record of `file` into `format` under `map`, applying `edit`.
fn copy_with(
    file: &VcfFile,
    map: &FieldMap,
    format: OutputFormat,
    mut edit: impl FnMut(&FullRecord, &mut seqair::vcf::RecordEdit<'_>),
) -> Result<Vec<u8>, VcfError> {
    let mut out = Vec::new();
    let mut writer = Writer::new(&mut out, format).write_header(map.output())?;
    let mut reader = file.reader::<FullRecord>().open().map_err(VcfError::from)?;
    while let Some(record) = reader.next_record().map_err(VcfError::from)? {
        let mut copy = writer.copy_record_with(map, record)?;
        edit(record, &mut copy);
        copy.emit()?;
    }
    writer.finish()?;
    Ok(out)
}

/// Copy every record of `file` into `format` under its own header, through
/// the writer's implicit map.
fn copy(file: &VcfFile, format: OutputFormat) -> Vec<u8> {
    let mut out = Vec::new();
    let mut writer = Writer::new(&mut out, format).write_header(file.header()).unwrap();
    let mut reader = file.reader::<FullRecord>().open().unwrap();
    while let Some(record) = reader.next_record().unwrap() {
        writer.copy_record(record).unwrap().emit().unwrap();
    }
    writer.finish().unwrap();
    out
}

// r[verify vcf_passthrough.copy+2]
// r[verify vcf_passthrough.implicit_map+3]
// r[verify vcf_passthrough.copy.equivalence]
/// The test files, copied unchanged into every format, print in bcftools as
/// the originals do.
#[test]
fn copies_of_the_test_files_print_as_the_originals() {
    if !bcftools() {
        return;
    }
    for name in ["rastair.bcf", "rastair.vcf.gz", "truth.vcf.gz", "panel.bcf"] {
        let path = data(name);
        let file = VcfFile::open(&path).unwrap();
        let expected = view(&path);
        for format in FORMATS {
            let out = persist(&copy(&file, format), format);
            assert_eq!(view(out.path()), expected, "{name} copied to {format:?}");
        }
    }
}

/// What noodles reads from `path`: every record, fully decoded, as text.
/// htslib stores a FORMAT string no sample of the record holds as a NUL,
/// which noodles reads as `""` (or `[""]` for `Number=.`); seqair writes the missing `.`, read as `None`.
fn noodles_records(path: &Path) -> String {
    format!("{:?}", noodles_bufs(path))
        .replace("Some(Array(String([Some(\"\")])))", "None")
        .replace("Some(String(\"\"))", "None")
}

fn noodles_bufs(path: &Path) -> Vec<noodles::vcf::variant::RecordBuf> {
    let name = path.to_str().unwrap();
    if name.ends_with(".bcf") {
        let mut reader =
            noodles::bcf::io::reader::Builder::default().build_from_path(path).unwrap();
        let header = reader.read_header().unwrap();
        reader.record_bufs(&header).collect::<Result<_, _>>().unwrap()
    } else {
        let mut reader =
            noodles::vcf::io::reader::Builder::default().build_from_path(path).unwrap();
        let header = reader.read_header().unwrap();
        reader.record_bufs(&header).collect::<Result<_, _>>().unwrap()
    }
}

// r[verify vcf_passthrough.copy+2]
// r[verify vcf_passthrough.copy.encoder+3]
// r[verify vcf_passthrough.copy.values+2]
// r[verify vcf_passthrough.copy.equivalence]
/// Generated VCF text, and its BCF from bcftools, copied into every format:
/// bcftools prints every copy as it prints the input, and noodles reads each
/// copy as it reads bcftools' own file in that format.
#[hegel::test(test_cases = pinned::cases(30))]
fn every_copy_prints_in_bcftools_as_its_input(tc: TestCase) {
    if !bcftools() {
        return;
    }
    let text = vcf_text(&tc);
    let dir = tempfile::tempdir().unwrap();
    let vcf = dir.path().join("in.vcf");
    std::fs::write(&vcf, &text).unwrap();
    let expected = view(&vcf);
    // noodles percent-decodes VCF text strings and refuses a `%` that does
    // not start an escape, which htslib (and so a copy) keeps as written.
    let noodles = !text.contains('%');
    let mut reference = Vec::new();
    for format in FORMATS {
        let path = dir.path().join(format!("ref{}", suffix(format)));
        let flag = match format {
            OutputFormat::Vcf => "-Ov",
            OutputFormat::VcfGz => "-Oz",
            OutputFormat::Bcf => "-Ob",
        };
        run(&["view", "--no-version", flag, "-o", path.to_str().unwrap()], &vcf);
        reference.push(noodles.then(|| noodles_records(&path)));
    }
    let bcf = dir.path().join("refBcf.bcf");
    std::fs::rename(dir.path().join("ref.bcf"), &bcf).unwrap();
    for input in [&vcf, &bcf] {
        let file = VcfFile::open(input).unwrap();
        for (format, reference) in FORMATS.into_iter().zip(&reference) {
            let out = persist(&copy(&file, format), format);
            assert_eq!(view(out.path()), expected, "{input:?} to {format:?}\n{text}");
            if let Some(reference) = reference {
                let read = noodles_records(out.path());
                assert_eq!(&read, reference, "{input:?} to {format:?}\n{text}");
            }
        }
    }
}

// ── Field maps ──────────────────────────────────────────────────────────

const SMALL: &str = "##fileformat=VCFv4.2
##FILTER=<ID=q10,Description=\"q\">
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">
##INFO=<ID=AF,Number=A,Type=Float,Description=\"a\">
##INFO=<ID=S1,Number=1,Type=String,Description=\"s\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">
##FORMAT=<ID=PS,Number=1,Type=String,Description=\"old phase set\">
##contig=<ID=chr1,length=1000>
##contig=<ID=chr2,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0\tS1
chr1\t10\trs1\tA\tG,T\t30\tq10\tDP=5;AF=0.5,0.25;S1=a%b,c\tGT:DP:PS\t0/1:3:x\t1|2:.:y
chr2\t20\t.\tAC\t<DEL>\t.\tPASS\tEND=120;DP=7\tGT:DP\t0\t./.:4
";

fn small() -> VcfFile {
    VcfFile::from_bytes(SMALL.as_bytes().to_vec(), None).unwrap()
}

fn text(bytes: &[u8], format: OutputFormat) -> String {
    view(persist(bytes, format).path())
}

// r[verify vcf_passthrough.field_map.compatible]
#[test]
fn a_field_redefined_with_another_type_or_number_fails_the_map() {
    let file = small();
    // Not derived from the input's header: only the names relate the two.
    let unrelated = |h: VcfHeader| VcfHeader::parse(&h.to_vcf_text()).unwrap();
    let mut b = file.header().to_builder();
    assert!(b.remove_info("DP"));
    let mut b = b.infos();
    b.register_info(&InfoFieldDef::<Scalar<f32>>::new("DP", "depth as a float")).unwrap();
    let err = FieldMap::new(&file, &unrelated(b.build().unwrap())).unwrap_err();
    assert!(
        matches!(&err, FieldMapError::Incompatible { kind: KeyKind::Info, name, input_type, output_type, .. }
            if name == "DP" && *input_type == seqair::vcf::ValueType::Integer
                && *output_type == seqair::vcf::ValueType::Float),
        "{err:?}"
    );

    let mut b = file.header().to_builder();
    assert!(b.remove_format("PS"));
    let mut b = b.formats();
    b.register_format(&FormatFieldDef::<Str>::with_number("PS", Number::Unknown, "any count"))
        .unwrap();
    let err = FieldMap::new(&file, &unrelated(b.build().unwrap())).unwrap_err();
    assert!(
        matches!(&err, FieldMapError::Incompatible { kind: KeyKind::Format, name, input_number, output_number, .. }
            if name == "PS" && *input_number == Number::Count(1) && *output_number == Number::Unknown),
        "{err:?}"
    );
}

// r[verify vcf_passthrough.field_map]
// r[verify vcf_passthrough.field_map.contigs]
// r[verify vcf_passthrough.field_map.samples]
#[test]
fn contigs_and_samples_are_checked_once() {
    let file = small();
    let mut b = VcfHeader::builder();
    b.register_contig("chr1", seqair::vcf::ContigDef::new(Some(1000))).unwrap();
    let mut b = b.samples();
    b.add_sample("S0").unwrap();
    b.add_sample("S1").unwrap();
    let err = FieldMap::new(&file, &b.build().unwrap()).unwrap_err();
    assert_eq!(err, FieldMapError::MissingContig { name: "chr2".into() });

    let mut b = file.header().to_builder().samples();
    b.set_samples(["S0", "S2"]).unwrap();
    let err = FieldMap::new(&file, &b.build().unwrap()).unwrap_err();
    assert_eq!(
        err,
        FieldMapError::SampleMismatch {
            index: 1,
            input: Some("S1".into()),
            output: Some("S2".into())
        }
    );
}

// r[verify vcf_passthrough.field_map.contigs]
/// A contig dictionary with holes (`IDX=` gaps, as htslib leaves after a
/// removal): every record is copied to its own contig, in every format, as
/// bcftools prints the input.
#[test]
fn contigs_map_by_index_across_dictionary_holes() {
    if !bcftools() {
        return;
    }
    let text = "##fileformat=VCFv4.3\n##contig=<ID=a,length=100,IDX=0>\n\
                ##contig=<ID=b,length=100,IDX=2>\n##contig=<ID=c,length=100,IDX=3>\n\
                #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                a\t1\t.\tA\tG\t.\t.\t.\nb\t2\t.\tA\tG\t.\t.\t.\nc\t3\t.\tA\tG\t.\t.\t.\n";
    let dir = tempfile::tempdir().unwrap();
    let vcf = dir.path().join("in.vcf");
    std::fs::write(&vcf, text).unwrap();
    let file = VcfFile::open(&vcf).unwrap();
    for format in FORMATS {
        assert_eq!(text_of(&copy(&file, format), format), view(&vcf), "{format:?}");
    }
}

// r[verify vcf_passthrough.copy+2]
#[test]
fn a_record_or_writer_of_another_map_is_refused() {
    let file = small();
    let other = small();
    let map = FieldMap::new(&file, file.header()).unwrap();
    let mut out = Vec::new();
    let mut writer = Writer::new(&mut out, OutputFormat::Vcf).write_header(other.header()).unwrap();
    let mut reader = file.reader::<FullRecord>().open().unwrap();
    let record = reader.next_record().unwrap().unwrap();
    let err = writer.copy_record_with(&map, record).err().unwrap();
    assert!(matches!(err, VcfError::ForeignFieldMap), "{err:?}");

    let map = FieldMap::new(&other, other.header()).unwrap();
    let err = writer.copy_record_with(&map, record).err().unwrap();
    assert!(matches!(err, VcfError::ForeignRecord), "{err:?}");
    let err = writer.copy_record(record).err().unwrap();
    assert!(matches!(err, VcfError::ForeignRecord), "{err:?}");
}

// r[verify vcf_passthrough.copy+2]
#[test]
fn a_record_at_the_telomere_is_refused() {
    let text = SMALL.replace("chr1\t10\t", "chr1\t0\t");
    let file = VcfFile::from_bytes(text.into_bytes(), None).unwrap();
    let map = FieldMap::new(&file, file.header()).unwrap();
    let err = copy_with(&file, &map, OutputFormat::Vcf, |_, _| {}).unwrap_err();
    assert!(
        matches!(err.without_record(), VcfError::TelomereRecord { contig } if contig == "chr1"),
        "{err:?}"
    );
}

// r[verify vcf_header.lineage+2]
// r[verify record_encoder.write_header+2]
// r[verify vcf_passthrough.field_map.removed+2]
// r[verify vcf_passthrough.implicit_map+3]
/// A field removed from a derived header and registered again is a new
/// field: the input's values of that name are not copied into it, even
/// where the definitions agree; edits write it. The same when the output is
/// derived in two steps (input → A → B), the removals made in A.
#[test]
fn a_field_removed_and_registered_again_is_a_new_field() {
    if !bcftools() {
        return;
    }
    let file = small();
    let ps_def = FormatFieldDef::<Scalar<i32>>::new("PS", "Phase set");
    for two_steps in [false, true] {
        let mut b = file.header().to_builder();
        assert!(b.remove_format("PS"));
        assert!(b.remove_info("S1"));
        let mut b = b.infos();
        b.register_info(&InfoFieldDef::<Str>::with_number(
            "S1",
            Number::Count(1),
            "same as before",
        ))
        .unwrap();
        let mut b = if two_steps { b.build().unwrap().to_builder().formats() } else { b.formats() };
        let ps = b.register_format(&ps_def).unwrap();
        let output = b.build().unwrap();
        assert!(output.derives_from(file.header().id()));
        assert_eq!(output.parent() == Some(file.header().id()), !two_steps);
        copies_leave_the_reregistered_fields_out(&file, &output, &ps);
    }
}

fn copies_leave_the_reregistered_fields_out(
    file: &VcfFile,
    output: &VcfHeader,
    ps: &seqair::vcf::FormatInt,
) {
    for format in FORMATS {
        let mut out = Vec::new();
        let mut writer = Writer::new(&mut out, format).write_header(output).unwrap();
        let mut reader = file.reader::<FullRecord>().open().unwrap();
        let mut first = true;
        while let Some(record) = reader.next_record().unwrap() {
            let mut copy = writer.copy_record(record).unwrap();
            if first {
                ps.encode_opt(&mut copy, &[Some(7), None]).unwrap();
            }
            first = false;
            copy.emit().unwrap();
        }
        writer.finish().unwrap();
        let lines = text_of(&out, format);
        let lines: Vec<&str> = lines.lines().collect();
        assert_eq!(
            lines[0],
            "chr1\t10\trs1\tA\tG,T\t30\tq10\tDP=5;AF=0.5,0.25\tGT:DP:PS\t0/1:3:7\t1|2:.:.",
            "{format:?}"
        );
        assert_eq!(lines[1], "chr2\t20\t.\tAC\t<DEL>\t.\tPASS\tEND=120;DP=7\tGT:DP\t0:.\t./.:4");
    }
}

// r[verify vcf_passthrough.copy.values+2]
/// A copied string keeps `%` and `,` as stored; a value encoded into BCF is
/// stored as VCF text writes it (`r[bcf_writer.string_escape]`), so its copy
/// is the same text.
#[test]
fn copied_strings_are_written_as_stored() {
    let file = small();
    let out = copy(&file, OutputFormat::Vcf);
    assert!(text(&out, OutputFormat::Vcf).contains("S1=a%b,c"));

    let header = file.header();
    let s1: seqair::vcf::InfoString = header.info_key("S1").unwrap();
    let chr1 = header.contig("chr1").unwrap();
    let mut bcf = Vec::new();
    let mut w = Writer::new(&mut bcf, OutputFormat::Bcf).write_header(header).unwrap();
    let alleles = seqair::vcf::Alleles::snv(seqair_types::Base::A, seqair_types::Base::G).unwrap();
    let mut enc = w
        .begin_record(&chr1, seqair_types::Pos1::new(5).unwrap(), &alleles, None)
        .unwrap()
        .no_filter();
    s1.encode(&mut enc, "x;y:z").unwrap();
    enc.begin_samples().emit().unwrap();
    w.finish().unwrap();
    let bcf = VcfFile::from_bytes(bcf, None).unwrap();
    let line = text(&copy(&bcf, OutputFormat::Vcf), OutputFormat::Vcf);
    assert!(line.contains("S1=x%3By%3Az"), "{line}");
}

// ── Removal and undeclared keys ─────────────────────────────────────────

// r[verify vcf_passthrough.field_map.removed+2]
// r[verify vcf_passthrough.edit.remove+2]
/// Fields removed from the output header, or from each copied record, leave
/// the copy as `bcftools annotate -x` leaves the input; a record whose
/// failed filters are all removed passes. Removed from the header, the copy's
/// header is the one `bcftools annotate -x` writes, line for line, in every
/// format.
#[hegel::test(test_cases = pinned::cases(20))]
fn removals_match_bcftools_annotate(tc: TestCase) {
    if !bcftools() {
        return;
    }
    let text = vcf_text(&tc);
    let dir = tempfile::tempdir().unwrap();
    let vcf = dir.path().join("in.vcf");
    std::fs::write(&vcf, &text).unwrap();
    let infos: Vec<&str> =
        INFO.iter().map(|(id, ..)| *id).filter(|_| tc.draw(gs::booleans())).collect();
    let formats: Vec<&str> =
        FORMAT.iter().map(|(id, ..)| *id).filter(|_| tc.draw(gs::booleans())).collect();
    let drop_q10 = tc.draw(gs::booleans());
    let in_header = tc.draw(gs::booleans());
    let mut removed: Vec<String> = infos.iter().map(|id| format!("INFO/{id}")).collect();
    removed.extend(formats.iter().map(|id| format!("FORMAT/{id}")));
    if drop_q10 {
        removed.push("FILTER/q10".to_owned());
    }
    let expected = if removed.is_empty() {
        view(&vcf)
    } else {
        run(&["annotate", "-x", &removed.join(","), "-O", "v"], &vcf)
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| format!("{l}\n"))
            .collect()
    };
    let file = VcfFile::open(&vcf).unwrap();
    let mut b = file.header().to_builder();
    if drop_q10 {
        b.remove_filter("q10");
    }
    if in_header {
        for id in &infos {
            b.remove_info(id);
        }
        for id in &formats {
            b.remove_format(id);
        }
    }
    let output = b.build().unwrap();
    let map = FieldMap::new(&file, &output).unwrap();
    let info_keys: Vec<seqair::vcf::InfoAny> =
        infos.iter().filter(|_| !in_header).map(|id| output.info_key(id).unwrap()).collect();
    let format_keys: Vec<seqair::vcf::FormatAny> =
        formats.iter().filter(|_| !in_header).map(|id| output.format_key(id).unwrap()).collect();
    for format in FORMATS {
        let out = copy_with(&file, &map, format, |_, edit| {
            for key in &info_keys {
                edit.remove_info(key).unwrap();
            }
            for key in &format_keys {
                edit.remove_format(key).unwrap();
            }
        })
        .unwrap();
        assert_eq!(text_of(&out, format), expected, "{format:?}, removed {removed:?}\n{text}");
        if in_header {
            let removed = removed.join(",");
            let theirs = if removed.is_empty() {
                run(&["view", "--no-version", "-h"], &vcf)
            } else {
                let annotated = run(&["annotate", "--no-version", "-x", &removed], &vcf);
                annotated
                    .lines()
                    .take_while(|l| l.starts_with('#'))
                    .map(|l| l.to_owned() + "\n")
                    .collect()
            };
            let copy = persist(&out, format);
            assert_eq!(
                run(&["view", "--no-version", "-h"], copy.path()),
                theirs,
                "{format:?}, removed {removed:?}\n{text}"
            );
        }
    }
}

fn text_of(bytes: &[u8], format: OutputFormat) -> String {
    text(bytes, format)
}

// r[verify vcf_writer.format_serialization+2]
/// A record without FORMAT fields in a file with samples keeps every column.
#[test]
fn a_record_without_format_fields_keeps_its_sample_columns() {
    if !bcftools() {
        return;
    }
    let file = small();
    let gt: FormatGt = file.header().format_key("GT").unwrap();
    let dp: seqair::vcf::FormatInt = file.header().format_key("DP").unwrap();
    let ps: seqair::vcf::FormatString = file.header().format_key("PS").unwrap();
    let map = FieldMap::new(&file, file.header()).unwrap();
    for format in FORMATS {
        let out = copy_with(&file, &map, format, |_, edit| {
            edit.remove_format(&gt).unwrap();
            edit.remove_format(&dp).unwrap();
            edit.remove_format(&ps).unwrap();
        })
        .unwrap();
        let lines = text_of(&out, format);
        assert!(lines.lines().all(|l| l.ends_with("\t.\t.\t.")), "{format:?}: {lines}");
    }
}

const UNDECLARED: &str = "##fileformat=VCFv4.2
##FILTER=<ID=q10,Description=\"q\">
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">
##contig=<ID=chr1,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0
chr1\t10\t.\tA\tG\t.\tq10;foo\tDP=5;TRID=x1\tGT:XX\t0/1:abc
chr1\t20\t.\tA\tG\t.\tPASS\tDP=6\tGT\t1/1
";

// r[verify vcf_passthrough.undeclared+2]
/// Keys and filters no header declares fail the copy, or are left out, or,
/// declared in the output header, kept as bcftools keeps them.
#[test]
fn undeclared_keys_fail_are_dropped_or_declared() {
    if !bcftools() {
        return;
    }
    let dir = tempfile::tempdir().unwrap();
    let vcf = dir.path().join("in.vcf");
    std::fs::write(&vcf, UNDECLARED).unwrap();
    let file = VcfFile::open(&vcf).unwrap();

    let map = FieldMap::new(&file, file.header()).unwrap();
    let err = copy_with(&file, &map, OutputFormat::Vcf, |_, _| {}).unwrap_err();
    assert!(
        matches!(err.without_record(), VcfError::UndeclaredField { kind: KeyKind::Filter, name } if name == "foo"),
        "{err:?}"
    );

    // bcftools refuses to annotate keys its header lacks; the lines it would write:
    let dropped =
        "chr1\t10\t.\tA\tG\t.\tq10\tDP=5\tGT\t0/1\nchr1\t20\t.\tA\tG\t.\tPASS\tDP=6\tGT\t1/1\n";
    let map = FieldMap::new(&file, file.header()).unwrap().drop_undeclared();
    for format in FORMATS {
        let out = copy_with(&file, &map, format, |_, _| {}).unwrap();
        assert_eq!(text_of(&out, format), dropped, "{format:?}");
    }

    let mut b = file.header().to_builder().filters();
    b.register_filter(&seqair::vcf::FilterFieldDef::new("foo", "f")).unwrap();
    let mut b = b.infos();
    b.register_info(&InfoFieldDef::<Str>::with_number("TRID", Number::Count(1), "t")).unwrap();
    let mut b = b.formats();
    b.register_format(&FormatFieldDef::<Str>::with_number("XX", Number::Count(1), "x")).unwrap();
    let output = b.build().unwrap();
    let map = FieldMap::new(&file, &output).unwrap();
    for format in FORMATS {
        let out = copy_with(&file, &map, format, |_, _| {}).unwrap();
        assert_eq!(text_of(&out, format), view(&vcf), "{format:?}");
    }

    let mut b = file.header().to_builder().infos();
    b.register_info(&InfoFieldDef::<Scalar<i32>>::new("TRID", "not a string")).unwrap();
    let map = FieldMap::new(&file, &b.build().unwrap()).unwrap().drop_undeclared();
    let err = copy_with(&file, &map, OutputFormat::Vcf, |_, _| {}).unwrap_err();
    assert!(
        matches!(err.without_record(), VcfError::FieldMap(FieldMapError::Incompatible { name, .. }) if name == "TRID"),
        "{err:?}"
    );
}

// r[verify vcf_passthrough.undeclared+2]
/// Dropping undeclared filters never makes a record pass: one whose failed
/// filters would all be left out, a dropped one among them, fails the copy
/// naming it, a name that is not UTF-8 included; one that keeps a filter is
/// written failing it.
#[test]
fn a_record_failing_only_dropped_filters_is_refused() {
    let file = |filter: &[u8]| {
        let mut text = UNDECLARED.lines().take(6).collect::<Vec<_>>().join("\n").into_bytes();
        text.extend_from_slice(b"\nchr1\t10\t.\tA\tG\t.\t");
        text.extend_from_slice(filter);
        text.extend_from_slice(b"\tDP=5\tGT\t0/1\n");
        VcfFile::from_bytes(text, None).unwrap()
    };
    let copy = |file: &VcfFile, output: &VcfHeader| {
        let map = FieldMap::new(file, output).unwrap().drop_undeclared();
        copy_with(file, &map, OutputFormat::Vcf, |_, _| {})
    };
    let refused = |filter: &[u8], name: &str, remove_q10: bool| {
        let file = file(filter);
        let mut b = file.header().to_builder();
        if remove_q10 {
            assert!(b.remove_filter("q10"));
        }
        let err = copy(&file, &b.build().unwrap()).unwrap_err();
        assert!(
            matches!(err.without_record(), VcfError::UndeclaredField { kind: KeyKind::Filter, name: n } if n == name),
            "{err:?}"
        );
    };
    refused(b"foo", "foo", false);
    refused(b"foo;bar", "foo", false);
    refused(b"q\xffx", "q\\xffx", false);
    refused(b"q10;foo", "foo", true);
    let kept = file(b"foo;q10");
    let out = copy(&kept, kept.header()).unwrap();
    let text = String::from_utf8(out).unwrap();
    assert!(text.ends_with("chr1\t10\t.\tA\tG\t.\tq10\tDP=5\tGT\t0/1\n"), "{text}");
}

// ── Edits ───────────────────────────────────────────────────────────────

// r[verify vcf_passthrough.edit+4]
// r[verify vcf_passthrough.edit.emit]
/// `HiPhase`'s rewrite: every sample's GT replaced (phased, its ploidy kept),
/// PS added as an optional integer, PF on some records, the input's String
/// PS removed from the header; everything else is the input's.
#[hegel::test(test_cases = pinned::cases(20))]
fn rewritten_genotypes_and_phase_sets_read_back_and_the_rest_is_copied(tc: TestCase) {
    if !bcftools() {
        return;
    }
    let text = vcf_text_with(&tc, true);
    let dir = tempfile::tempdir().unwrap();
    let vcf = dir.path().join("in.vcf");
    std::fs::write(&vcf, &text).unwrap();
    let file = VcfFile::open(&vcf).unwrap();
    if file.header().samples().is_empty() {
        return;
    }
    let mut b = file.header().to_builder();
    b.add_other_line("phaser=test");
    let mut b = b.formats();
    let ps = b.register_format(&FormatFieldDef::<Scalar<i32>>::new("PS", "Phase set")).unwrap();
    let pf: seqair::vcf::FormatString = b
        .register_format(&FormatFieldDef::<Str>::with_number("PF", Number::Count(1), "Flag"))
        .unwrap();
    let output = b.build().unwrap();
    let in_gt: FormatGt = file.header().format_key("GT").unwrap();
    let out_gt: FormatGt = output.format_key("GT").unwrap();
    let map = FieldMap::new(&file, &output).unwrap();
    let format = tc.draw(gs::sampled_from(FORMATS.to_vec()));
    let mut expected = String::new();
    let out = copy_with(&file, &map, format, |record, edit| {
        let pos = record.locus().start().pos1().unwrap().as_u32();
        let gts: Vec<Genotype> = record
            .samples()
            .column(&in_gt)
            .unwrap()
            .unwrap()
            .map(|gt| {
                let n = gt.map_or(2, |g| g.ploidy());
                let mut g = Genotype::phased_diploid(1, 0);
                g.alleles.truncate(n);
                g.phased.truncate(n.saturating_sub(1));
                while g.alleles.len() < n {
                    g.alleles.push(Some(0));
                    g.phased.push(true);
                }
                g
            })
            .collect();
        out_gt.encode(edit, &gts).unwrap();
        let sets: Vec<Option<i32>> =
            (0..gts.len()).map(|i| (i % 2 == 0).then_some(i32::try_from(pos).unwrap())).collect();
        ps.encode_opt(edit, &sets).unwrap();
        let flagged = pos % 2 == 0;
        if flagged {
            let flags: Vec<&str> = (0..gts.len()).map(|_| "TR_OVERLAP").collect();
            pf.encode(edit, &flags).unwrap();
        }
        let samples: Vec<String> = gts
            .iter()
            .zip(&sets)
            .map(|(g, s)| {
                let gt: Vec<String> = g.alleles.iter().map(|a| a.unwrap().to_string()).collect();
                let ps = s.map_or_else(|| ".".to_owned(), |s| s.to_string());
                let pf = if flagged { "TR_OVERLAP" } else { "." };
                format!("{}\t{ps}\t{pf}", gt.join("|"))
            })
            .collect();
        expected.push_str(&samples.join("\t"));
        expected.push('\n');
    })
    .unwrap();
    let out = persist(&out, format);
    let query = run(&["query", "-f", "[%GT\\t%PS\\t%PF\\t]\\n"], out.path());
    let query: String = query.lines().map(|l| format!("{}\n", l.trim_end_matches('\t'))).collect();
    assert_eq!(query, expected, "{format:?}\n{text}");
    let rest = |path: &Path| {
        run(&["annotate", "-x", "FORMAT/GT,FORMAT/PS,FORMAT/PF", "-O", "v"], path)
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| format!("{l}\n"))
            .collect::<String>()
    };
    assert_eq!(rest(out.path()), rest(&vcf), "{format:?}\n{text}");
}

/// Counts WARN events; nothing else about tracing matters here.
struct WarnCounter(std::sync::Arc<std::sync::atomic::AtomicUsize>);

impl tracing::Subscriber for WarnCounter {
    fn enabled(&self, _: &tracing::Metadata<'_>) -> bool {
        true
    }
    fn new_span(&self, _: &tracing::span::Attributes<'_>) -> tracing::span::Id {
        tracing::span::Id::from_u64(1)
    }
    fn record(&self, _: &tracing::span::Id, _: &tracing::span::Record<'_>) {}
    fn record_follows_from(&self, _: &tracing::span::Id, _: &tracing::span::Id) {}
    fn event(&self, event: &tracing::Event<'_>) {
        if *event.metadata().level() == tracing::Level::WARN {
            self.0.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        }
    }
    fn enter(&self, _: &tracing::span::Id) {}
    fn exit(&self, _: &tracing::span::Id) {}
}

// r[verify vcf_passthrough.edit+4]
/// An encode replaces a copied field where it stands, appends a new one,
/// and INFO may follow FORMAT; replacing warns of nothing.
#[test]
fn edits_replace_in_place_in_any_order() {
    if !bcftools() {
        return;
    }
    let file = small();
    let header = file.header();
    let dp: seqair::vcf::InfoInt = header.info_key("DP").unwrap();
    let fdp: seqair::vcf::FormatInt = header.format_key("DP").unwrap();
    let s1: seqair::vcf::InfoString = header.info_key("S1").unwrap();
    let map = FieldMap::new(&file, header).unwrap();
    for format in FORMATS {
        let warns = std::sync::Arc::new(std::sync::atomic::AtomicUsize::new(0));
        let out = tracing::subscriber::with_default(WarnCounter(warns.clone()), || {
            copy_with(&file, &map, format, |_, edit| {
                fdp.encode(edit, &[9, 8]).unwrap();
                dp.encode(edit, 42).unwrap();
                s1.encode(edit, "new").unwrap();
            })
        })
        .unwrap();
        assert_eq!(warns.load(std::sync::atomic::Ordering::Relaxed), 0, "{format:?}");
        let lines = text_of(&out, format);
        let lines: Vec<&str> = lines.lines().collect();
        assert_eq!(
            lines[0],
            "chr1\t10\trs1\tA\tG,T\t30\tq10\tDP=42;AF=0.5,0.25;S1=new\tGT:DP:PS\t0/1:9:x\t1|2:8:y",
            "{format:?}"
        );
        assert_eq!(
            lines[1], "chr2\t20\t.\tAC\t<DEL>\t.\tPASS\tEND=120;DP=42;S1=new\tGT:DP\t0:9\t./.:8",
            "{format:?}"
        );
    }
}

// r[verify vcf_passthrough.edit.remove+2]
/// Removing END shortens the record to its REF, which bcftools reports as
/// the end of a BCF record without END.
#[test]
fn removing_end_takes_it_out_of_the_length() {
    if !bcftools() {
        return;
    }
    let file = small();
    let end: seqair::vcf::InfoInt = file.header().info_key("END").unwrap();
    let gt: FormatGt = file.header().format_key("GT").unwrap();
    let map = FieldMap::new(&file, file.header()).unwrap();
    let kept = copy_with(&file, &map, OutputFormat::Bcf, |_, _| {}).unwrap();
    let mut had_end = Vec::new();
    let removed = copy_with(&file, &map, OutputFormat::Bcf, |_, edit| {
        had_end.push(edit.remove_info(&end).unwrap());
        assert!(!edit.remove_info(&end).unwrap());
        assert!(edit.remove_format(&gt).unwrap());
        assert!(!edit.remove_format(&gt).unwrap());
    })
    .unwrap();
    assert_eq!(had_end, [false, true]);
    let ends = |bytes: &[u8]| {
        run(&["query", "-f", "%POS %END\\n"], persist(bytes, OutputFormat::Bcf).path())
    };
    assert_eq!(ends(&kept), "10 10\n20 120\n");
    assert_eq!(ends(&removed), "10 10\n20 21\n");
}

// r[verify vcf_passthrough.edit.remove+2]
/// Removing GT forgets the ploidy `Number=G` counts are checked against: a
/// copy's diploid GT asks three PL values of a biallelic site, none is
/// checked without a GT, and a haploid GT encoded after removing it asks two.
#[test]
fn removing_gt_checks_number_g_against_the_new_ploidy() {
    let text = "##fileformat=VCFv4.3\n\
                ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
                ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"p\">\n\
                ##contig=<ID=chr1,length=1000>\n\
                #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0\n\
                chr1\t10\t.\tA\tG\t.\t.\t.\tGT:PL\t0/1:0,1,2\n";
    let file = VcfFile::from_bytes(text.as_bytes().to_vec(), None).unwrap();
    let gt: FormatGt = file.header().format_key("GT").unwrap();
    let pl: seqair::vcf::FormatInts = file.header().format_key("PL").unwrap();
    let count = |e: VcfError| match e.without_record() {
        &VcfError::CountMismatch { expected, found, .. } => (expected, found),
        e => panic!("{e:?}"),
    };
    let map = FieldMap::new(&file, file.header()).unwrap();
    copy_with(&file, &map, OutputFormat::Vcf, |_, edit| {
        assert_eq!(count(pl.encode(edit, &[&[0, 1][..]]).unwrap_err()), (3, 2), "diploid");
        assert!(edit.remove_format(&gt).unwrap());
        pl.encode(edit, &[&[0][..]]).unwrap(); // no GT: G is not checked
        gt.encode(edit, &[Genotype::haploid(1)]).unwrap();
        pl.encode(edit, &[&[0, 1][..]]).unwrap();
        assert_eq!(count(pl.encode(edit, &[&[0, 1, 2][..]]).unwrap_err()), (2, 3), "haploid");
    })
    .unwrap();
}

// ── The transfer against re-encoding ────────────────────────────────────

/// A copy's bytes and its index's.
#[derive(Debug, PartialEq)]
struct Copied {
    bytes: Vec<u8>,
    index: Vec<u8>,
}

/// Copy every record of `file`, read as `F`, into `format` under `map`.
fn copied<F: Fields + CopySource>(
    file: &VcfFile,
    map: &FieldMap,
    format: OutputFormat,
) -> Result<Copied, VcfError> {
    let mut bytes = Vec::new();
    let mut writer = Writer::new(&mut bytes, format).write_header(map.output())?;
    let mut reader = file.reader::<F>().open().map_err(VcfError::from)?;
    while let Some(record) = reader.next_record().map_err(VcfError::from)? {
        writer.copy_record_with(map, record)?.emit()?;
    }
    let (_, coordinates) = writer.finish()?;
    let mut index = Vec::new();
    if let Some(coordinates) = coordinates {
        coordinates.write(&mut index)?;
    }
    Ok(Copied { bytes, index })
}

/// `text` as the inputs a transfer reads: the VCF text itself, seqair's BCF
/// of it and, where there is one, bcftools', which fills and pads as
/// htslib does.
fn inputs(text: &str) -> Vec<VcfFile> {
    let file = VcfFile::from_bytes(text.as_bytes().to_vec(), None).unwrap();
    let bcf = VcfFile::from_bytes(copy(&file, OutputFormat::Bcf), None).unwrap();
    let mut files = vec![file, bcf];
    if bcftools() {
        let dir = tempfile::tempdir().unwrap();
        let (vcf, bcf) = (dir.path().join("in.vcf"), dir.path().join("in.bcf"));
        std::fs::write(&vcf, text).unwrap();
        run(&["view", "--no-version", "-Ob", "-o", bcf.to_str().unwrap()], &vcf);
        files.push(VcfFile::from_bytes(std::fs::read(&bcf).unwrap(), None).unwrap());
    }
    files
}

// r[verify vcf_passthrough.raw]
/// Generated records, as VCF text and as BCF, under a map that keeps
/// everything or one that drops fields and a filter, are copied alike
/// whichever component carries them: the bytes and the index of a `Raw`
/// copy are a `FullRecord` copy's, in every format. (That either is what a
/// copy was before the transfer is held in `unified/fused.rs`, against the
/// encoding it replaced.)
#[hegel::test(test_cases = pinned::cases(40))]
fn a_raw_copy_is_a_full_record_copy(tc: TestCase) {
    let text = vcf_text(&tc);
    for file in inputs(&text) {
        let mut b = file.header().to_builder();
        if tc.draw(gs::booleans()) {
            b.remove_filter("q10");
        }
        for (id, ..) in INFO {
            if tc.draw(gs::integers::<u8>().max_value(3)) == 0 {
                b.remove_info(id);
            }
        }
        for (id, ..) in FORMAT {
            if tc.draw(gs::integers::<u8>().max_value(3)) == 0 {
                b.remove_format(id);
            }
        }
        let map = FieldMap::new(&file, &b.build().unwrap()).unwrap();
        for format in FORMATS {
            let raw = copied::<Raw>(&file, &map, format).unwrap();
            let full = copied::<FullRecord>(&file, &map, format).unwrap();
            assert_eq!(raw, full, "{format:?}\n{text}");
        }
    }
}

fn small_bcf() -> VcfFile {
    VcfFile::from_bytes(copy(&small(), OutputFormat::Bcf), None).unwrap()
}

fn records_of(bytes: &[u8]) -> Vec<String> {
    let text = String::from_utf8(bytes.to_vec()).unwrap();
    text.lines().filter(|l| !l.starts_with('#')).map(str::to_owned).collect()
}

// r[verify vcf_passthrough.plan+2]
// r[verify vcf_passthrough.transfer+3]
// r[verify vcf_passthrough.field_map.removed+2]
/// A transferred record leaves out what the output header removed and
/// passes when its only failed filter is gone; the record whose length
/// depends on END is re-encoded.
#[test]
fn a_transfer_drops_fields_and_remaps_filters() {
    let file = small_bcf();
    let mut b = file.header().to_builder();
    b.remove_filter("q10");
    b.remove_info("DP");
    b.remove_format("PS");
    let map = FieldMap::new(&file, &b.build().unwrap()).unwrap();
    let got = copied::<Raw>(&file, &map, OutputFormat::Vcf).unwrap();
    assert_eq!(
        records_of(&got.bytes),
        [
            "chr1\t10\trs1\tA\tG,T\t30\tPASS\tAF=0.5,0.25;S1=a%b,c\tGT:DP\t0/1:3\t1|2:.",
            // A BCF holds the field the first sample dropped, as missing.
            "chr2\t20\t.\tAC\t<DEL>\t.\tPASS\tEND=120\tGT:DP\t0:.\t./.:4",
        ]
    );
}

// r[verify vcf_passthrough.raw]
// r[verify vcf_passthrough.field_map.contigs]
/// A VCF text record on a contig no header declares is refused for `Raw`
/// as for `FullRecord`, and the record before it is copied.
#[test]
fn a_raw_record_on_an_undeclared_contig_is_refused() {
    let text = SMALL.replace("chr2\t20\t", "chrX\t20\t");
    let file = VcfFile::from_bytes(text.into_bytes(), None).unwrap();
    let map = FieldMap::new(&file, file.header()).unwrap();
    let err = copied::<Raw>(&file, &map, OutputFormat::Bcf).unwrap_err();
    assert!(
        matches!(err.without_record(), VcfError::UndeclaredContig { name } if name == "chrX"),
        "{err:?}"
    );
    let full = copied::<FullRecord>(&file, &map, OutputFormat::Bcf).unwrap_err();
    assert_eq!(err.to_string(), full.to_string());
}

// r[verify vcf_passthrough.edit.lazy+3]
// r[verify vcf_passthrough.edit+4]
/// The first edit of a stored BCF record encodes all of it and then
/// applies; a record left alone is transferred.
#[test]
fn an_edit_of_a_stored_record_applies_to_the_whole_record() {
    let file = small_bcf();
    let dp = file.header().info_key::<Scalar<i32>>("DP").unwrap();
    let s1 = file.header().info_key::<Str>("S1").unwrap();
    let ps = file.header().format_key::<Str>("PS").unwrap();
    for (edit, expected) in [
        (
            0,
            "chr1\t10\trs1\tA\tG,T\t30\tq10\tDP=9;AF=0.5,0.25;S1=a%b,c\tGT:DP:PS\t0/1:3:x\t1|2:.:y",
        ),
        (1, "chr1\t10\trs1\tA\tG,T\t30\tq10\tDP=5;AF=0.5,0.25\tGT:DP:PS\t0/1:3:x\t1|2:.:y"),
        (2, "chr1\t10\trs1\tA\tG,T\t30\tq10\tDP=5;AF=0.5,0.25;S1=a%b,c\tGT:DP\t0/1:3\t1|2:."),
        (
            3,
            "chr1\t10\trs1\tA\tG,T\t30\tq10\tDP=5;AF=0.5,0.25;S1=a%b,c\tGT:DP:PS\t0/1:3:x\t1|2:.:y",
        ),
    ] {
        let mut out = Vec::new();
        let mut writer =
            Writer::new(&mut out, OutputFormat::Vcf).write_header(file.header()).unwrap();
        let mut reader = file.reader::<Raw>().open().unwrap();
        let record = reader.next_record().unwrap().unwrap();
        let mut copy = writer.copy_record(record).unwrap();
        match edit {
            0 => dp.encode(&mut copy, 9).unwrap(),
            1 => assert!(copy.remove_info(&s1).unwrap()),
            2 => assert!(copy.remove_format(&ps).unwrap()),
            _ => {}
        }
        copy.emit().unwrap();
        writer.finish().unwrap();
        assert_eq!(records_of(&out), [expected], "edit {edit}");
    }
}

// r[verify vcf_passthrough.raw]
/// `Raw` holds the bytes `FullRecord` holds and computes its locus, for
/// BCF and for VCF text.
#[test]
fn raw_is_the_stored_record() {
    for name in ["rastair.bcf", "rastair.vcf.gz"] {
        let file = VcfFile::open(data(name)).unwrap();
        let mut reader = file.reader::<(FullRecord, Raw)>().open().unwrap();
        let mut n = 0;
        while let Some((full, raw)) = reader.next_record().unwrap() {
            assert_eq!(raw.raw_bytes(), full.raw_bytes());
            assert_eq!(&raw.locus().unwrap(), full.locus());
            assert_eq!(raw.header_id(), full.header_id());
            n += 1;
        }
        assert_eq!(n, 400, "{name}");
    }
}

// r[verify vcf_passthrough.plan+2]
// r[verify vcf_passthrough.transfer+3]
// r[verify vcf_passthrough.field_map.contigs]
/// An output header that orders the contigs differently gives them other
/// tids: a transferred record is written under its contig's output tid,
/// as a re-encoded one is, and reads back on the contig it was on.
#[test]
fn a_transfer_writes_the_outputs_contig_index() {
    // Every record on chr2, so the copies are sorted under either order.
    let text = SMALL.replace("chr1\t10\t", "chr2\t10\t");
    let file = VcfFile::from_bytes(text.clone().into_bytes(), None).unwrap();
    let file = VcfFile::from_bytes(copy(&file, OutputFormat::Bcf), None).unwrap();
    let swapped = text.replace(
        "##contig=<ID=chr1,length=1000>\n##contig=<ID=chr2,length=1000>\n",
        "##contig=<ID=chr2,length=1000>\n##contig=<ID=chr1,length=1000>\n",
    );
    let output = VcfFile::from_bytes(swapped.into_bytes(), None).unwrap();
    let output = output.header();
    assert_ne!(file.header().contig("chr2").unwrap().tid(), output.contig("chr2").unwrap().tid());
    let map = FieldMap::new(&file, output).unwrap();
    for format in FORMATS {
        let got = copied::<Raw>(&file, &map, format).unwrap();
        assert_eq!(got, copied::<FullRecord>(&file, &map, format).unwrap(), "{format:?}");
        let written = VcfFile::from_bytes(got.bytes, None).unwrap();
        let contigs: Vec<String> = written
            .reader::<seqair::vcf::Locus>()
            .open()
            .unwrap()
            .into_iter()
            .map(|locus| locus.unwrap().contig().name().to_string())
            .collect();
        assert_eq!(contigs, ["chr2", "chr2"], "{format:?}");
    }
}

/// FNV-1a, 64 bits.
fn digest(bytes: &[u8]) -> u64 {
    bytes
        .iter()
        .fold(0xcbf2_9ce4_8422_2325, |h, &b| (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3))
}

/// What a copy to `format` with index `kind` writes: the file and its index.
fn copied_with_index(file: &VcfFile, format: OutputFormat, kind: IndexKind) -> [Vec<u8>; 2] {
    let mut bytes = Vec::new();
    let mut writer =
        Writer::new(&mut bytes, format).index_kind(kind).write_header(file.header()).unwrap();
    let mut reader = file.reader::<Raw>().open().unwrap();
    while let Some(record) = reader.next_record().unwrap() {
        writer.copy_record(record).unwrap().emit().unwrap();
    }
    let (_, coordinates) = writer.finish().unwrap();
    let mut index = Vec::new();
    coordinates.unwrap().write(&mut index).unwrap();
    [bytes, index]
}

// r[verify vcf_passthrough.transfer+3]
// r[verify vcf_passthrough.copy.encoder+3]
/// The test files copied to VCF text, BGZF VCF and BCF are, byte for byte,
/// what seqair 0.11.0's `copy_record` wrote for them, before there was a
/// transfer and before the encoder's value writers were shared: the whole
/// VCF file, every BCF record as stored, and the compressed files with
/// the indexes co-produced for them (CSI, and TBI for BGZF VCF).
///
/// The compressed digests also hold the deflate implementation still: a
/// sirocco that compresses differently changes them without any change to
/// what a copy writes, and then only they are to be taken again, from a
/// build of the `seqair-v0.11.0` tag that compresses with that sirocco
/// (these are: 0.11.0 itself used libdeflate).
#[test]
fn copies_are_the_bytes_seqair_0_11_wrote() {
    type Pair = [u64; 2];
    // Plain VCF; BCF records; then file and index of: BGZF VCF with CSI,
    // BGZF VCF with TBI, BCF with CSI.
    let pinned: [(&str, u64, u64, Pair, Pair, Pair); 4] = [
        (
            "rastair.bcf",
            0x9cd3_87d0_db24_06ae,
            0xbb7f_d6fe_92d7_28b3,
            [0x8874_e39f_5af0_43f3, 0x1f37_a07b_bbea_199c],
            [0x8874_e39f_5af0_43f3, 0x0cfa_b276_a9b3_127a],
            [0x404f_b11f_e6e8_f7da, 0xaf04_6e31_7dce_d0b8],
        ),
        (
            "panel.bcf",
            0x9a38_72a5_43ff_e29f,
            0x33e3_31a0_92fb_9df6,
            [0xe70f_db79_193a_a350, 0x15de_b411_1118_308b],
            [0xe70f_db79_193a_a350, 0xef78_c1a9_cb70_a0eb],
            [0x2707_77e8_bb06_a92b, 0x6033_9ecb_1ed4_3109],
        ),
        (
            "rastair.vcf.gz",
            0x9cd3_87d0_db24_06ae,
            0xbb7f_d6fe_92d7_28b3,
            [0x8874_e39f_5af0_43f3, 0x1f37_a07b_bbea_199c],
            [0x8874_e39f_5af0_43f3, 0x0cfa_b276_a9b3_127a],
            [0x404f_b11f_e6e8_f7da, 0xaf04_6e31_7dce_d0b8],
        ),
        (
            "truth.vcf.gz",
            0x5d10_6ef0_1bf2_ea82,
            0x1281_b80c_ad38_899b,
            [0x0e3c_30c4_b212_e81f, 0x2c68_c724_659f_3278],
            [0x0e3c_30c4_b212_e81f, 0x5ee9_9fb1_2e54_78bd],
            [0xa689_b865_c1e7_090c, 0x0131_d85d_83b9_f813],
        ),
    ];
    for (name, vcf, bcf, gz_csi, gz_tbi, bcf_csi) in pinned {
        let file = VcfFile::open(data(name)).unwrap();
        let map = FieldMap::new(&file, file.header()).unwrap();
        let got = copied::<Raw>(&file, &map, OutputFormat::Vcf).unwrap();
        assert_eq!(digest(&got.bytes), vcf, "{name} to VCF");
        let got = copied::<Raw>(&file, &map, OutputFormat::Bcf).unwrap();
        let written = VcfFile::from_bytes(got.bytes, None).unwrap();
        let mut records = Vec::new();
        for record in written.reader::<Raw>().open().unwrap() {
            records.extend_from_slice(record.unwrap().raw_bytes());
        }
        assert_eq!(digest(&records), bcf, "{name} to BCF");
        for (format, kind, expected) in [
            (OutputFormat::VcfGz, IndexKind::Csi, gz_csi),
            (OutputFormat::VcfGz, IndexKind::Tbi, gz_tbi),
            (OutputFormat::Bcf, IndexKind::Csi, bcf_csi),
        ] {
            let [bytes, index] = copied_with_index(&file, format, kind);
            assert_eq!(
                [digest(&bytes), digest(&index)],
                expected,
                "{name} to {format:?} with {kind:?}"
            );
        }
    }
}

// r[verify vcf_passthrough.edit+4]
// r[verify vcf_passthrough.edit.remove+2]
// r[verify vcf_passthrough.edit.emit]
// r[verify record_encoder.format_count_limit]
/// Edited copies are what seqair 0.11.0 wrote for the same edits, read
/// from VCF text and from BCF: every edit's result, the VCF text, and the
/// BGZF VCF and BCF files with their indexes (see `support/edit_pins.rs`
/// for the edits: replacing, appending, removing, removing and encoding
/// again, GT with a `Number=G` field, END, fields only the output header
/// declares, copies dropped between records, a record of 255 FORMAT
/// fields, a VCF line of 256 that is never written, whatever an edit
/// removes). As in [`copies_are_the_bytes_seqair_0_11_wrote`], the
/// compressed digests hold the deflate implementation still too.
#[test]
fn edited_copies_are_the_bytes_seqair_0_11_wrote() {
    // Log and file of VCF text; file, CSI and TBI of BGZF VCF; log, file
    // and CSI of BCF. The same from VCF text and from BCF.
    let pinned: [(&str, [u64; 8]); 10] = [
        (
            "replace",
            [
                0xaa18_2e43_34f9_7f6d,
                0x0e26_05d2_2150_bcd5,
                0x1ce1_5abe_0ec6_a04d,
                0x46f2_734d_92d6_160d,
                0xf344_fa58_210e_da08,
                0xaa18_2e43_34f9_7f6d,
                0xc41b_d216_cf80_08c8,
                0xce9c_2193_6b04_4158,
            ],
        ),
        (
            "append",
            [
                0xe634_ac10_a353_8915,
                0xf1db_7b18_efb9_0499,
                0x7d15_5891_2bcc_d3db,
                0xc255_0bd8_d281_6b89,
                0x035f_7927_4ac4_0f70,
                0xe634_ac10_a353_8915,
                0x4983_fb46_9bfc_68d8,
                0x51e8_9124_f023_4e01,
            ],
        ),
        (
            "remove",
            [
                0x07d3_2820_708b_98bf,
                0x1db8_12af_4ee3_2a68,
                0x1162_dba6_9738_8cc0,
                0x7c0f_5af8_2a19_90bd,
                0x99d4_2dde_ce90_3c05,
                0x07d3_2820_708b_98bf,
                0x3043_da72_9da7_4d97,
                0x8ace_4715_3410_6db8,
            ],
        ),
        (
            "remove then encode again",
            [
                0xaf5d_6280_0a5b_708d,
                0xe44c_6ca2_b501_8d15,
                0xae01_aca0_e4ec_587b,
                0x166b_39d5_1303_4b0d,
                0x2dd4_a900_601c_eac1,
                0xaf5d_6280_0a5b_708d,
                0x08d5_e419_39db_ac1b,
                0xc10a_55d5_9d5b_bb22,
            ],
        ),
        (
            "GT and a Number=G field",
            [
                0x6102_d01a_1763_57d9,
                0xdc77_9993_f0da_b4b8,
                0x46d7_4892_f04c_f9ad,
                0x5863_5224_d885_2666,
                0x0d1b_a5b5_a5c4_daae,
                0x6102_d01a_1763_57d9,
                0x7662_865c_8346_0767,
                0xeb24_2de7_4fe1_b7ab,
            ],
        ),
        (
            "END",
            [
                0x6efa_98f0_493b_49c8,
                0xc114_cabe_f204_70bb,
                0x8764_7ebc_824a_1fd3,
                0x855c_4265_7a26_67d7,
                0x5374_21b2_ae5e_070f,
                0x6efa_98f0_493b_49c8,
                0x6bd8_74b0_02c1_8732,
                0xdcce_a34d_b02a_51fd,
            ],
        ),
        (
            "fields the output header adds",
            [
                0xcc5c_da4c_207b_6872,
                0xf969_eb82_bbe9_0b12,
                0xb11b_6ff5_cc56_fb29,
                0x460e_5587_cf17_b4f1,
                0x65fc_5d22_50fc_ef8a,
                0xcc5c_da4c_207b_6872,
                0xdcc4_9990_901d_04df,
                0xa36e_4c76_f43f_5ca0,
            ],
        ),
        (
            "copies dropped between records",
            [
                0x026b_2d15_0b46_cc0e,
                0xbb6c_ac49_a19b_ccbe,
                0x8550_95f9_8790_d3d3,
                0x1f28_84de_56eb_fa89,
                0x9b68_aef0_f9f2_6608,
                0x026b_2d15_0b46_cc0e,
                0xf653_337b_f187_42e9,
                0x29b8_b3f9_e0f5_6cd5,
            ],
        ),
        (
            "255 FORMAT fields",
            [
                0x4bb9_52f6_502a_67e8,
                0xaafa_6d8a_d719_0314,
                0x102d_4027_aa8d_4866,
                0x282d_c452_7c03_75c4,
                0x5f3b_16b0_021e_a474,
                0x4bb9_52f6_502a_67e8,
                0x04c3_59e6_5704_50f1,
                0x4d9b_2d3e_bb5d_2b60,
            ],
        ),
        (
            "256 FORMAT fields",
            [
                0x3295_271d_1e5a_3056,
                0x8267_0ee8_aff3_23f6,
                0x5b67_3faa_05ac_7205,
                0xc294_6f36_4302_e089,
                0x3ea8_f96b_aa22_59c6,
                0x3295_271d_1e5a_3056,
                0x3737_c4ab_6326_2e8a,
                0x2c45_07fc_bc3a_4081,
            ],
        ),
    ];
    let scenarios = edit_pins::scenarios();
    assert_eq!(scenarios.len(), pinned.len());
    for (scenario, (name, expected)) in scenarios.iter().zip(pinned) {
        assert_eq!(scenario.name, name);
        for bcf in [false, true].into_iter().filter(|&bcf| !bcf || scenario.from_bcf) {
            assert_eq!(edit_pins::run(scenario, bcf), expected, "{name}, from BCF: {bcf}");
        }
    }
}
