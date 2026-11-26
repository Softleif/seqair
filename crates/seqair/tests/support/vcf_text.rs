// Generated VCF text, for the tests that copy it: shared by the passthrough
// integration tests and the transfer's unit tests (which `include!` it, so
// it carries no inner attributes), which hold the same records to the copy
// as it was made before the transfer.

use hegel::prelude::*;

/// `(ID, Number, Type)` of the INFO fields a generated header declares.
pub const INFO: [(&str, &str, &str); 9] = [
    ("DP", "1", "Integer"),
    ("AF", "A", "Float"),
    ("AD", "R", "Integer"),
    ("IA", ".", "Integer"),
    ("FA", ".", "Float"),
    ("FL", "0", "Flag"),
    ("S1", "1", "String"),
    ("SS", ".", "String"),
    ("END", "1", "Integer"),
];

/// FORMAT fields; DP and AD share their ids with INFO's.
pub const FORMAT: [(&str, &str, &str); 6] = [
    ("GT", "1", "String"),
    ("DP", "1", "Integer"),
    ("AD", "R", "Integer"),
    ("FO", ".", "Float"),
    ("XS", ".", "String"),
    ("FT", "1", "String"),
];

const FLOATS: [&str; 7] = ["0.5", "-1", "1e-05", "3.14159", "100", "0", "2.5e+08"];

fn int(tc: &TestCase) -> String {
    let v = if tc.draw(gs::booleans()) {
        tc.draw(gs::integers::<i32>().min_value(-1000).max_value(1000))
    } else {
        // The int32 reserved band (MISSING, END_OF_VECTOR, …) is not data.
        tc.draw(gs::integers::<i32>().min_value(i32::MIN + 8))
    };
    v.to_string()
}

fn float(tc: &TestCase) -> String {
    tc.draw(gs::sampled_from(FLOATS.to_vec())).to_owned()
}

/// A string value: one word, or for a field that may hold a list, words
/// joined by `,` (which a copy must not percent-encode).
fn word(tc: &TestCase, list: bool) -> String {
    let n_words = if list { tc.draw(gs::integers::<usize>().min_value(1).max_value(3)) } else { 1 };
    let words: Vec<String> = (0..n_words)
        .map(|_| {
            let n = tc.draw(gs::integers::<usize>().min_value(1).max_value(4));
            (0..n).map(|_| tc.draw(gs::sampled_from(vec!['a', 'Z', '0', '_', '%']))).collect()
        })
        .collect();
    words.join(",")
}

/// A value of a field declared `number`, `typ` in a record of `n_allele`
/// alleles; `None` where the record cannot hold the field (`A` without ALT).
fn value(tc: &TestCase, number: &str, typ: &str, n_allele: usize) -> Option<String> {
    let count = match number {
        "A" => n_allele - 1,
        "R" => n_allele,
        "." => tc.draw(gs::integers::<usize>().min_value(1).max_value(3)),
        n => n.parse().unwrap(),
    };
    if count == 0 {
        return None;
    }
    if tc.draw(gs::integers::<u8>().max_value(5)) == 0 {
        return Some(".".to_owned());
    }
    let element = |tc: &TestCase| match typ {
        "Integer" | "Float" if tc.draw(gs::integers::<u8>().max_value(5)) == 0 => ".".to_owned(),
        "Integer" => int(tc),
        "Float" => float(tc),
        _ => word(tc, number == "."),
    };
    if typ == "String" {
        return Some(element(tc));
    }
    Some((0..count).map(|_| element(tc)).collect::<Vec<_>>().join(","))
}

fn genotype(tc: &TestCase, n_allele: usize) -> String {
    if tc.draw(gs::integers::<u8>().max_value(6)) == 0 {
        return ".".to_owned();
    }
    let ploidy = tc.draw(gs::integers::<usize>().min_value(1).max_value(3));
    let mut gt = String::new();
    for i in 0..ploidy {
        if i > 0 {
            gt.push(if tc.draw(gs::booleans()) { '|' } else { '/' });
        }
        match tc.draw(gs::optional(gs::integers::<usize>().max_value(n_allele - 1))) {
            Some(a) => gt.push_str(&a.to_string()),
            None => gt.push('.'),
        }
    }
    gt
}

fn shuffled<T: Clone>(tc: &TestCase, items: &[T]) -> Vec<T> {
    let mut keyed: Vec<(u32, T)> =
        items.iter().map(|i| (tc.draw(gs::integers::<u32>()), i.clone())).collect();
    keyed.sort_by_key(|(k, _)| *k);
    keyed.into_iter().map(|(_, i)| i).collect()
}

fn bases(tc: &TestCase) -> String {
    let n = tc.draw(gs::integers::<usize>().min_value(1).max_value(3));
    (0..n).map(|_| tc.draw(gs::sampled_from(vec!['A', 'C', 'G', 'T']))).collect()
}

/// A VCF file: a header declaring [`INFO`], [`FORMAT`], two FILTERs and two
/// contigs, and sorted records drawing on all of it.
pub fn vcf_text(tc: &TestCase) -> String {
    vcf_text_with(tc, false)
}

/// [`vcf_text`]; `gt`: every record with samples has GT.
pub fn vcf_text_with(tc: &TestCase, gt: bool) -> String {
    let version = tc.draw(gs::sampled_from(vec!["4.2", "4.3", "4.4", "4.5"]));
    let n_samples = tc.draw(gs::integers::<usize>().max_value(3));
    let mut text = format!("##fileformat=VCFv{version}\n");
    text.push_str("##FILTER=<ID=PASS,Description=\"All filters passed\">\n");
    text.push_str("##FILTER=<ID=q10,Description=\"q\">\n##FILTER=<ID=lowDP,Description=\"d\">\n");
    for (id, n, t) in INFO {
        text.push_str(&format!("##INFO=<ID={id},Number={n},Type={t},Description=\"i\">\n"));
    }
    for (id, n, t) in FORMAT {
        text.push_str(&format!("##FORMAT=<ID={id},Number={n},Type={t},Description=\"f\">\n"));
    }
    text.push_str("##contig=<ID=chr1,length=100000>\n##contig=<ID=chr2,length=100000>\n");
    text.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO");
    if n_samples > 0 {
        text.push_str("\tFORMAT");
        for i in 0..n_samples {
            text.push_str(&format!("\tS{i}"));
        }
    }
    text.push('\n');
    let n_records = tc.draw(gs::integers::<usize>().min_value(1).max_value(6));
    let mut sites: Vec<(usize, u32)> = (0..n_records)
        .map(|_| {
            let contig = tc.draw(gs::integers::<usize>().max_value(1));
            (contig, tc.draw(gs::integers::<u32>().min_value(1).max_value(90_000)))
        })
        .collect();
    sites.sort_unstable();
    for (contig, pos) in sites {
        let reference = bases(tc);
        let n_alt = tc.draw(gs::integers::<usize>().max_value(2));
        let alts: Vec<String> = (0..n_alt)
            .map(|_| match tc.draw(gs::integers::<u8>().max_value(4)) {
                0 => "<DEL>".to_owned(),
                1 => "*".to_owned(),
                _ => bases(tc),
            })
            .collect();
        let n_allele = 1 + n_alt;
        let ids = match tc.draw(gs::integers::<u8>().max_value(2)) {
            0 => ".".to_owned(),
            1 => format!("rs{}", tc.draw(gs::integers::<u16>())),
            _ => {
                format!("rs{};id{}", tc.draw(gs::integers::<u16>()), tc.draw(gs::integers::<u16>()))
            }
        };
        let qual = if tc.draw(gs::booleans()) { float(tc) } else { ".".to_owned() };
        let filter = tc.draw(gs::sampled_from(vec!["PASS", ".", "q10", "q10;lowDP"]));
        let mut info = Vec::new();
        for (id, n, t) in shuffled(tc, &INFO) {
            if !tc.draw(gs::booleans()) {
                continue;
            }
            match (id, t) {
                (_, "Flag") => info.push(id.to_owned()),
                ("END", _) => {
                    let end = pos + tc.draw(gs::integers::<u32>().max_value(500));
                    info.push(format!("END={end}"));
                }
                _ => {
                    if let Some(v) = value(tc, n, t, n_allele) {
                        info.push(format!("{id}={v}"));
                    }
                }
            }
        }
        let info = if info.is_empty() { ".".to_owned() } else { info.join(";") };
        let alt = if alts.is_empty() { ".".to_owned() } else { alts.join(",") };
        let chrom = ["chr1", "chr2"][contig];
        let mut line =
            format!("{chrom}\t{pos}\t{ids}\t{reference}\t{alt}\t{qual}\t{filter}\t{info}");
        if n_samples > 0 {
            let mut keys: Vec<(&str, &str, &str)> = Vec::new();
            if gt || tc.draw(gs::booleans()) {
                keys.push(FORMAT[0]);
            }
            let rest: Vec<_> = FORMAT[1..]
                .iter()
                .copied()
                .filter(|(id, ..)| id != &"AD" || n_allele > 0)
                .collect();
            keys.extend(shuffled(tc, &rest).into_iter().filter(|_| tc.draw(gs::booleans())));
            if keys.is_empty() {
                keys.push(FORMAT[1]);
            }
            let names: Vec<&str> = keys.iter().map(|(id, ..)| *id).collect();
            line.push('\t');
            line.push_str(&names.join(":"));
            for _ in 0..n_samples {
                let mut values: Vec<String> = keys
                    .iter()
                    .map(|(id, n, t)| {
                        if *id == "GT" {
                            genotype(tc, n_allele)
                        } else {
                            value(tc, n, t, n_allele).unwrap_or_else(|| ".".to_owned())
                        }
                    })
                    .collect();
                // A sample may drop trailing fields.
                let keep = tc.draw(gs::integers::<usize>().min_value(1).max_value(values.len()));
                values.truncate(keep);
                line.push('\t');
                line.push_str(&values.join(":"));
            }
        }
        text.push_str(&line);
        text.push('\n');
    }
    text
}
