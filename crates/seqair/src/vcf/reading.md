# Reading VCF and BCF

<!--
These examples are the acceptance target of the reader (docs/spec/2-vcf-*.md).
Each runs as a doctest; `tests/vcf_reading_guide.rs` fails if any is marked
`ignore`. Fixtures live in tests/data/vcf/ (see its README).
-->

Open a file once, resolve the fields you need from its header, and read
records into a type that names what you want decoded. A field the type does not
hold is a compile error, a field the header declares differently is an error at
open, and nothing on disk that means "missing" reaches you as a magic value.

## Stream records and read INFO

rastair's truth loading needs FILTER, the alleles and two INFO flags — so it
reads `(Locus, Site, Info)` and never touches the samples.

```rust
use seqair::vcf::{FilterStatus, Info, InfoFlag, InfoInt, Locus, Site, VcfFile};

# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/vcf/rastair.bcf");
let file = VcfFile::open(path)?;

// Resolved once, checked against the file: a key the header declares as
// something else fails here, not on some record halfway through the file.
let cpg: InfoFlag = file.info_key("CPG")?;
let dp: InfoInt = file.info_key("DP")?;

let mut reader = file.reader::<(Locus, Site, Info)>().open()?;
let (mut kept, mut failed, mut cpg_sites) = (0, 0, 0);
while let Some((locus, site, info)) = reader.next_record()? {
    match site.filters().status() {
        FilterStatus::Pass => {}
        // `.`: no filter was applied. Some files never write PASS (GIAB
        // v5.0q, the 1000 Genomes panel): keeping only `Pass` keeps nothing.
        FilterStatus::Missing => {}
        FilterStatus::Failed(_) => {
            failed += 1;
            continue; // INFO is indexed lazily: a rejected record never pays for it
        }
    }
    kept += 1;
    if info.get(&cpg)? {
        cpg_sites += 1;
        let depth: Option<i32> = info.get(&dp)?;
        assert!(depth.is_some(), "{locus} has no DP"); // a locus displays as chr1:10437
    }
}
assert!(kept > 0 && failed > 0 && cpg_sites > 0);
# Ok(()) }
```

`FilterStatus` has three states — `Pass`, `Missing` (`.`) and `Failed` — so
deciding whether `.` counts as passing is the caller's choice, not a silent
library rule. A FILTER of `PASS;q10` is `Failed` and lists `PASS` among the
failed filters; htslib's `bcf_has_filter(…, "PASS")` calls it passing.

## One sample: no sample handles

A single-sample file reads its FORMAT fields directly. `OnlySample` checks at
open that there is exactly one sample.

```rust
use seqair::vcf::{FormatGt, FormatInt, Locus, OnlySample, Site, VcfFile};

# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/vcf/truth.vcf.gz");
let file = VcfFile::open(path)?;
let gt: FormatGt = file.format_key("GT")?;
let gq: FormatInt = file.format_key("GQ")?;

let mut reader = file.reader::<(Locus, Site, OnlySample)>().open()?;
let mut hom_alt = 0;
while let Some((_, site, sample)) = reader.next_record()? {
    let Some(genotype) = sample.get(&gt)? else { continue };
    let alleles: Vec<Option<u16>> = genotype.alleles().map(|a| a.allele).collect();
    if alleles == [Some(1), Some(1)] && site.alleles().alts().count() == 1 {
        hom_alt += 1;
        assert!(sample.get(&gq)?.is_some());
    }
}
assert!(hom_alt > 0);
# Ok(()) }
```

Each allele carries its own phase, as the file stores it; before VCF 4.4 a
genotype has no phase for its first allele, so `0|1` reads as an unphased
`0` and a phased `1`. Ask `genotype.is_phased()` whether the genotype is
phased: it answers the same in every version, as htslib infers it.

On a multi-sample file, `OnlySample` refuses to open rather than silently
reading the first sample; pick one by name with `Sample`:

```rust
use seqair::vcf::{FormatGt, Locus, OnlySample, PlanError, Sample, VcfFile, VcfReadError};

# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/vcf/panel.bcf");
let file = VcfFile::open(path)?;
let err = file.reader::<(Locus, OnlySample)>().open().unwrap_err();
assert!(matches!(err, VcfReadError::Plan(PlanError::NotSingleSample { n: 4 })));

let gt: FormatGt = file.format_key("GT")?;
let mut reader = file.reader::<(Locus, Sample)>().sample("NA12878").open()?;
while let Some((_, sample)) = reader.next_record()? {
    assert_eq!(sample.name(), "NA12878");
    assert!(sample.get(&gt)?.is_some());
}
# Ok(()) }
```

## All samples, by column or by sample

BCF stores FORMAT field by field, so reading one field across all samples is
the natural shape; reading one sample's fields is just as direct.

```rust
use seqair::vcf::{FormatGt, Locus, Samples, VcfFile};

# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/vcf/panel.bcf");
let file = VcfFile::open(path)?;
let gt: FormatGt = file.format_key("GT")?;
let na12878 = file.header().sample("NA12878")?; // a SampleIdx only a header hands out

let mut reader = file.reader::<(Locus, Samples)>().open()?;
let (_, samples) = reader.next_record()?.ok_or("empty file")?;
let column = samples.column(&gt)?.ok_or("no GT")?;
assert_eq!(column.len(), 4);
let carriers = column.filter(|g| g.as_ref().is_some_and(|g| g.alleles().any(|a| a.allele == Some(1)))).count();
assert!(carriers > 0);
assert!(samples.sample(na12878).get(&gt)?.is_some());
# Ok(()) }
```

## Region queries

A query reuses the file's parsed header and index; each call opens its own file
handle, so queries from different threads never contend.

```rust
use seqair::vcf::{Locus, VcfFile, VcfPos, VcfReadError};
use seqair_types::{Pos1, RegionString};

# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/vcf/truth.vcf.gz");
let file = VcfFile::open(path)?;
let region: RegionString = "chr1:600000-800000".parse()?;
let mut query = file.reader::<Locus>().query(&region)?;
let mut n = 0;
while let Some(locus) = query.next_record()? {
    // every record overlaps the region, a deletion starting before it included
    assert!(locus.end() >= VcfPos::At(Pos1::new(600_000).ok_or("pos")?));
    n += 1;
}
assert!(n > 0);

// A contig the header declares but no record uses is an empty query; one the
// file has never heard of is an error you can match on.
let unknown: RegionString = "chrUn_nope".parse()?;
match file.reader::<Locus>().query(&unknown) {
    Err(VcfReadError::UnknownContig { name }) => assert_eq!(name, "chrUn_nope"),
    other => panic!("expected UnknownContig, got {other:?}"),
}
# Ok(()) }
```

Visiting regions one at a time returns a record that spans two of them twice;
`query_many` merges the regions and yields every record once:

```rust
use seqair::vcf::{Locus, VcfFile};
use seqair_types::RegionString;

# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/vcf/truth.vcf.gz");
let file = VcfFile::open(path)?;
let regions: Vec<RegionString> =
    ["chr1:600000-700000", "chr1:700001-800000", "chr2:1-400000"].iter().map(|r| r.parse()).collect::<Result<_, _>>()?;
let mut query = file.reader::<Locus>().query_many(&regions)?;
let mut seen = std::collections::HashSet::new();
while let Some(locus) = query.next_record()? {
    let key = (locus.contig().name().to_owned(), locus.start());
    assert!(seen.insert(key), "a record came back twice");
}
# Ok(()) }
```

A `Region` takes a range in either coordinate system: `Pos1` ranges count as
VCF and region strings do (`a..=b`, inclusive), `Pos0` ranges as BED does
(`a..b`, half-open). `requery` points a reader at the next region, keeping its
file handle and the blocks it has already decompressed — the shape for many
small queries on one thread. `Match::StartsIn` yields only the records that
start in the region (`bcftools view -t`), the default `Overlapping` also those
that reach into it (`-r`).

```rust
use seqair::vcf::{Locus, Match, Region, VcfFile, VcfPos};
use seqair_types::{Pos0, Pos1};

# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/vcf/truth.vcf.gz");
let file = VcfFile::open(path)?;
let one_based = Region::new("chr1", Pos1::try_from(600_001u32)?..=Pos1::try_from(700_000u32)?)?;
let zero_based = Region::new("chr1", Pos0::try_from(600_000u32)?..Pos0::try_from(700_000u32)?)?;
assert_eq!(one_based, zero_based);

let mut reader = file.reader::<Locus>().matching(Match::StartsIn).query(&one_based)?;
let mut starts = Vec::new();
while let Some(locus) = reader.next_record()? {
    starts.push(locus.start());
}
// The next window, on the same file handle and block cache:
reader.requery(Region::new("chr1", Pos0::try_from(700_000u32)?..Pos0::try_from(800_000u32)?)?)?;
while let Some(locus) = reader.next_record()? {
    starts.push(locus.start());
}
let (first, last) = (VcfPos::At(Pos1::try_from(600_001u32)?), VcfPos::At(Pos1::try_from(800_000u32)?));
assert!(!starts.is_empty() && starts.iter().all(|&s| first <= s && s <= last));
assert!(starts.is_sorted());
# Ok(()) }
```

Data built in memory has no index file. `VcfFile::from_bytes_indexed` builds a
CSI by reading every record once, so a test can query VCF text it wrote
itself. Plain text is BGZF-compressed in memory first, so the file then says it
is `VcfGz`: the format is what is read. `from_bytes` never pays for this.

```rust
use seqair::vcf::{Locus, Region, VcfFile, VcfFormat};

# fn main() -> Result<(), Box<dyn std::error::Error>> {
let text = concat!(
    "##fileformat=VCFv4.3\n##contig=<ID=chr1>\n##contig=<ID=chr2>\n",
    "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    "chr1\t100\t.\tA\t<DEL>\t.\t.\tEND=500\n",
    "chr1\t300\t.\tC\tT\t.\t.\t.\n",
    "chr2\t10\t.\tG\tA\t.\t.\t.\n",
);
let file = VcfFile::from_bytes_indexed(text.as_bytes().to_vec())?;
assert_eq!(file.format(), VcfFormat::VcfGz);
let region: Region = "chr1:400-450".parse()?;
let mut reader = file.reader::<Locus>().query(&region)?;
// Only the deletion reaches into chr1:400-450.
assert_eq!(reader.next_record()?.map(ToString::to_string).as_deref(), Some("chr1:100-500"));
assert!(reader.next_record()?.is_none());
# Ok(()) }
```

## Many threads

`VcfFile` is `Send + Sync + Clone`. Split a file into partitions and read each on
its own thread; every record belongs to exactly one partition, so the union is
the file, with nothing visited twice.

```rust
use seqair::vcf::{Locus, VcfFile};

# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/vcf/rastair.bcf");
let file = VcfFile::open(path)?;
let partitions = file.partitions(std::num::NonZeroUsize::try_from(4)?)?;
let counts = std::thread::scope(|s| {
    let handles: Vec<_> = partitions
        .iter()
        .map(|p| {
            let file = &file;
            s.spawn(move || -> Result<usize, seqair::vcf::VcfReadError> {
                let mut reader = file.reader::<Locus>().partition(p)?;
                let mut n = 0;
                while reader.next_record()?.is_some() {
                    n += 1;
                }
                Ok(n)
            })
        })
        .collect();
    handles.into_iter().map(|h| h.join().expect("thread")).collect::<Result<Vec<_>, _>>()
})?;
assert_eq!(counts.iter().sum::<usize>(), 400);
# Ok(()) }
```

## Owning records: `read_into`, `records()`

`next_record` lends a record until the next call. To keep records — one per
input in a merge, a window of neighbours — own them: `read_into` reuses your
buffer, `records()` hands out a fresh record each time.

```rust
use seqair::vcf::{Locus, VcfFile};

# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/vcf");
// Two inputs merged by position, one owned record per input (HiPhase's pattern).
let files = [VcfFile::open(format!("{dir}/rastair.bcf"))?, VcfFile::open(format!("{dir}/rastair.vcf.gz"))?];
let mut readers = files.iter().map(|f| f.reader::<Locus>().open()).collect::<Result<Vec<_>, _>>()?;
let mut heads: Vec<Locus> = Vec::new();
for reader in &mut readers {
    // `read` hands out an owned record; later `read_into(&mut rec)` reuses its buffers.
    heads.push(reader.read()?.ok_or("empty input")?);
}
// Same record from BCF and VCF text. (The loci themselves differ: each names
// a contig of its own file's header, and a contig id never crosses headers.)
assert_eq!(heads[0].contig().name(), heads[1].contig().name());
assert_eq!((heads[0].start(), heads[0].end()), (heads[1].start(), heads[1].end()));

// Or an ordinary iterator of owned records, for peekable(), channels, collect:
let all: Vec<Locus> = files[0].reader::<Locus>().open()?.records().collect::<Result<_, _>>()?;
assert_eq!(all.len(), 400);
# Ok(()) }
```

## Positions only

riker masks the reference span of every variant. `Locus` alone skips everything
past the fixed fields; the end already accounts for INFO END, SVLEN and gVCF
blocks, as htslib computes it.

```rust
use seqair::vcf::{Locus, VcfFile};

# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/vcf/truth.vcf.gz");
let file = VcfFile::open(path)?;
let mut reader = file.reader::<Locus>().open()?;
let mut longest = 0;
while let Some(locus) = reader.next_record()? {
    // The reference bases, as 1-based inclusive positions; `None` for a
    // record on the telomere before base 1 only.
    if let Some(bases) = locus.bases() {
        longest = longest.max(bases.end().as_u32() - bases.start().as_u32() + 1);
    }
    let start0 = locus.start().pos0(); // 0-based, `None` for the telomere: no -1
    assert!(start0.is_some());
}
assert!(longest > 1); // the deletions span more than their first base
# Ok(()) }
```

## Fields a header leaves out, and fields a record lacks

Not every file declares what it uses, and not every record holds every
field. `file.info_key` resolves what the header declares, in VCF text and
BCF alike; a record using a key the header leaves out logs a warning.
To read such keys anyway, ask for them through `file.lenient()`: a key VCF
4.5 reserves (`SVTYPE`, `SVLEN`, `END`, `PS`, …) is typed as VCF defines
it, any other reads as a String. An optional
field is an `Option` of a key, decided once. And `has` tells a field the
record does not hold from one it holds as `.`.

```rust
use seqair::vcf::{FormatInt, Info, InfoAny, InfoFlag, InfoString, Locus, OnlySample, VcfFile};

# fn main() -> Result<(), Box<dyn std::error::Error>> {
// (`concat!`: in a doctest, a line starting with `##` loses a `#`.)
let text = concat!(
    "##fileformat=VCFv4.3\n##contig=<ID=chr1>\n",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
    "\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n\
chr1\t100\t.\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;SVLEN=50;TRID=t1\tGT:PS\t0|1:100\n\
chr1\t200\t.\tC\tT\t.\tPASS\tTRID=.\tGT:PS\t0/1:.\n\
chr1\t300\t.\tG\tA\t.\tPASS\t.\tGT\t1/1\n");
let file = VcfFile::from_bytes(text.as_bytes().to_vec(), None)?;

// The header does not declare SVTYPE: a plain key does not resolve it.
let plain: Option<InfoString> = file.info_key_opt("SVTYPE")?;
assert!(plain.is_none());
let lenient = file.lenient();
// Reserved by VCF, so typed as VCF says, though the header is silent.
let svtype: InfoString = lenient.info_key("SVTYPE")?;
let ps: FormatInt = lenient.format_key("PS")?;
// A tool's own key: present or not, whatever its type.
let trid: InfoAny = lenient.info_key("TRID")?;
// An annotation this file may not have: `None` here, an error only if
// the file declares it as something a flag cannot read.
let cpg: Option<InfoFlag> = file.info_key_opt("CPG")?;
assert!(cpg.is_none());

let mut reader = file.reader::<(Locus, Info, OnlySample)>().open()?;
let mut seen = Vec::new();
while let Some((locus, info, sample)) = reader.next_record()? {
    let tandem_repeat = info.get(&trid)?.is_some_and(|v| !v.is_missing());
    let phase = match (sample.has(&ps)?, sample.get(&ps)?) {
        (false, _) => "no PS",  // FORMAT does not name PS
        (true, None) => "PS .", // named, but `.` for this sample
        (true, Some(_)) => "phased",
    };
    let svtype = info.get(&svtype)?.map(str::to_owned);
    seen.push((locus.to_string(), svtype, tandem_repeat, phase));
}
assert_eq!(
    seen,
    [
        // The undeclared SVLEN sets the end, as tabix reads it.
        ("chr1:100-150".to_owned(), Some("DEL".to_owned()), true, "phased"),
        ("chr1:200".to_owned(), None, false, "PS ."),
        ("chr1:300".to_owned(), None, false, "no PS"),
    ]
);
# Ok(()) }
```

The turbofish of `info_key::<V>` names the value marker (`Str`,
`Scalar<i32>`, `OptArr<f32>`), not a key alias such as `InfoString`; with
an alias, annotate the binding instead (`let k: Option<InfoString> =
file.info_key_opt("X")?`). A reader of a `VcfStream` has no `VcfFile` at
hand: `reader.keys()` resolves keys as the file would.

A key the header does not declare reads only this file: a writer refuses it,
since the header it writes has no id for the field. BCF names fields by the
header's dictionary, so a BCF file has exactly the header's fields: there a
lenient key resolves the same way but finds nothing.
`OptArr<T>` (`InfoIntOpts`, `FormatFloatOpts`, …) reads a field of any
`Number` and lets elements be `.`; `Arr<T>` (`FormatFloats`, …) fails on an
element missing inside the vector.

## Errors you can act on

```rust
use seqair::vcf::{InfoInt, KeyError, KeyKind, Scalar, VcfFile, VcfReadError, ValueType};

# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/vcf/rastair.bcf");
let file = VcfFile::open(path)?;
// BQ is declared Float: asking for an integer is caught before any record is read.
let err = file.info_key::<Scalar<i32>>("BQ").unwrap_err();
assert!(matches!(err, KeyError::TypeMismatch { declared: ValueType::Float, requested: ValueType::Integer, .. }));
let missing: Result<InfoInt, _> = file.info_key("NOPE");
assert!(matches!(missing, Err(KeyError::UnknownField { kind: KeyKind::Info, .. })));

// A malformed record says where it is; what is wrong is its source.
let text = concat!(
    "##fileformat=VCFv4.3\n##contig=<ID=chr1>\n",
    "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n",
    "\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
chr1\t5\t.\tA\tC\t.\t.\tDP=lots\n");
let file = VcfFile::from_bytes(text.as_bytes().to_vec(), None)?;
let dp: InfoInt = file.info_key("DP")?;
let info = file.reader::<seqair::vcf::Info>().open()?.read()?.ok_or("empty")?;
let err = info.get(&dp).unwrap_err();
assert_eq!(err.to_string(), "malformed record 1 (line 5) at chr1:5");
let VcfReadError::Record { at, source } = &err else { unreachable!() };
assert_eq!((at.number, at.line), (Some(1), Some(5)));
assert!(std::error::Error::source(source).is_some_and(|e| e.to_string().contains("\"lots\"")));
# Ok(()) }
```

## Your own record type

Tuples cover the common shapes; for anything else, implement `Fields` and
decode straight into your own struct. Everything that depends only on the file
happens once, in `plan`, through its `PlanContext`.

```rust
use seqair::vcf::{
    Allele, Fields, FilterStatus, InfoFlag, PlanContext, PlanError, RawRecord, Sections, VcfFile,
    VcfPos, VcfReadError,
};

/// What rastair's `verify` keeps of a truth record: passing SNVs only.
#[derive(Clone, Debug)]
struct TruthSnv {
    pos: VcfPos,
    ref_base: u8,
    alt_base: u8,
    cpg: bool,
}

#[derive(Clone, Debug)]
struct Truth(Option<TruthSnv>);

struct Plan {
    cpg: InfoFlag,
}

impl Fields for Truth {
    type Plan = Plan;
    fn plan(cx: &PlanContext<'_>) -> Result<Plan, PlanError> {
        Ok(Plan { cpg: cx.info_key("CPG")? })
    }
    fn needs(_: &Plan) -> Sections {
        Sections::SITE | Sections::INFO
    }
    fn new(plan: &Plan, raw: RawRecord<'_>) -> Result<Self, VcfReadError> {
        let site = raw.site()?;
        let mut alts = site.alleles().alts();
        let snv = match (site.filters().status(), site.alleles().reference(), alts.next(), alts.next()) {
            (FilterStatus::Pass, &[r], Some(Allele::Bases(&[a])), None) => Some(TruthSnv {
                pos: raw.locus()?.start(),
                ref_base: r,
                alt_base: a,
                cpg: raw.info()?.get(&plan.cpg)?,
            }),
            _ => None,
        };
        Ok(Truth(snv))
    }
}

# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/vcf/rastair.bcf");
let file = VcfFile::open(path)?;
let mut reader = file.reader::<Truth>().open()?;
let mut snvs = Vec::new();
while let Some(Truth(snv)) = reader.next_record()? {
    snvs.extend(snv.clone());
}
assert!(!snvs.is_empty());
# Ok(()) }
```

`Fields` has no error type of its own: `Err` is a malformed record. An
outcome of your domain — a call without a genotype, a site you skip — is
part of the value, as `Truth(Option<TruthSnv>)` above or `Call` below. A type
reading one sample's FORMAT finds it with `selected_sample()`, the selection
`Sample` itself makes, so `.sample(name)` and "the only sample" work for it
too:

```rust
use seqair::vcf::{
    Fields, FormatGt, PlanContext, PlanError, RawRecord, SampleIdx, Sections, VcfFile, VcfReadError,
};

/// One sample's genotype, or why it has none.
#[derive(Clone, Debug)]
struct Call(Result<Vec<Option<u16>>, NoCall>);

#[derive(Clone, Debug, PartialEq)]
enum NoCall {
    /// The record's FORMAT has no GT.
    NoGenotype,
    /// GT is `.` for this sample.
    Missing,
}

struct CallPlan {
    sample: SampleIdx,
    gt: FormatGt,
}

impl Fields for Call {
    type Plan = CallPlan;
    fn plan(cx: &PlanContext<'_>) -> Result<CallPlan, PlanError> {
        Ok(CallPlan { sample: cx.selected_sample()?, gt: cx.format_key("GT")? })
    }
    fn needs(plan: &CallPlan) -> Sections {
        Sections::sample(plan.sample) // that sample's bytes only
    }
    fn new(plan: &CallPlan, raw: RawRecord<'_>) -> Result<Self, VcfReadError> {
        let sample = raw.sample(plan.sample)?;
        Ok(Call(match (sample.has(&plan.gt)?, sample.get(&plan.gt)?) {
            (false, _) => Err(NoCall::NoGenotype),
            (true, None) => Err(NoCall::Missing),
            (true, Some(gt)) => Ok(gt.alleles().map(|a| a.allele).collect()),
        }))
    }
}

# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/vcf/panel.bcf");
let file = VcfFile::open(path)?;
let mut reader = file.reader::<Call>().sample("NA12878").open()?;
let mut called = 0;
while let Some(Call(call)) = reader.next_record()? {
    called += usize::from(call.is_ok());
}
assert!(called > 0);

// Runtime context — a sample chosen elsewhere, a threshold, a region — lives
// in a plan you build; `with_plan` reads with it instead of calling `plan`.
let plan = CallPlan { sample: file.header().sample("HG00096")?, gt: file.format_key("GT")? };
let calls: Vec<Call> = file.reader::<Call>().with_plan(plan).open()?.into_iter().collect::<Result<_, _>>()?;
assert_eq!(calls.len(), 150);
# Ok(()) }
```

A record that makes zero or several values of yours (a multi-allelic site
split per ALT, a symbolic allele skipped) does not fit one `Fields` value:
read a tuple of components and turn each record into your values after.

```rust
use seqair::vcf::{Allele, Locus, Site, VcfFile};

# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/vcf/truth.vcf.gz");
let file = VcfFile::open(path)?;
let mut reader = file.reader::<(Locus, Site)>().open()?;
let mut variants: Vec<(Locus, Vec<u8>)> = Vec::new();
while let Some((locus, site)) = reader.next_record()? {
    for alt in site.alleles().alts() {
        if let Allele::Bases(bases) = alt {
            variants.push((locus.clone(), bases.to_vec()));
        }
    }
}
assert!(variants.len() >= 1237);
# Ok(()) }
```

## Writing what you read: conversion and edits

[`Writer::copy_record`](crate::vcf::Writer::copy_record) copies a
[`FullRecord`] into any output format whose header is the file's own or was
derived from it with [`to_builder`](crate::vcf::VcfHeader::to_builder); the
[`RecordEdit`](crate::vcf::RecordEdit) it returns takes the output header's
keys like any record encoder: `key.encode(&mut edit, value)` replaces a field
where it stands (or appends it), `remove_info`/`remove_format` drop one.
Behind it is a [`FieldMap`](crate::vcf::FieldMap), the input's fields
translated to the output header's and checked once; build one yourself for
an unrelated output header, or to drop undeclared keys, and copy with
`copy_record_with`. Converting VCF to BCF is a copy with the file's own header:

```rust
use seqair::vcf::{FullRecord, OutputFormat, VcfFile, Writer};

# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/vcf/rastair.vcf.gz");
let file = VcfFile::open(path)?;
let mut writer = Writer::new(Vec::new(), OutputFormat::Bcf).write_header(file.header())?;
let mut reader = file.reader::<FullRecord>().open()?;
while let Some(record) = reader.next_record()? {
    writer.copy_record(record)?.emit()?;
}
let (bcf, index) = writer.finish()?;
assert_eq!(VcfFile::from_bytes(bcf, None)?.reader::<FullRecord>().open()?.into_iter().count(), 400);
assert!(index.is_some());
# Ok(()) }
```

A record that is only passed on need not be decoded: [`Raw`] holds its bytes
as stored and is copied the same way, and a tuple puts the components a
decision reads beside it. Either way a record is written in one walk over
its stored bytes, the fields edited spliced in, and the output is the same:

```rust
use seqair::vcf::{FilterStatus, OutputFormat, Raw, Site, VcfFile, Writer};

# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/vcf/rastair.bcf");
let file = VcfFile::open(path)?;
let mut writer = Writer::new(Vec::new(), OutputFormat::Vcf).write_header(file.header())?;
let mut reader = file.reader::<(Site, Raw)>().open()?;
while let Some((site, raw)) = reader.next_record()? {
    if site.filters().status() == FilterStatus::Pass {
        writer.copy_record(raw)?.emit()?;
    }
}
let (vcf, _) = writer.finish()?;
assert_eq!(String::from_utf8(vcf)?.lines().filter(|l| !l.starts_with('#')).count(), 262);
# Ok(()) }
```

Rewriting a few fields and keeping the rest: derive the output header with
[`to_builder`](crate::vcf::VcfHeader::to_builder), remove what you redefine,
register the new definitions, and encode them into every copy. A name
removed from the builder is never copied from the input, even when you
register it again: the new PS below holds only what you write.

```rust
use seqair::vcf::record_encoder::{FormatFieldDef, Scalar};
use seqair::vcf::{FormatGt, FullRecord, Genotype, OutputFormat, VcfFile, Writer};

# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/vcf/panel.bcf");
let file = VcfFile::open(path)?;
let mut builder = file.header().to_builder();
builder.remove_format("PS"); // a field the input may declare differently
builder.add_other_line("phaser_version=1.0");
let mut builder = builder.formats();
let ps = builder.register_format(&FormatFieldDef::<Scalar<i32>>::new("PS", "Phase set"))?;
let output = builder.build()?;

let in_gt: FormatGt = file.format_key("GT")?;
let out_gt: FormatGt = output.format_key("GT")?;
let mut writer = Writer::new(Vec::new(), OutputFormat::VcfGz).write_header(&output)?;
let mut reader = file.reader::<FullRecord>().open()?;
let (mut gts, mut sets) = (Vec::new(), Vec::new());
while let Some(record) = reader.next_record()? {
    gts.clear();
    sets.clear();
    for (i, gt) in record.samples().column(&in_gt)?.into_iter().flatten().enumerate() {
        // Phase every diploid call; leave the others as they were.
        match gt.map(|g| g.to_genotype()) {
            Some(Genotype { alleles, .. }) if alleles.len() == 2 => {
                gts.push(Genotype { alleles, phased: [true].into_iter().collect() });
                sets.push(Some(i32::try_from(record.locus().start().pos1().map_or(0, |p| p.as_u32()))?));
            }
            other => {
                gts.push(other.unwrap_or_else(Genotype::missing_diploid));
                sets.push(None);
            }
        }
    }
    let mut edit = writer.copy_record(record)?;
    if !gts.is_empty() {
        out_gt.encode(&mut edit, &gts)?; // replaces GT where it stands
        ps.encode_opt(&mut edit, &sets)?; // appended: `.` where `None`
    }
    edit.emit()?;
}
writer.finish()?;
# Ok(()) }
```

A field the input header declares and the output header does not is left
out of every copy; one both declare must have the same `Type` and `Number`,
or building the map fails. Keys and filters a VCF text file uses without
declaring them fail the copy with `VcfError::UndeclaredField` unless the
output header declares them — as `String`, or, for a key VCF 4.5 reserves
(`SVTYPE`, `END`, …), with its reserved `Type` and `Number`, as the reader
reads it — or the map is built with `.drop_undeclared()`: a writer cannot add
header lines once records follow. Dropping never makes a record pass: one
whose failed filters would all be dropped still fails the copy.
Values are written again, not copied as bytes, so the output is what bcftools
writes for the same records (`0.10` comes out `0.1`, integers take the
smallest BCF type).
