//! VCF text values ([VCF45] §1.6): integers, floats and strings as written,
//! `.` for missing, vectors separated by `,`.

use core::marker::PhantomData;
use core::num::IntErrorKind;
use std::str::Utf8Error;

use super::values::GtAllele;
use crate::io::text_scan::find_byte;
use crate::vcf::bcf_encoding::reserved_int;

// r[impl vcf_reader.errors+3]
/// The bytes of a malformed value, for its error message: at most the first
/// [`Offending::MAX`], escaped when shown.
#[derive(Clone, PartialEq, Eq)]
pub struct Offending {
    bytes: Box<[u8]>,
    truncated: bool,
}

impl Offending {
    /// Most bytes kept.
    pub const MAX: usize = 64;

    pub(crate) fn new(bytes: &[u8]) -> Self {
        let kept = bytes.get(..Self::MAX).unwrap_or(bytes);
        Self { bytes: kept.into(), truncated: kept.len() < bytes.len() }
    }

    /// The bytes kept.
    pub fn as_bytes(&self) -> &[u8] {
        &self.bytes
    }

    /// Whether the value was longer than the bytes kept.
    pub fn is_truncated(&self) -> bool {
        self.truncated
    }
}

impl std::fmt::Display for Offending {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "\"{}{}\"", self.bytes.escape_ascii(), if self.truncated { "…" } else { "" })
    }
}

impl std::fmt::Debug for Offending {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        std::fmt::Display::fmt(self, f)
    }
}

/// Malformed VCF text values, each with the offending bytes.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum TextValueError {
    #[error("{value} is not an integer (an optional sign and decimal digits)")]
    InvalidInteger { value: Offending },

    #[error("{value} is out of the 32-bit integer range")]
    IntegerOutOfRange { value: Offending },

    #[error("{value} is not a floating-point number")]
    InvalidFloat { value: Offending },

    #[error("string value is not UTF-8")]
    Utf8(#[from] Utf8Error),

    #[error("{value} is not a genotype (alleles as digits or `.`, separated by `/` or `|`)")]
    InvalidGenotype { value: Offending },

    #[error("{value} has a genotype allele index above 65535")]
    GenotypeAlleleOutOfRange { value: Offending },
}

impl TextValueError {
    pub(crate) fn invalid_integer(value: &[u8]) -> Self {
        Self::InvalidInteger { value: Offending::new(value) }
    }

    /// The same error naming `value` instead (a whole genotype, not one allele).
    fn naming(self, value: &[u8]) -> Self {
        let value = Offending::new(value);
        match self {
            Self::InvalidGenotype { .. } => Self::InvalidGenotype { value },
            Self::GenotypeAlleleOutOfRange { .. } => Self::GenotypeAlleleOutOfRange { value },
            e => e,
        }
    }
}

/// A number VCF text holds, `.` being missing.
pub(crate) trait TextNumber: Copy {
    fn parse_text(token: &[u8]) -> Result<Option<Self>, TextValueError>;
}

impl TextNumber for i32 {
    fn parse_text(token: &[u8]) -> Result<Option<Self>, TextValueError> {
        parse_i32(token)
    }
}

impl TextNumber for f32 {
    fn parse_text(token: &[u8]) -> Result<Option<Self>, TextValueError> {
        parse_f32(token)
    }
}

// r[impl vcf_values.text_numbers+2]
/// An optional sign and decimal digits, nothing else; `.` is missing, and so
/// is a value in BCF's reserved band, as htslib stores it.
pub(crate) fn parse_i32(token: &[u8]) -> Result<Option<i32>, TextValueError> {
    if token == b"." {
        return Ok(None);
    }
    // Up to nine digits cannot overflow, which is nearly every integer a
    // file holds: read without the UTF-8 check and the overflow checks.
    let (negative, digits) = match token.split_first() {
        Some((&b'-', digits)) => (true, digits),
        Some((&b'+', digits)) => (false, digits),
        _ => (false, token),
    };
    if (1..=9).contains(&digits.len()) && digits.iter().all(u8::is_ascii_digit) {
        let magnitude = digits
            .iter()
            .fold(0i32, |n, &d| n.wrapping_mul(10).wrapping_add(i32::from(d.wrapping_sub(b'0'))));
        return Ok(Some(if negative { magnitude.wrapping_neg() } else { magnitude }));
    }
    // `i32::from_str` is exactly this grammar: `[+-]?[0-9]+`, no whitespace.
    let s = std::str::from_utf8(token).map_err(|_| TextValueError::invalid_integer(token))?;
    let value = |v| reserved_int(v).is_none().then_some(v);
    s.parse::<i32>().map(value).map_err(|e| match e.kind() {
        IntErrorKind::PosOverflow | IntErrorKind::NegOverflow => {
            TextValueError::IntegerOutOfRange { value: Offending::new(token) }
        }
        _ => TextValueError::invalid_integer(token),
    })
}

// r[impl vcf_values.text_numbers+2]
/// A float as `f32::from_str` reads it (correctly rounded), which also takes
/// VCF's `Inf`, `Infinity` and `NaN` in any case with an optional sign; `.`
/// is missing.
pub(crate) fn parse_f32(token: &[u8]) -> Result<Option<f32>, TextValueError> {
    if token == b"." {
        return Ok(None);
    }
    let invalid = || TextValueError::InvalidFloat { value: Offending::new(token) };
    let s = std::str::from_utf8(token).map_err(|_| invalid())?;
    s.parse().map(Some).map_err(|_| invalid())
}

// r[impl vcf_values.text_strings]
/// A string value as stored: UTF-8 checked, percent-encoding left alone (as
/// htslib does, so VCF and BCF reads agree).
pub(crate) fn text_str(bytes: &[u8]) -> Result<&str, TextValueError> {
    Ok(std::str::from_utf8(bytes)?)
}

/// The token before the first `,` of `rest`, and what follows that comma.
#[inline]
fn split_comma(rest: &[u8]) -> (&[u8], Option<&[u8]>) {
    match find_byte(rest, b',') {
        Some(i) => (rest.get(..i).unwrap_or_default(), rest.get(i.saturating_add(1)..)),
        None => (rest, None),
    }
}

// r[impl vcf_values.text_numbers+2]
/// Parse every element of the `,`-separated `value` (`""` is one empty,
/// invalid element) and hand each to `each`, `.` as `None`; whether one
/// other than `.` reads as missing (an integer in BCF's reserved band).
#[inline]
pub(crate) fn parse_numbers<T: TextNumber>(
    value: &[u8],
    mut each: impl FnMut(Option<T>),
) -> Result<bool, TextValueError> {
    let mut reserved = false;
    let mut rest = Some(value);
    while let Some(r) = rest {
        let (token, tail) = split_comma(r);
        let element = T::parse_text(token)?;
        reserved |= element.is_none() && token != b".";
        each(element);
        rest = tail;
    }
    Ok(reserved)
}

/// A `,`-separated number vector, missing elements (`.`) as `None`. Built
/// from text [`TextVec::parse`] checked; an element it would reject reads as
/// missing.
#[derive(Debug, Clone)]
pub(crate) struct TextVec<'a, T> {
    /// The elements not yet yielded; `None` once all are.
    rest: Option<&'a [u8]>,
    len: usize,
    _t: PhantomData<T>,
}

impl<'a, T: TextNumber> TextVec<'a, T> {
    /// No elements: an INFO key written without a value.
    pub(crate) fn empty() -> Self {
        Self { rest: None, len: 0, _t: PhantomData }
    }

    /// `value` with every element checked (`""` is one empty, invalid
    /// element), and whether one other than `.` reads as missing (an
    /// integer in BCF's reserved band).
    pub(crate) fn parse(value: &'a [u8]) -> Result<(Self, bool), TextValueError> {
        let mut len = 0usize;
        let reserved = parse_numbers::<T>(value, |_| len = len.saturating_add(1))?;
        Ok((Self { rest: Some(value), len, _t: PhantomData }, reserved))
    }

    /// The elements of `value`, one more than its commas.
    #[inline]
    pub(crate) fn new(value: &'a [u8]) -> Self {
        let commas = value.iter().filter(|&&b| b == b',').count();
        Self { rest: Some(value), len: commas.saturating_add(1), _t: PhantomData }
    }

    /// Element `i` of those not yet yielded; `None` past the end.
    #[expect(
        clippy::option_option,
        reason = "in range, then the element as the iterator yields it"
    )]
    pub(crate) fn get(&self, i: usize) -> Option<Option<T>> {
        self.clone().nth(i)
    }
}

impl<T: TextNumber> Iterator for TextVec<'_, T> {
    type Item = Option<T>;

    #[inline]
    fn next(&mut self) -> Option<Option<T>> {
        let (token, tail) = split_comma(self.rest?);
        self.rest = tail;
        self.len = self.len.saturating_sub(1);
        Some(T::parse_text(token).ok().flatten())
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        (self.len, Some(self.len))
    }
}

impl<T: TextNumber> ExactSizeIterator for TextVec<'_, T> {}

/// The allele before the first `/` or `|` of `rest`, whether that separator
/// is `|`, and what follows it. Genotypes are a few bytes, so this is scalar.
#[inline]
fn split_allele(rest: &[u8]) -> (&[u8], Option<(bool, &[u8])>) {
    match rest.iter().position(|&b| b == b'/' || b == b'|') {
        Some(i) => (
            rest.get(..i).unwrap_or_default(),
            rest.get(i..).and_then(|sep| Some((*sep.first()? == b'|', sep.get(1..)?))),
        ),
        None => (rest, None),
    }
}

/// One allele: decimal digits, or `.` for missing.
#[inline]
fn parse_allele(token: &[u8]) -> Result<Option<u16>, TextValueError> {
    if token == b"." {
        return Ok(None);
    }
    let invalid = || TextValueError::InvalidGenotype { value: Offending::new(token) };
    if token.is_empty() || !token.iter().all(u8::is_ascii_digit) {
        return Err(invalid());
    }
    token
        .iter()
        .try_fold(0u16, |n, &d| n.checked_mul(10)?.checked_add(u16::from(d.wrapping_sub(b'0'))))
        .map(Some)
        .ok_or_else(|| TextValueError::GenotypeAlleleOutOfRange { value: Offending::new(token) })
}

/// A genotype's alleles after any leading phase indicator, and that
/// indicator's phase.
fn split_prefix(gt: &[u8]) -> (Option<bool>, &[u8]) {
    match gt.split_first() {
        Some((&b'|', body)) => (Some(true), body),
        Some((&b'/', body)) => (Some(false), body),
        _ => (None, gt),
    }
}

// r[impl vcf_values.gt+2]
/// A text GT (`0/1`, `0|1`, `.`, `./.`, `1`, `0/1|2`, VCF 4.4's `|0|1`),
/// allele by allele. Built from text [`TextGt::check`] passed; an allele it
/// would reject reads as missing.
#[derive(Debug, Clone)]
pub(crate) struct TextGt<'a> {
    /// The alleles not yet yielded; `None` once all are.
    rest: Option<&'a [u8]>,
    len: usize,
    /// The phase of the next allele.
    phased: bool,
}

impl<'a> TextGt<'a> {
    /// How many alleles `gt` has, and whether each is digits up to 65535
    /// or `.`: the first that is not, in one walk that still counts them
    /// all (a ploidy over the limit is the error a caller reports first).
    pub(crate) fn check(gt: &[u8]) -> (usize, Result<(), TextValueError>) {
        let mut ploidy = 0usize;
        let mut alleles = Ok(());
        let mut rest = Some(split_prefix(gt).1);
        while let Some(r) = rest {
            let (token, sep) = split_allele(r);
            if alleles.is_ok() {
                alleles = parse_allele(token).map(drop).map_err(|e| e.naming(gt));
            }
            ploidy = ploidy.saturating_add(1);
            rest = sep.map(|(_, tail)| tail);
        }
        (ploidy, alleles)
    }

    // r[impl vcf_record.gt_first_phase+3]
    /// `gt` with its first allele's phase settled: with
    /// `first_phase_is_read` (VCF 4.4 and later) a leading `|` or `/` gives
    /// it; without one, htslib's rule infers it — a haploid allele is phased
    /// unless it is `.`, a longer genotype is phased iff every separator is
    /// `|` — so text and htslib-written BCF agree. Before 4.4 it is unphased.
    #[inline]
    pub(crate) fn new(gt: &'a [u8], first_phase_is_read: bool) -> Self {
        let (prefix, body) = split_prefix(gt);
        let mut len = 0usize;
        let mut all_phased = true;
        let mut first_missing = false;
        let mut rest = Some(body);
        while let Some(r) = rest {
            let (token, sep) = split_allele(r);
            if len == 0 {
                first_missing = token == b".";
            }
            len = len.saturating_add(1);
            rest = sep.map(|(phased, tail)| {
                all_phased &= phased;
                tail
            });
        }
        let phased = first_phase_is_read
            && prefix.unwrap_or(if len == 1 { !first_missing } else { all_phased });
        Self { rest: Some(body), len, phased }
    }
}

impl Iterator for TextGt<'_> {
    type Item = GtAllele;

    #[inline]
    fn next(&mut self) -> Option<GtAllele> {
        let (token, sep) = split_allele(self.rest?);
        let phased = self.phased;
        (self.phased, self.rest) = sep.map_or((false, None), |(p, tail)| (p, Some(tail)));
        self.len = self.len.saturating_sub(1);
        Some(GtAllele { allele: parse_allele(token).ok().flatten(), phased })
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        (self.len, Some(self.len))
    }
}

impl ExactSizeIterator for TextGt<'_> {}

#[cfg(test)]
mod tests {
    use super::*;
    use hegel::prelude::*;

    // r[verify vcf_values.gt+2]
    /// An allele reads as std parses its digits: leading zeros, `u16`'s
    /// bound and anything not a digit included.
    #[hegel::test]
    fn alleles_read_as_std_parses_them(tc: TestCase) {
        let token = if tc.draw(gs::booleans()) {
            tc.draw(gs::integers::<u32>().max_value(70_000)).to_string().into_bytes()
        } else {
            tc.draw(gs::vecs(gs::sampled_from(b"0123456789.+-x ".to_vec())).max_size(7))
        };
        let expected = match std::str::from_utf8(&token) {
            _ if token == b"." => Some(Ok(None)),
            Ok(s) if !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit()) => {
                Some(s.parse::<u16>().map(Some).map_err(drop))
            }
            _ => None,
        };
        match (parse_allele(&token), expected) {
            (Ok(v), Some(Ok(e))) => assert_eq!(v, e),
            (Err(TextValueError::GenotypeAlleleOutOfRange { .. }), Some(Err(()))) => {}
            (Err(TextValueError::InvalidGenotype { .. }), None) => {}
            (got, expected) => panic!("{token:?}: {got:?} vs {expected:?}"),
        }
    }

    // r[verify vcf_values.text_numbers+2]
    /// Any `i32` std prints, with an optional `+` and leading zeros, reads
    /// back; one in BCF's reserved band reads as missing.
    #[hegel::test]
    fn integers_read_back_as_printed(tc: TestCase) {
        let v = tc.draw(hegel::one_of!(
            gs::integers::<i32>(),
            gs::integers::<i32>().max_value(i32::MIN + 9)
        ));
        let zeros = "0".repeat(tc.draw(gs::integers::<usize>().max_value(3)));
        let plus = if v >= 0 && tc.draw(gs::booleans()) { "+" } else { "" };
        let digits = v.unsigned_abs().to_string();
        let sign = if v < 0 { "-" } else { plus };
        let text = format!("{sign}{zeros}{digits}");
        let expected = (v >= i32::MIN + 8).then_some(v);
        assert_eq!(parse_i32(text.as_bytes()).unwrap(), expected, "{text}");
    }

    // r[verify vcf_values.text_numbers+2]
    /// Any token reads as `i32::from_str` reads it, whichever way
    /// `parse_i32` takes for its length: the value (missing in BCF's
    /// reserved band), out of range, or not an integer.
    #[hegel::test]
    fn integers_read_as_std_parses_them(tc: TestCase) {
        let token = tc.draw(gs::vecs(gs::sampled_from(b"0123456789+-. x".to_vec())).max_size(12));
        tc.assume(token != b".");
        let std = std::str::from_utf8(&token).unwrap().parse::<i32>();
        match (parse_i32(&token), std) {
            (Ok(v), Ok(e)) => assert_eq!(v, reserved_int(e).is_none().then_some(e)),
            (Err(TextValueError::IntegerOutOfRange { .. }), Err(e)) => {
                assert!(matches!(e.kind(), IntErrorKind::PosOverflow | IntErrorKind::NegOverflow))
            }
            (Err(TextValueError::InvalidInteger { .. }), Err(e)) => {
                assert!(!matches!(e.kind(), IntErrorKind::PosOverflow | IntErrorKind::NegOverflow))
            }
            (got, std) => panic!("{}: {got:?} vs {std:?}", token.escape_ascii()),
        }
    }

    // r[verify vcf_values.text_numbers+2]
    /// Any `f32` std prints, plainly or in exponent form, reads back bit for
    /// bit (NaN as some NaN: the text has no payload).
    #[hegel::test]
    fn floats_read_back_as_printed(tc: TestCase) {
        let v = f32::from_bits(tc.draw(gs::integers::<u32>()));
        let text = if tc.draw(gs::booleans()) { format!("{v}") } else { format!("{v:e}") };
        let got = parse_f32(text.as_bytes()).unwrap().unwrap();
        if v.is_nan() {
            assert!(got.is_nan(), "{text}");
        } else {
            assert_eq!(got.to_bits(), v.to_bits(), "{text}");
        }
    }

    // r[verify vcf_values.text_numbers+2]
    #[test]
    fn integers_are_strict() {
        assert_eq!(parse_i32(b".").unwrap(), None);
        assert_eq!(parse_i32(b"-0").unwrap(), Some(0));
        // BCF's reserved band reads as missing, as htslib stores it.
        assert_eq!(parse_i32(b"-2147483648").unwrap(), None);
        assert_eq!(parse_i32(b"-2147483641").unwrap(), None);
        assert_eq!(parse_i32(b"-2147483640").unwrap(), Some(i32::MIN + 8));
        for bad in
            [&b""[..], b"-", b"+", b" 1", b"1 ", b"1.0", b"1e3", b"0x1", b"..", b"\xff", b"1,2"]
        {
            assert!(
                matches!(parse_i32(bad), Err(TextValueError::InvalidInteger { .. })),
                "{bad:?}"
            );
        }
        for big in [&b"2147483648"[..], b"-2147483649", b"99999999999999999999"] {
            assert!(
                matches!(parse_i32(big), Err(TextValueError::IntegerOutOfRange { .. })),
                "{big:?}"
            );
        }
    }

    // r[verify vcf_values.text_numbers+2]
    #[test]
    fn floats_take_the_vcf_special_forms_in_any_case() {
        for (text, expected) in [
            (&b"Inf"[..], f32::INFINITY),
            (b"-inf", f32::NEG_INFINITY),
            (b"+INFINITY", f32::INFINITY),
            (b"-Infinity", f32::NEG_INFINITY),
            (b"1e3", 1000.0),
            (b".5", 0.5),
            (b"5.", 5.0),
            (b"1e100", f32::INFINITY),
        ] {
            assert_eq!(parse_f32(text).unwrap(), Some(expected), "{text:?}");
        }
        for nan in [&b"NaN"[..], b"nan", b"-NAN", b"+nan"] {
            assert!(parse_f32(nan).unwrap().unwrap().is_nan(), "{nan:?}");
        }
        assert_eq!(parse_f32(b".").unwrap(), None);
        for bad in [&b""[..], b"-", b" 1", b"inff", b"0x1p3", b"1,0", b"..", b"\xff"] {
            assert!(matches!(parse_f32(bad), Err(TextValueError::InvalidFloat { .. })), "{bad:?}");
        }
    }

    // r[verify vcf_values.text_strings]
    #[test]
    fn strings_are_returned_as_stored() {
        assert_eq!(text_str(b"a%3Ab%2C").unwrap(), "a%3Ab%2C");
        assert_eq!(text_str("Ünïcode".as_bytes()).unwrap(), "Ünïcode");
        assert!(matches!(text_str(b"\xC3\x28"), Err(TextValueError::Utf8(_))));
    }

    fn join(values: &[Option<String>]) -> String {
        let tokens: Vec<&str> = values.iter().map(|v| v.as_deref().unwrap_or(".")).collect();
        tokens.join(",")
    }

    // r[verify vcf_values.text_numbers+2]
    #[hegel::test]
    fn int_vectors_read_back_as_joined(tc: TestCase) {
        let values =
            tc.draw(gs::vecs(gs::optional(gs::integers::<i32>())).min_size(1).max_size(40));
        let text = join(&values.iter().map(|v| v.map(|v| v.to_string())).collect::<Vec<_>>());
        let (v, reserved) = TextVec::<i32>::parse(text.as_bytes()).unwrap();
        assert_eq!(TextVec::<i32>::new(text.as_bytes()).len(), v.len());
        // BCF's reserved band reads as missing.
        let read: Vec<_> = values.iter().map(|v| v.filter(|&v| v >= i32::MIN + 8)).collect();
        assert_eq!(reserved, read != values);
        assert_eq!(v.len(), values.len());
        for (i, &expected) in read.iter().enumerate() {
            assert_eq!(v.get(i), Some(expected), "element {i}");
        }
        assert_eq!(v.get(values.len()), None);
        assert_eq!(v.collect::<Vec<_>>(), read);
    }

    #[test]
    fn a_bad_element_anywhere_fails_the_vector() {
        assert!(matches!(
            TextVec::<i32>::parse(b"1,2,x"),
            Err(TextValueError::InvalidInteger { .. })
        ));
        assert!(matches!(
            TextVec::<i32>::parse(b"1,,2"),
            Err(TextValueError::InvalidInteger { .. })
        ));
        assert!(matches!(TextVec::<i32>::parse(b""), Err(TextValueError::InvalidInteger { .. })));
        assert!(matches!(TextVec::<i32>::parse(b"1,"), Err(TextValueError::InvalidInteger { .. })));
        assert!(matches!(
            TextVec::<f32>::parse(b"0.5,abc"),
            Err(TextValueError::InvalidFloat { .. })
        ));
        let (v, reserved) = TextVec::<f32>::parse(b".,0.5,Inf").unwrap();
        assert!(!reserved);
        assert_eq!(v.collect::<Vec<_>>(), [None, Some(0.5), Some(f32::INFINITY)]);
    }

    // r[verify vcf_values.gt+2]
    #[test]
    fn malformed_text_genotypes_are_typed_errors() {
        for bad in
            ["", "/", "|", "0/", "0//1", "/|0", "a", "-1", "+1", "0/1 ", "0\\1", "0,1", "0:1"]
        {
            assert!(
                matches!(
                    TextGt::check(bad.as_bytes()).1,
                    Err(TextValueError::InvalidGenotype { .. })
                ),
                "{bad:?}"
            );
        }
        assert!(matches!(
            TextGt::check(b"0/65536").1,
            Err(TextValueError::GenotypeAlleleOutOfRange { .. })
        ));
        assert_eq!(
            TextGt::check(b"0/x1").1.unwrap_err().to_string(),
            "\"0/x1\" is not a genotype (alleles as digits or `.`, separated by `/` or `|`)"
        );
        let long = vec![b'\xff'; 100];
        let e = parse_f32(&long).unwrap_err();
        let TextValueError::InvalidFloat { value } = &e else { panic!("{e:?}") };
        assert_eq!((value.as_bytes().len(), value.is_truncated()), (Offending::MAX, true));
        assert!(e.to_string().starts_with("\"\\xff"), "{e}");
        assert_eq!(TextGt::check(b"65535|00"), (2, Ok(())));
        let gt: Vec<_> = TextGt::new(b"65535|00", true).map(|a| a.allele).collect();
        assert_eq!(gt, [Some(65535), Some(0)]);
    }
}
