use std::collections::HashSet;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::ops::{Bound, RangeBounds};
use std::path::Path;

use anyhow::{Context, Result};
use flate2::read::MultiGzDecoder;
use noodles::core::Region;
use noodles::vcf;
use noodles::vcf::variant::record::samples::Sample as _;
use noodles::vcf::variant::record::samples::keys::key;
use noodles::vcf::variant::record::samples::series::Value;
use noodles::vcf::variant::record::samples::series::value::genotype::Phasing;
use noodles::vcf::variant::record::{AlternateBases as _, Filters as _};

use crate::bed::BedRegions;
use crate::fasta::is_gzip_path;

/// Optional CLI region filter parsed via `noodles::core::Region` (`chr:start-end` or `chr`).
#[derive(Clone, Debug)]
pub struct RegionFilter {
    pub chrom: String,
    pub start: usize, // 0-based inclusive
    pub end: usize,   // 0-based exclusive
}

impl RegionFilter {
    pub fn parse(spec: &str) -> Result<Self> {
        let region: Region = spec
            .parse()
            .with_context(|| format!("invalid region '{spec}' (expected chr or chr:start-end)"))?;
        let chrom = String::from_utf8_lossy(region.name()).into_owned();
        let interval = region.interval();
        let start = match interval.start_bound() {
            Bound::Included(p) => usize::from(*p) - 1,
            Bound::Excluded(p) => usize::from(*p),
            Bound::Unbounded => 0,
        };
        let end = match interval.end_bound() {
            Bound::Included(p) => usize::from(*p),
            Bound::Excluded(p) => usize::from(*p).saturating_sub(1),
            Bound::Unbounded => usize::MAX,
        };
        Ok(Self { chrom, start, end })
    }

    pub fn overlaps(&self, chrom: &str, start: usize, end: usize) -> bool {
        chrom == self.chrom && end > self.start && start < self.end
    }
}

/// High-level variant type matching GA4GH / `hap.py` `BVT`.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub enum VariantType {
    Snp,
    Indel,
}

impl VariantType {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Snp => "SNP",
            Self::Indel => "INDEL",
        }
    }
}

/// Location / zygosity class matching `hap.py` `BLT`.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub enum LocationType {
    Het,
    HomAlt,
    HetAlt,
    HomRef,
}

impl LocationType {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Het => "het",
            Self::HomAlt => "homalt",
            Self::HetAlt => "hetalt",
            Self::HomRef => "homref",
        }
    }
}

/// Variant subtype matching `hap.py` `BI` / `Subtype` categories.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub enum VariantSubtype {
    Ti,
    Tv,
    I1_5,
    I6_15,
    I16Plus,
    D1_5,
    D6_15,
    D16Plus,
    C1_5,
    C6_15,
    C16Plus,
    Other,
}

impl VariantSubtype {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Ti => "ti",
            Self::Tv => "tv",
            Self::I1_5 => "I1_5",
            Self::I6_15 => "I6_15",
            Self::I16Plus => "I16_PLUS",
            Self::D1_5 => "D1_5",
            Self::D6_15 => "D6_15",
            Self::D16Plus => "D16_PLUS",
            Self::C1_5 => "C1_5",
            Self::C6_15 => "C6_15",
            Self::C16Plus => "C16_PLUS",
            Self::Other => ".",
        }
    }
}

/// A parsed variant record from either the truth or query VCF.
#[derive(Clone, Debug)]
pub struct Variant {
    pub id: usize,
    pub chrom: String,
    pub start: usize, // 0-based
    pub end: usize,   // 0-based exclusive (`start + reference.len()`)
    pub reference: Vec<u8>,
    pub alternates: Vec<Vec<u8>>,
    pub gt: [usize; 2],
    pub phased: bool,
    pub is_pass: bool,
    pub filter: String,
    pub qual: Option<f64>,
}

impl Variant {
    pub fn alternate_text(&self) -> String {
        self.alternates
            .iter()
            .map(|allele| String::from_utf8_lossy(allele))
            .collect::<Vec<_>>()
            .join(",")
    }

    pub fn genotype_text(&self) -> String {
        let separator = if self.phased { "|" } else { "/" };
        format!("{}{}{}", self.gt[0], separator, self.gt[1])
    }

    /// Unique called non-reference, non-spanning-deletion alternate allele slices.
    pub fn selected_alternates(&self) -> Vec<&[u8]> {
        let mut selected = Vec::with_capacity(2);
        for &allele_idx in &self.gt {
            if allele_idx == 0 {
                continue;
            }
            if let Some(allele) = self.alternates.get(allele_idx - 1)
                && allele.as_slice() != b"*"
                && !allele.starts_with(b"<")
                && !selected.contains(&allele.as_slice())
            {
                selected.push(allele.as_slice());
            }
        }
        selected
    }

    /// Equal-length substitutions (SNPs and MNVs) map to `SNP`; all length-changing
    /// alleles map to `INDEL`, matching GA4GH / `hap.py`.
    pub fn variant_type(&self) -> VariantType {
        let selected = self.selected_alternates();
        if !self.reference.is_empty()
            && !selected.is_empty()
            && selected.iter().all(|a| a.len() == self.reference.len())
        {
            VariantType::Snp
        } else {
            VariantType::Indel
        }
    }

    pub fn location_type(&self) -> LocationType {
        match self.gt {
            [0, 0] => LocationType::HomRef,
            [a, b] if a == b => LocationType::HomAlt,
            [0, _] | [_, 0] => LocationType::Het,
            _ => LocationType::HetAlt,
        }
    }

    pub fn subtype(&self) -> VariantSubtype {
        let selected = self.selected_alternates();
        if selected.is_empty() {
            return VariantSubtype::Other;
        }
        if self.variant_type() == VariantType::Snp {
            let ref_b = self.reference[0].to_ascii_uppercase();
            let mut iter = selected.iter().map(|a| classify_titv(ref_b, a[0]));
            let first = iter.next().unwrap_or(VariantSubtype::Other);
            return if iter.all(|c| c == first) {
                first
            } else {
                VariantSubtype::Other
            };
        }

        let mut kind: Option<u8> = None;
        let mut max_len = 0usize;
        for alt in selected {
            let (trim_ref_len, trim_alt_len) = trimmed_lengths(&self.reference, alt);
            let (allele_kind, allele_len) = if trim_ref_len == 0 && trim_alt_len > 0 {
                (b'I', trim_alt_len)
            } else if trim_alt_len == 0 && trim_ref_len > 0 {
                (b'D', trim_ref_len)
            } else {
                (b'C', trim_ref_len.max(trim_alt_len))
            };
            max_len = max_len.max(allele_len);
            kind = match kind {
                None => Some(allele_kind),
                Some(prev) if prev == allele_kind => Some(prev),
                Some(_) => Some(b'C'),
            };
        }
        match (kind.unwrap_or(b'C'), max_len) {
            (b'I', 1..=5) => VariantSubtype::I1_5,
            (b'I', 6..=15) => VariantSubtype::I6_15,
            (b'I', _) => VariantSubtype::I16Plus,
            (b'D', 1..=5) => VariantSubtype::D1_5,
            (b'D', 6..=15) => VariantSubtype::D6_15,
            (b'D', _) => VariantSubtype::D16Plus,
            (_, 1..=5) => VariantSubtype::C1_5,
            (_, 6..=15) => VariantSubtype::C6_15,
            (_, _) => VariantSubtype::C16Plus,
        }
    }

    /// Trimmed reference span `(trim_start, trim_end, is_pure_insertion)` matching
    /// `hap.py`'s `QuantifyRegions::annotate` for `CONF` and stratification BED checks.
    pub fn region_span(&self) -> (usize, usize, bool) {
        let mut min_start = usize::MAX;
        let mut max_end = 0usize;
        let mut has_any = false;
        let mut is_pure_insertion = !self.alternates.is_empty();

        for &allele_idx in &self.gt {
            if allele_idx == 0 {
                continue;
            }
            let Some(alt) = self.alternates.get(allele_idx - 1) else {
                continue;
            };
            if alt.as_slice() == b"*" || alt.starts_with(b"<") {
                continue;
            }
            has_any = true;
            let (s, e) = trimmed_span(self.start, &self.reference, alt);
            if e > s {
                min_start = min_start.min(s);
                max_end = max_end.max(e);
                is_pure_insertion = false;
            } else {
                min_start = min_start.min(s);
                max_end = max_end.max(s);
            }
        }

        if !has_any {
            (self.start, self.end, false)
        } else {
            (min_start, max_end, is_pure_insertion)
        }
    }
}

fn classify_titv(ref_base: u8, alt_base: u8) -> VariantSubtype {
    match (ref_base.to_ascii_uppercase(), alt_base.to_ascii_uppercase()) {
        (b'A', b'G') | (b'G', b'A') | (b'C', b'T') | (b'T', b'C') => VariantSubtype::Ti,
        (b'A' | b'C' | b'G' | b'T', b'A' | b'C' | b'G' | b'T') => VariantSubtype::Tv,
        _ => VariantSubtype::Other,
    }
}

fn trimmed_lengths(reference: &[u8], alternate: &[u8]) -> (usize, usize) {
    let mut r_end = reference.len();
    let mut a_end = alternate.len();
    while r_end > 0 && a_end > 0 && reference[r_end - 1] == alternate[a_end - 1] {
        r_end -= 1;
        a_end -= 1;
    }
    let mut start = 0usize;
    while start < r_end && start < a_end && reference[start] == alternate[start] {
        start += 1;
    }
    (r_end - start, a_end - start)
}

fn trimmed_span(pos: usize, reference: &[u8], alternate: &[u8]) -> (usize, usize) {
    let mut r_end = reference.len();
    let mut a_end = alternate.len();
    while r_end > 0 && a_end > 0 && reference[r_end - 1] == alternate[a_end - 1] {
        r_end -= 1;
        a_end -= 1;
    }
    let mut start = 0usize;
    while start < r_end && start < a_end && reference[start] == alternate[start] {
        start += 1;
    }
    (pos + start, pos + r_end)
}

#[derive(Clone, Debug, Default)]
pub struct VcfLoadOptions<'a> {
    pub regions: Option<&'a [RegionFilter]>,
    pub target_bed: Option<&'a BedRegions>,
    pub sample_name: Option<&'a str>,
    pub sample_index: usize,
    pub pass_only: bool,
    /// When true (used with `--squash-ploidy`), sites-only VCFs or somatic VCFs
    /// lacking a `GT` FORMAT field (e.g. Strelka2) or carrying `./.` are
    /// synthesized as carrier calls from their ALT allele(s), while explicit
    /// `0/0` hom-ref calls are still excluded.
    pub allow_missing_gt: bool,
}

enum GenotypeStatus {
    Called([usize; 2], bool),
    HomRef,
    Missing,
}

fn extract_genotype(
    record: &vcf::Record,
    header: &vcf::Header,
    sample_idx: usize,
) -> GenotypeStatus {
    let Some(sample) = record.samples().get_index(sample_idx) else {
        return GenotypeStatus::Missing;
    };
    let Some(Ok(Some(value))) = sample.get(header, key::GENOTYPE) else {
        return GenotypeStatus::Missing;
    };
    let Value::Genotype(gt) = value else {
        return GenotypeStatus::Missing;
    };

    let mut alleles: Vec<(Option<usize>, Phasing)> = Vec::with_capacity(2);
    for entry in gt.iter() {
        let Ok(a) = entry else {
            return GenotypeStatus::Missing;
        };
        alleles.push(a);
    }

    match alleles.as_slice() {
        // Haploid call (e.g. "1" on chrX/chrY) -> homozygous [a, a]
        [(Some(a), _)] => {
            if *a == 0 {
                GenotypeStatus::HomRef
            } else {
                GenotypeStatus::Called([*a, *a], false)
            }
        }
        [(None, _)] => GenotypeStatus::Missing,
        // Diploid / polyploid call (including half-calls like "./1" or "1/.")
        [(first, _), (second, second_phasing), ..] => {
            if first.is_none() && second.is_none() {
                return GenotypeStatus::Missing;
            }
            let a = first.unwrap_or(0);
            let b = second.unwrap_or(0);
            if a == 0 && b == 0 {
                GenotypeStatus::HomRef
            } else {
                let phased = matches!(second_phasing, Phasing::Phased);
                GenotypeStatus::Called([a, b], phased)
            }
        }
        _ => GenotypeStatus::Missing,
    }
}

fn extract_sample_filter(
    record: &vcf::Record,
    header: &vcf::Header,
    sample_idx: usize,
) -> Option<String> {
    let sample = record.samples().get_index(sample_idx)?;
    let value = sample.get(header, key::FILTER)?.ok()??;
    match value {
        Value::String(s) => {
            let trimmed = s.trim();
            if trimmed.is_empty() || trimmed == "." || trimmed == "PASS" {
                None
            } else {
                Some(trimmed.to_owned())
            }
        }
        _ => None,
    }
}

/// Read and deduplicate VCF header lines so real-world VCFs containing
/// duplicate `##FORMAT` / `##INFO` / `##FILTER` / `##contig` definitions still
/// parse cleanly with `noodles::vcf::Header`.
fn read_lenient_vcf_header<R: BufRead>(reader: &mut R, path: &Path) -> Result<vcf::Header> {
    let mut header_text = String::new();
    let mut seen_meta: HashSet<(String, String)> = HashSet::new();
    let mut line = String::new();

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .with_context(|| format!("reading VCF header from {}", path.display()))?;
        if n == 0 {
            break;
        }
        if let Some(rest) = line.strip_prefix("##") {
            if let Some((kind, body)) = rest.split_once("=<")
                && let Some(id_start) = body.find("ID=")
            {
                let after_id = &body[id_start + 3..];
                let id_end = after_id
                    .find([',', '>'])
                    .unwrap_or(after_id.len());
                let id = after_id[..id_end].trim();
                if !seen_meta.insert((kind.to_owned(), id.to_owned())) {
                    continue;
                }
            }
            header_text.push_str(&line);
        } else if line.starts_with("#CHROM") {
            header_text.push_str(&line);
            break;
        } else {
            header_text.push_str(&line);
        }
    }

    header_text
        .parse::<vcf::Header>()
        .with_context(|| format!("parsing VCF header from {}", path.display()))
}

/// Load variants from a `.vcf`, `.vcf.gz`, or `.vcf.bgz` file using `noodles::vcf`.
pub fn load_variants(path: &Path, opts: &VcfLoadOptions<'_>) -> Result<Vec<Variant>> {
    let file = File::open(path).with_context(|| format!("opening VCF {}", path.display()))?;
    let reader: Box<dyn Read> = if is_gzip_path(path) {
        Box::new(MultiGzDecoder::new(file))
    } else {
        Box::new(file)
    };
    let mut buf = BufReader::with_capacity(512 * 1024, reader);
    let header = read_lenient_vcf_header(&mut buf, path)?;
    let mut vcf_reader = vcf::io::Reader::new(buf);

    let sample_idx = if let Some(wanted) = opts.sample_name {
        header
            .sample_names()
            .get_index_of(wanted)
            .with_context(|| {
                format!(
                    "sample '{wanted}' not found in {} (available: {:?})",
                    path.display(),
                    header.sample_names().iter().collect::<Vec<_>>()
                )
            })?
    } else {
        opts.sample_index
    };

    let mut variants = Vec::new();
    let mut record = vcf::Record::default();

    while vcf_reader
        .read_record(&mut record)
        .with_context(|| format!("reading VCF record from {}", path.display()))?
        != 0
    {
        let filters = record.filters();
        let record_is_pass = filters.is_empty()
            || filters
                .is_pass(&header)
                .with_context(|| format!("parsing FILTER in {}", path.display()))?;
        let sample_ft = extract_sample_filter(&record, &header, sample_idx);
        let is_pass = record_is_pass && sample_ft.is_none();
        if opts.pass_only && !is_pass {
            continue;
        }

        let chrom = record.reference_sequence_name();
        if let Some(regions) = opts.regions
            && !regions.iter().any(|r| r.chrom == chrom)
        {
            continue;
        }

        let Some(pos_res) = record.variant_start() else {
            continue;
        };
        let position = usize::from(
            pos_res.with_context(|| format!("invalid POS in {}", path.display()))?,
        );
        let start = position - 1;
        let ref_str = record.reference_bases();
        let end = start + ref_str.len();

        if let Some(regions) = opts.regions
            && !regions.iter().any(|r| r.overlaps(chrom, start, end))
        {
            continue;
        }
        if let Some(target_bed) = opts.target_bed
            && !target_bed.overlaps(chrom, start, end)
        {
            continue;
        }

        let mut alternates = Vec::new();
        for alt_res in record.alternate_bases().iter() {
            if let Some(alt) =
                alt_res.with_context(|| format!("invalid ALT in {}", path.display()))?
            {
                alternates.push(alt.as_bytes().to_ascii_uppercase());
            }
        }
        if alternates.is_empty() {
            continue;
        }

        let (gt, phased) = match extract_genotype(&record, &header, sample_idx) {
            GenotypeStatus::Called(gt, phased) => (gt, phased),
            GenotypeStatus::HomRef => continue,
            GenotypeStatus::Missing => {
                if !opts.allow_missing_gt {
                    continue;
                }
                let valid_indices: Vec<usize> = alternates
                    .iter()
                    .enumerate()
                    .filter_map(|(idx, a)| {
                        (a.as_slice() != b"*" && !a.starts_with(b"<")).then_some(idx + 1)
                    })
                    .collect();
                match valid_indices.as_slice() {
                    [] => continue,
                    [first] => ([0, *first], false),
                    [first, second, ..] => ([*first, *second], false),
                }
            }
        };

        let any_called_symbolic = gt.iter().any(|&idx| {
            idx > 0
                && alternates
                    .get(idx - 1)
                    .is_some_and(|a| a.starts_with(b"<"))
        });
        if any_called_symbolic {
            continue;
        }
        if gt.iter().any(|&a| a > alternates.len()) {
            continue;
        }
        if !gt.iter().any(|&a| {
            a > 0 && alternates.get(a - 1).is_some_and(|alt| alt != b"*")
        }) {
            continue;
        }

        let filter = if is_pass {
            if filters.is_empty() {
                ".".to_owned()
            } else {
                "PASS".to_owned()
            }
        } else if !record_is_pass {
            filters
                .iter(&header)
                .filter_map(Result::ok)
                .collect::<Vec<_>>()
                .join(";")
        } else {
            sample_ft.unwrap_or_else(|| "FILTERED".to_owned())
        };

        let qual = record
            .quality_score()
            .transpose()
            .ok()
            .flatten()
            .map(f64::from);

        variants.push(Variant {
            id: variants.len(),
            chrom: chrom.to_owned(),
            start,
            end,
            reference: ref_str.as_bytes().to_ascii_uppercase(),
            alternates,
            gt,
            phased,
            is_pass,
            filter,
            qual,
        });
    }

    variants.sort_by(|a, b| {
        a.chrom
            .cmp(&b.chrom)
            .then_with(|| a.start.cmp(&b.start))
            .then_with(|| a.end.cmp(&b.end))
            .then_with(|| a.id.cmp(&b.id))
    });
    for (id, variant) in variants.iter_mut().enumerate() {
        variant.id = id;
    }

    Ok(variants)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn region_filter_parses_via_noodles_core() {
        let r = RegionFilter::parse("chr20:100-200").unwrap();
        assert_eq!(r.chrom, "chr20");
        assert_eq!(r.start, 99);
        assert_eq!(r.end, 200);
        assert!(r.overlaps("chr20", 99, 100));
        assert!(!r.overlaps("chr20", 98, 99));
        assert!(!r.overlaps("chr20", 200, 201));

        let whole = RegionFilter::parse("chr1").unwrap();
        assert_eq!(whole.chrom, "chr1");
        assert_eq!(whole.start, 0);
        assert_eq!(whole.end, usize::MAX);
    }

    #[test]
    fn noodles_vcf_loads_diploid_haploid_halfcall_and_filters() {
        let dir = std::env::temp_dir().join(format!(
            "happy_eval_vcf_test_{}",
            std::process::id()
        ));
        let _ = std::fs::create_dir_all(&dir);
        let path = dir.join("sample.vcf");
        let vcf_text = concat!(
            "##fileformat=VCFv4.2\n",
            "##FILTER=<ID=LowQual,Description=\"Low quality\">\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
            "chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n",
            "chr1\t20\t.\tC\tT\t15\tLowQual\t.\tGT\t1|1\n",
            "chrX\t30\t.\tG\tA\t40\t.\t.\tGT\t1\n",
            "chr1\t40\t.\tT\tC\t30\tPASS\t.\tGT\t./1\n",
            "chr1\t50\t.\tA\tG\t30\tPASS\t.\tGT\t0/0\n",
        );
        std::fs::File::create(&path)
            .unwrap()
            .write_all(vcf_text.as_bytes())
            .unwrap();

        let all = load_variants(&path, &VcfLoadOptions::default()).unwrap();
        assert_eq!(all.len(), 4);
        assert_eq!(all[0].gt, [0, 1]);
        assert!(all[0].is_pass);
        assert_eq!(all[1].gt, [1, 1]);
        assert!(all[1].phased);
        assert!(!all[1].is_pass);
        assert_eq!(all[1].filter, "LowQual");
        assert_eq!(all[2].gt, [0, 1]);
        assert_eq!(all[3].chrom, "chrX");
        assert_eq!(all[3].gt, [1, 1]);

        let pass = load_variants(
            &path,
            &VcfLoadOptions {
                pass_only: true,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(pass.len(), 3);

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn indel_subtypes_match_happy_buckets() {
        let mk = |r: &str, a: &str| Variant {
            id: 0,
            chrom: "chr1".into(),
            start: 10,
            end: 10 + r.len(),
            reference: r.as_bytes().to_vec(),
            alternates: vec![a.as_bytes().to_vec()],
            gt: [0, 1],
            phased: false,
            is_pass: true,
            filter: "PASS".into(),
            qual: Some(50.0),
        };
        assert_eq!(mk("A", "G").subtype(), VariantSubtype::Ti);
        assert_eq!(mk("A", "C").subtype(), VariantSubtype::Tv);
        assert_eq!(mk("A", "AT").subtype(), VariantSubtype::I1_5);
        assert_eq!(mk("A", "ATTTTTT").subtype(), VariantSubtype::I6_15);
        assert_eq!(
            mk("A", "ATTTTTTTTTTTTTTTT").subtype(),
            VariantSubtype::I16Plus
        );
        assert_eq!(mk("AT", "A").subtype(), VariantSubtype::D1_5);
        assert_eq!(mk("ATG", "ACCAA").subtype(), VariantSubtype::C1_5);
    }

    #[test]
    fn allow_missing_gt_loads_strelka_and_sites_only_somatic_vcfs_while_skipping_homref() {
        let dir = std::env::temp_dir().join(format!(
            "happy_eval_somatic_vcf_test_{}",
            std::process::id()
        ));
        let _ = std::fs::create_dir_all(&dir);

        // Strelka2-like somatic VCF (FORMAT has DP/AU/TU, NO GT) + explicit 0/0 row
        let strelka_path = dir.join("strelka.vcf");
        let strelka_vcf = concat!(
            "##fileformat=VCFv4.2\n",
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\n",
            "chr1\t10\t.\tA\tG\t.\tPASS\t.\tDP\t42\n",
            "chr1\t20\t.\tC\tCA\t.\tPASS\t.\tGT:DP\t./.:30\n",
            "chr1\t30\t.\tG\tT\t.\tPASS\t.\tGT:DP\t0/0:50\n",
        );
        std::fs::File::create(&strelka_path)
            .unwrap()
            .write_all(strelka_vcf.as_bytes())
            .unwrap();

        // Default diploid mode skips missing GT
        let diploid = load_variants(&strelka_path, &VcfLoadOptions::default()).unwrap();
        assert_eq!(diploid.len(), 0);

        // --squash-ploidy mode loads Strelka2 (no GT) + ./. while still skipping 0/0
        let somatic = load_variants(
            &strelka_path,
            &VcfLoadOptions {
                allow_missing_gt: true,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(somatic.len(), 2);
        assert_eq!(somatic[0].start, 9);
        assert_eq!(somatic[0].gt, [0, 1]);
        assert_eq!(somatic[1].start, 19);
        assert_eq!(somatic[1].gt, [0, 1]);

        // Sites-only somatic truth VCF (8 columns, zero sample columns)
        let sites_path = dir.join("sites_only.vcf");
        let sites_vcf = concat!(
            "##fileformat=VCFv4.2\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
            "chr1\t10\t.\tA\tG\t.\tPASS\t.\n",
        );
        std::fs::File::create(&sites_path)
            .unwrap()
            .write_all(sites_vcf.as_bytes())
            .unwrap();
        let sites = load_variants(
            &sites_path,
            &VcfLoadOptions {
                allow_missing_gt: true,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(sites.len(), 1);
        assert_eq!(sites[0].gt, [0, 1]);

        let _ = std::fs::remove_dir_all(&dir);
    }
}
