use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};
use flate2::read::MultiGzDecoder;
use noodles::bed;
use rayon::prelude::*;
use rust_lapper::{Interval, Lapper};

use crate::fasta::is_gzip_path;

/// Merged, indexed 0-based half-open BED intervals per contig, backed by
/// `noodles::bed` for parsing and `rust_lapper::Lapper` for overlap,
/// containment, coverage, and intersection queries.
#[derive(Clone, Debug, Default)]
pub struct BedRegions {
    contigs: HashMap<String, Lapper<usize, ()>>,
}

impl BedRegions {
    /// Load a `.bed` or `.bed.gz` file using `noodles::bed::io::Reader`.
    pub fn from_bed(path: &Path) -> Result<Self> {
        let file = File::open(path).with_context(|| format!("opening BED {}", path.display()))?;
        let reader: Box<dyn Read> = if is_gzip_path(path) {
            Box::new(MultiGzDecoder::new(file))
        } else {
            Box::new(file)
        };
        let mut buf = BufReader::with_capacity(256 * 1024, reader);
        let mut raw: HashMap<String, Vec<Interval<usize, ()>>> = HashMap::new();
        let mut line = String::new();

        // Filter BED header/comment lines (`track`, `browser`, `#`) before
        // parsing each interval line through `noodles::bed::io::Reader`.
        loop {
            line.clear();
            let n = buf
                .read_line(&mut line)
                .with_context(|| format!("reading BED {}", path.display()))?;
            if n == 0 {
                break;
            }
            let trimmed = line.trim();
            if trimmed.is_empty()
                || trimmed.starts_with('#')
                || trimmed.starts_with("track")
                || trimmed.starts_with("browser")
            {
                continue;
            }
            let mut bed_reader = bed::io::Reader::<3, _>::new(trimmed.as_bytes());
            let mut record = bed::Record::<3>::default();
            if bed_reader
                .read_record(&mut record)
                .with_context(|| format!("parsing BED line in {}: {trimmed}", path.display()))?
                == 0
            {
                continue;
            }
            let chrom = String::from_utf8_lossy(record.reference_sequence_name().as_ref())
                .into_owned();
            // noodles-bed returns 1-based inclusive Position values.
            let start = usize::from(
                record
                    .feature_start()
                    .with_context(|| format!("invalid BED start in {}: {trimmed}", path.display()))?,
            ) - 1;
            let Some(end_pos) = record
                .feature_end()
                .transpose()
                .with_context(|| format!("invalid BED end in {}: {trimmed}", path.display()))?
            else {
                continue;
            };
            let stop = usize::from(end_pos);
            if stop <= start {
                continue;
            }
            raw.entry(chrom)
                .or_default()
                .push(Interval { start, stop, val: () });
        }

        Ok(Self::from_intervals(raw))
    }

    /// Expand `CONF` regions with the padded spans of truth variants whose raw
    /// coordinates overlap `CONF`, matching `hap.py`'s `gvcf2bed` / `CONF_VARS`
    /// behavior so pure insertions anchored at a `CONF` boundary are preserved.
    pub fn expand_for_truth(&self, truth: &[crate::vcf::Variant]) -> Self {
        let mut raw: HashMap<String, Vec<Interval<usize, ()>>> = self
            .contigs
            .iter()
            .map(|(c, lapper)| (c.clone(), lapper.iter().cloned().collect()))
            .collect();

        for v in truth {
            if !self.overlaps(&v.chrom, v.start, v.end) {
                continue;
            }
            let (ts, te, is_ins) = v.region_span();
            let (pad_start, pad_end) = if is_ins {
                (ts.saturating_sub(1), ts.saturating_add(1))
            } else {
                (ts, te.max(ts + 1))
            };
            raw.entry(v.chrom.clone())
                .or_default()
                .push(Interval {
                    start: pad_start,
                    stop: pad_end,
                    val: (),
                });
        }

        Self::from_intervals(raw)
    }

    #[allow(dead_code)]
    pub fn from_raw(raw: HashMap<String, Vec<(usize, usize)>>) -> Self {
        let converted = raw
            .into_iter()
            .map(|(chrom, ivs)| {
                let list = ivs
                    .into_iter()
                    .filter(|&(s, e)| e > s)
                    .map(|(start, stop)| Interval { start, stop, val: () })
                    .collect();
                (chrom, list)
            })
            .collect();
        Self::from_intervals(converted)
    }

    fn from_intervals(raw: HashMap<String, Vec<Interval<usize, ()>>>) -> Self {
        let contigs = raw
            .into_iter()
            .map(|(chrom, ivs)| {
                let mut lapper = Lapper::new(ivs);
                lapper.merge_overlaps();
                lapper.set_cov();
                (chrom, lapper)
            })
            .collect();
        Self { contigs }
    }

    #[allow(dead_code)]
    pub fn is_empty(&self) -> bool {
        self.contigs.values().all(Lapper::is_empty)
    }

    /// Returns `true` if any interval on `chrom` overlaps `[start, end)`.
    pub fn overlaps(&self, chrom: &str, start: usize, end: usize) -> bool {
        let Some(lapper) = self.contigs.get(chrom) else {
            return false;
        };
        if end <= start {
            return false;
        }
        lapper.find(start, end).next().is_some()
    }

    /// Returns `true` if `[start, end)` is completely covered by a merged
    /// interval on `chrom`.
    pub fn contains(&self, chrom: &str, start: usize, end: usize) -> bool {
        let Some(lapper) = self.contigs.get(chrom) else {
            return false;
        };
        if end <= start {
            return false;
        }
        lapper
            .find(start, end)
            .any(|iv| iv.start <= start && iv.stop >= end)
    }

    /// Matches `hap.py` `QuantifyRegions::annotate` interval semantics:
    /// - For a pure insertion (`is_pure_insertion == true`, trimmed span is empty
    ///   at `trim_start`), the two flanking bases `[trim_start - 1, trim_start + 1)`
    ///   must be fully covered by the region.
    /// - For all other variants, any overlap with `[trim_start, trim_end)` counts.
    pub fn matches_variant(
        &self,
        chrom: &str,
        trim_start: usize,
        trim_end: usize,
        is_pure_insertion: bool,
    ) -> bool {
        if is_pure_insertion {
            let flank_start = trim_start.saturating_sub(1);
            let flank_end = trim_start.saturating_add(1);
            self.contains(chrom, flank_start, flank_end)
        } else {
            let end = trim_end.max(trim_start + 1);
            self.overlaps(chrom, trim_start, end)
        }
    }

    /// Total base pairs covered across the specified contigs (or all contigs if `None`).
    pub fn total_size(&self, allowed_contigs: Option<&HashSet<String>>) -> u64 {
        self.contigs
            .iter()
            .filter(|(c, _)| allowed_contigs.is_none_or(|set| set.contains(*c)))
            .map(|(_, lapper)| lapper.cov() as u64)
            .sum()
    }

    /// Base-pair size of the intersection between `self` and `other`.
    pub fn intersection_size(
        &self,
        other: &BedRegions,
        allowed_contigs: Option<&HashSet<String>>,
    ) -> u64 {
        self.contigs
            .iter()
            .filter(|(c, _)| allowed_contigs.is_none_or(|set| set.contains(*c)))
            .filter_map(|(chrom, a)| other.contigs.get(chrom).map(|b| a.intersect(b) as u64))
            .sum()
    }
}

/// One named stratification track loaded from a GIAB/GA4GH stratification TSV.
#[derive(Clone, Debug)]
pub struct Stratification {
    pub name: String,
    pub regions: BedRegions,
}

/// Collection of named stratification tracks.
#[derive(Clone, Debug, Default)]
pub struct StratificationSet {
    pub entries: Vec<Stratification>,
}

impl StratificationSet {
    /// Load a GIAB/GA4GH stratification TSV (`name\tpath_to_bed`), resolving
    /// relative BED paths against the TSV's parent directory. BED files are
    /// loaded in parallel via Rayon.
    pub fn from_tsv(tsv_path: &Path) -> Result<Self> {
        let file = File::open(tsv_path)
            .with_context(|| format!("opening stratification TSV {}", tsv_path.display()))?;
        let base_dir = tsv_path.parent().unwrap_or_else(|| Path::new("."));
        let mut specs: Vec<(String, PathBuf)> = Vec::new();
        let mut seen = HashSet::new();

        for line in BufReader::new(file).lines() {
            let line =
                line.with_context(|| format!("reading stratification TSV {}", tsv_path.display()))?;
            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let (name, rel_path) = trimmed
                .split_once('\t')
                .or_else(|| trimmed.split_once(' '))
                .with_context(|| {
                    format!(
                        "malformed stratification line in {}: {trimmed}",
                        tsv_path.display()
                    )
                })?;
            let name = name.trim().to_owned();
            let rel_path = rel_path.trim();
            if name.is_empty() || rel_path.is_empty() {
                bail!(
                    "empty stratification name or path in {}: {trimmed}",
                    tsv_path.display()
                );
            }
            if !seen.insert(name.clone()) {
                continue;
            }
            let bed_path = {
                let p = Path::new(rel_path);
                if p.is_absolute() {
                    p.to_path_buf()
                } else {
                    base_dir.join(p)
                }
            };
            specs.push((name, bed_path));
        }

        let entries: Result<Vec<Stratification>> = specs
            .into_par_iter()
            .map(|(name, bed_path)| {
                let regions = BedRegions::from_bed(&bed_path).with_context(|| {
                    format!("loading stratification '{name}' from {}", bed_path.display())
                })?;
                Ok(Stratification { name, regions })
            })
            .collect();

        Ok(Self { entries: entries? })
    }

    #[allow(dead_code)]
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn bed_merges_and_queries_overlaps_and_containment() {
        let mut raw = HashMap::new();
        raw.insert(
            "chr1".to_owned(),
            vec![(10, 20), (15, 30), (30, 40), (50, 60)],
        );
        let bed = BedRegions::from_raw(raw);

        // Merged into [(10, 40), (50, 60)]
        assert_eq!(bed.total_size(None), 40);
        assert!(bed.overlaps("chr1", 5, 11));
        assert!(!bed.overlaps("chr1", 5, 10));
        assert!(bed.overlaps("chr1", 39, 45));
        assert!(!bed.overlaps("chr1", 40, 50));
        assert!(bed.contains("chr1", 10, 40));
        assert!(!bed.contains("chr1", 9, 40));
        assert!(!bed.contains("chr1", 35, 55));
        assert!(!bed.overlaps("chr2", 10, 20));

        // Pure insertion at position 10 has flanking bases [9, 11) -> NOT contained in [10, 40)
        assert!(!bed.matches_variant("chr1", 10, 10, true));
        // Pure insertion at position 11 has flanking bases [10, 12) -> contained in [10, 40)
        assert!(bed.matches_variant("chr1", 11, 11, true));
        // Pure insertion at position 39 has flanking bases [38, 40) -> contained
        assert!(bed.matches_variant("chr1", 39, 39, true));
        // Pure insertion at position 40 has flanking bases [39, 41) -> NOT contained
        assert!(!bed.matches_variant("chr1", 40, 40, true));
    }

    #[test]
    fn bed_file_parsing_uses_zero_based_half_open_coordinates() {
        let dir = std::env::temp_dir().join(format!(
            "happy_eval_bed_test_{}",
            std::process::id()
        ));
        let _ = std::fs::create_dir_all(&dir);
        let path = dir.join("regions.bed");
        std::fs::File::create(&path)
            .unwrap()
            .write_all(b"track name=demo\n# comment\nchr1\t10\t20\tfeat1\nchr1\t15\t30\n")
            .unwrap();

        let bed = BedRegions::from_bed(&path).unwrap();
        assert_eq!(bed.total_size(None), 20);
        assert!(bed.contains("chr1", 10, 30));
        assert!(!bed.overlaps("chr1", 0, 10));
        assert!(!bed.overlaps("chr1", 30, 40));

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn adjacent_boundary_insertions_extend_conf_without_truncation() {
        // Mirrors chr21:37607483 (T->TA) and chr21:37607484 (T->TATATATA) at
        // the right edge of CONF [37607482, 37607484), where upstream hap.py's
        // gvcf2bed.cpp:379 drops base 37607484 due to max(refstart, end).
        let mut raw = HashMap::new();
        raw.insert("chr21".to_owned(), vec![(37_607_482, 37_607_484)]);
        let conf = BedRegions::from_raw(raw);

        let truth = vec![
            crate::vcf::Variant {
                id: 0,
                chrom: "chr21".into(),
                start: 37_607_482,
                end: 37_607_483,
                reference: b"T".to_vec(),
                alternates: vec![b"TA".to_vec()],
                gt: [0, 1],
                phased: true,
                is_pass: true,
                filter: "PASS".into(),
                qual: None,
            },
            crate::vcf::Variant {
                id: 1,
                chrom: "chr21".into(),
                start: 37_607_483,
                end: 37_607_484,
                reference: b"T".to_vec(),
                alternates: vec![b"TATATATA".to_vec()],
                gt: [0, 1],
                phased: true,
                is_pass: true,
                filter: "PASS".into(),
                qual: None,
            },
        ];

        let expanded = conf.expand_for_truth(&truth);
        assert_eq!(expanded.total_size(None), 3);
        assert!(expanded.contains("chr21", 37_607_482, 37_607_485));
        for v in &truth {
            let (s, e, is_ins) = v.region_span();
            assert!(expanded.matches_variant(&v.chrom, s, e, is_ins));
        }
    }

    #[test]
    fn bed_intersection_size_is_exact() {
        let mut a = HashMap::new();
        a.insert("chr1".to_owned(), vec![(10, 30), (50, 100)]);
        let mut b = HashMap::new();
        b.insert("chr1".to_owned(), vec![(0, 15), (25, 60), (80, 120)]);
        let bed_a = BedRegions::from_raw(a);
        let bed_b = BedRegions::from_raw(b);
        // [10,15)=5 + [25,30)=5 + [50,60)=10 + [80,100)=20 => 40
        assert_eq!(bed_a.intersection_size(&bed_b, None), 40);
    }
}
