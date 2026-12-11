use std::collections::{HashMap, VecDeque};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::{Context, Result};
use noodles::bgzf;
use rayon::prelude::*;
use serde::Serialize;

use crate::bed::{BedRegions, StratificationSet};
use crate::fasta::ReferenceFasta;
use crate::matcher::{BenchmarkResult, CallOutcome, Decision, EvalPassResult, MatchKind};
use crate::vcf::{LocationType, Variant, VariantSubtype, VariantType};

/// Aggregated counts for one `(Type, Subtype, Subset, Filter)` bucket.
#[derive(Clone, Debug, Default)]
struct BucketCounts {
    truth_tp: SubCounts,
    truth_fn: SubCounts,
    query_tp: SubCounts,
    query_fp: SubCounts,
    query_unk: SubCounts,
    fp_gt: u64,
    fp_al: u64,
}

#[derive(Clone, Copy, Debug, Default)]
struct SubCounts {
    total: u64,
    ti: u64,
    tv: u64,
    het: u64,
    homalt: u64,
}

impl SubCounts {
    fn add(&mut self, variant: &Variant) {
        self.total += 1;
        if variant.variant_type() == VariantType::Snp {
            match variant.subtype() {
                VariantSubtype::Ti => self.ti += 1,
                VariantSubtype::Tv => self.tv += 1,
                _ => {}
            }
        }
        match variant.location_type() {
            LocationType::Het => self.het += 1,
            LocationType::HomAlt => self.homalt += 1,
            _ => {}
        }
    }

    fn combine(a: Self, b: Self) -> Self {
        Self {
            total: a.total + b.total,
            ti: a.ti + b.ti,
            tv: a.tv + b.tv,
            het: a.het + b.het,
            homalt: a.homalt + b.homalt,
        }
    }

    fn combine3(a: Self, b: Self, c: Self) -> Self {
        Self::combine(Self::combine(a, b), c)
    }

    fn titv_ratio(self) -> Option<f64> {
        (self.tv > 0).then(|| self.ti as f64 / self.tv as f64)
    }

    fn het_hom_ratio(self) -> Option<f64> {
        (self.homalt > 0).then(|| self.het as f64 / self.homalt as f64)
    }
}

impl BucketCounts {
    fn add_truth(&mut self, variant: &Variant, outcome: CallOutcome) {
        match outcome.decision {
            Decision::Tp => self.truth_tp.add(variant),
            Decision::Fn => self.truth_fn.add(variant),
            Decision::Fp | Decision::Unk => {}
        }
    }

    fn add_query(&mut self, variant: &Variant, outcome: CallOutcome) {
        match outcome.decision {
            Decision::Tp => self.query_tp.add(variant),
            Decision::Fp => {
                self.query_fp.add(variant);
                match outcome.kind {
                    MatchKind::AlleleMatch => self.fp_gt += 1,
                    MatchKind::LocalMatch => self.fp_al += 1,
                    MatchKind::GenotypeMatch | MatchKind::None => {}
                }
            }
            Decision::Unk => self.query_unk.add(variant),
            Decision::Fn => {}
        }
    }

    fn truth_total(&self) -> SubCounts {
        SubCounts::combine(self.truth_tp, self.truth_fn)
    }

    fn query_total(&self) -> SubCounts {
        SubCounts::combine3(self.query_tp, self.query_fp, self.query_unk)
    }

    fn recall(&self) -> f64 {
        let total = self.truth_tp.total + self.truth_fn.total;
        if total == 0 {
            0.0
        } else {
            self.truth_tp.total as f64 / total as f64
        }
    }

    fn precision(&self) -> f64 {
        let denom = self.query_tp.total + self.query_fp.total;
        if denom == 0 {
            0.0
        } else {
            self.query_tp.total as f64 / denom as f64
        }
    }

    fn frac_na(&self) -> f64 {
        let total = self.query_tp.total + self.query_fp.total + self.query_unk.total;
        if total == 0 {
            0.0
        } else {
            self.query_unk.total as f64 / total as f64
        }
    }

    fn f1_score(&self) -> Option<f64> {
        let p = self.precision();
        let r = self.recall();
        let sum = p + r;
        (sum > 0.0).then(|| 2.0 * p * r / sum)
    }
}

/// Exact 18-column `hap.py` `.summary.csv` row.
#[derive(Clone, Debug, Serialize)]
pub struct SummaryRow {
    #[serde(rename = "Type")]
    pub variant_type: String,
    #[serde(rename = "Filter")]
    pub filter: String,
    #[serde(rename = "TRUTH.TOTAL")]
    pub truth_total: u64,
    #[serde(rename = "TRUTH.TP")]
    pub truth_tp: u64,
    #[serde(rename = "TRUTH.FN")]
    pub truth_fn: u64,
    #[serde(rename = "QUERY.TOTAL")]
    pub query_total: u64,
    #[serde(rename = "QUERY.FP")]
    pub query_fp: u64,
    #[serde(rename = "QUERY.UNK")]
    pub query_unk: u64,
    #[serde(rename = "FP.gt")]
    pub fp_gt: u64,
    #[serde(rename = "FP.al")]
    pub fp_al: u64,
    #[serde(rename = "METRIC.Recall")]
    pub recall: f64,
    #[serde(rename = "METRIC.Precision")]
    pub precision: f64,
    #[serde(rename = "METRIC.Frac_NA")]
    pub frac_na: f64,
    #[serde(rename = "METRIC.F1_Score")]
    pub f1_score: Option<f64>,
    #[serde(rename = "TRUTH.TOTAL.TiTv_ratio")]
    pub truth_titv_ratio: Option<f64>,
    #[serde(rename = "QUERY.TOTAL.TiTv_ratio")]
    pub query_titv_ratio: Option<f64>,
    #[serde(rename = "TRUTH.TOTAL.het_hom_ratio")]
    pub truth_het_hom_ratio: Option<f64>,
    #[serde(rename = "QUERY.TOTAL.het_hom_ratio")]
    pub query_het_hom_ratio: Option<f64>,
}

/// Exact 65-column `hap.py` `.extended.csv` row (MultiQC-compatible).
#[derive(Clone, Debug, Serialize)]
pub struct ExtendedRow {
    #[serde(rename = "Type")]
    pub variant_type: String,
    #[serde(rename = "Subtype")]
    pub subtype: String,
    #[serde(rename = "Subset")]
    pub subset: String,
    #[serde(rename = "Filter")]
    pub filter: String,
    #[serde(rename = "Genotype")]
    pub genotype: String,
    #[serde(rename = "QQ.Field")]
    pub qq_field: String,
    #[serde(rename = "QQ")]
    pub qq: String,
    #[serde(rename = "METRIC.Recall")]
    pub recall: f64,
    #[serde(rename = "METRIC.Precision")]
    pub precision: f64,
    #[serde(rename = "METRIC.Frac_NA")]
    pub frac_na: f64,
    #[serde(rename = "METRIC.F1_Score")]
    pub f1_score: Option<f64>,
    #[serde(rename = "FP.gt")]
    pub fp_gt: u64,
    #[serde(rename = "FP.al")]
    pub fp_al: u64,
    #[serde(rename = "Subset.Size")]
    pub subset_size: u64,
    #[serde(rename = "Subset.IS_CONF.Size")]
    pub subset_conf_size: u64,
    #[serde(rename = "Subset.Level")]
    pub subset_level: u64,

    #[serde(rename = "TRUTH.TOTAL")]
    pub truth_total: u64,
    #[serde(rename = "TRUTH.TOTAL.ti")]
    pub truth_total_ti: String,
    #[serde(rename = "TRUTH.TOTAL.tv")]
    pub truth_total_tv: String,
    #[serde(rename = "TRUTH.TOTAL.het")]
    pub truth_total_het: u64,
    #[serde(rename = "TRUTH.TOTAL.homalt")]
    pub truth_total_homalt: u64,
    #[serde(rename = "TRUTH.TOTAL.TiTv_ratio")]
    pub truth_total_titv: Option<f64>,
    #[serde(rename = "TRUTH.TOTAL.het_hom_ratio")]
    pub truth_total_hethom: Option<f64>,

    #[serde(rename = "TRUTH.TP")]
    pub truth_tp: u64,
    #[serde(rename = "TRUTH.TP.ti")]
    pub truth_tp_ti: String,
    #[serde(rename = "TRUTH.TP.tv")]
    pub truth_tp_tv: String,
    #[serde(rename = "TRUTH.TP.het")]
    pub truth_tp_het: u64,
    #[serde(rename = "TRUTH.TP.homalt")]
    pub truth_tp_homalt: u64,
    #[serde(rename = "TRUTH.TP.TiTv_ratio")]
    pub truth_tp_titv: Option<f64>,
    #[serde(rename = "TRUTH.TP.het_hom_ratio")]
    pub truth_tp_hethom: Option<f64>,

    #[serde(rename = "TRUTH.FN")]
    pub truth_fn: u64,
    #[serde(rename = "TRUTH.FN.ti")]
    pub truth_fn_ti: String,
    #[serde(rename = "TRUTH.FN.tv")]
    pub truth_fn_tv: String,
    #[serde(rename = "TRUTH.FN.het")]
    pub truth_fn_het: u64,
    #[serde(rename = "TRUTH.FN.homalt")]
    pub truth_fn_homalt: u64,
    #[serde(rename = "TRUTH.FN.TiTv_ratio")]
    pub truth_fn_titv: Option<f64>,
    #[serde(rename = "TRUTH.FN.het_hom_ratio")]
    pub truth_fn_hethom: Option<f64>,

    #[serde(rename = "QUERY.TOTAL")]
    pub query_total: u64,
    #[serde(rename = "QUERY.TOTAL.ti")]
    pub query_total_ti: String,
    #[serde(rename = "QUERY.TOTAL.tv")]
    pub query_total_tv: String,
    #[serde(rename = "QUERY.TOTAL.het")]
    pub query_total_het: u64,
    #[serde(rename = "QUERY.TOTAL.homalt")]
    pub query_total_homalt: u64,
    #[serde(rename = "QUERY.TOTAL.TiTv_ratio")]
    pub query_total_titv: Option<f64>,
    #[serde(rename = "QUERY.TOTAL.het_hom_ratio")]
    pub query_total_hethom: Option<f64>,

    #[serde(rename = "QUERY.TP")]
    pub query_tp: u64,
    #[serde(rename = "QUERY.TP.ti")]
    pub query_tp_ti: String,
    #[serde(rename = "QUERY.TP.tv")]
    pub query_tp_tv: String,
    #[serde(rename = "QUERY.TP.het")]
    pub query_tp_het: u64,
    #[serde(rename = "QUERY.TP.homalt")]
    pub query_tp_homalt: u64,
    #[serde(rename = "QUERY.TP.TiTv_ratio")]
    pub query_tp_titv: Option<f64>,
    #[serde(rename = "QUERY.TP.het_hom_ratio")]
    pub query_tp_hethom: Option<f64>,

    #[serde(rename = "QUERY.FP")]
    pub query_fp: u64,
    #[serde(rename = "QUERY.FP.ti")]
    pub query_fp_ti: String,
    #[serde(rename = "QUERY.FP.tv")]
    pub query_fp_tv: String,
    #[serde(rename = "QUERY.FP.het")]
    pub query_fp_het: u64,
    #[serde(rename = "QUERY.FP.homalt")]
    pub query_fp_homalt: u64,
    #[serde(rename = "QUERY.FP.TiTv_ratio")]
    pub query_fp_titv: Option<f64>,
    #[serde(rename = "QUERY.FP.het_hom_ratio")]
    pub query_fp_hethom: Option<f64>,

    #[serde(rename = "QUERY.UNK")]
    pub query_unk: u64,
    #[serde(rename = "QUERY.UNK.ti")]
    pub query_unk_ti: String,
    #[serde(rename = "QUERY.UNK.tv")]
    pub query_unk_tv: String,
    #[serde(rename = "QUERY.UNK.het")]
    pub query_unk_het: u64,
    #[serde(rename = "QUERY.UNK.homalt")]
    pub query_unk_homalt: u64,
    #[serde(rename = "QUERY.UNK.TiTv_ratio")]
    pub query_unk_titv: Option<f64>,
    #[serde(rename = "QUERY.UNK.het_hom_ratio")]
    pub query_unk_hethom: Option<f64>,
}

/// Complete computed report tables ready to serialize to CSV, JSON, or terminal.
#[derive(Debug, Serialize)]
pub struct BenchmarkReport {
    pub summary: Vec<SummaryRow>,
    pub extended: Vec<ExtendedRow>,
}

fn format_titv_count(is_snp: bool, value: u64) -> String {
    if is_snp {
        value.to_string()
    } else {
        ".".to_owned()
    }
}

fn round6(value: f64) -> f64 {
    (value * 1_000_000.0).round() / 1_000_000.0
}

fn build_extended_row(
    variant_type: VariantType,
    subtype: &str,
    subset: &str,
    filter: &str,
    subset_size: u64,
    subset_conf_size: u64,
    counts: &BucketCounts,
) -> ExtendedRow {
    let is_snp = variant_type == VariantType::Snp;
    let truth_total = counts.truth_total();
    let query_total = counts.query_total();

    ExtendedRow {
        variant_type: variant_type.as_str().to_owned(),
        subtype: subtype.to_owned(),
        subset: subset.to_owned(),
        filter: filter.to_owned(),
        genotype: "*".to_owned(),
        qq_field: "QUAL".to_owned(),
        qq: "*".to_owned(),
        recall: round6(counts.recall()),
        precision: round6(counts.precision()),
        frac_na: round6(counts.frac_na()),
        f1_score: counts.f1_score().map(round6),
        fp_gt: counts.fp_gt,
        fp_al: counts.fp_al,
        subset_size,
        subset_conf_size,
        subset_level: 0,

        truth_total: truth_total.total,
        truth_total_ti: format_titv_count(is_snp, truth_total.ti),
        truth_total_tv: format_titv_count(is_snp, truth_total.tv),
        truth_total_het: truth_total.het,
        truth_total_homalt: truth_total.homalt,
        truth_total_titv: if is_snp { truth_total.titv_ratio() } else { None },
        truth_total_hethom: truth_total.het_hom_ratio(),

        truth_tp: counts.truth_tp.total,
        truth_tp_ti: format_titv_count(is_snp, counts.truth_tp.ti),
        truth_tp_tv: format_titv_count(is_snp, counts.truth_tp.tv),
        truth_tp_het: counts.truth_tp.het,
        truth_tp_homalt: counts.truth_tp.homalt,
        truth_tp_titv: if is_snp {
            counts.truth_tp.titv_ratio()
        } else {
            None
        },
        truth_tp_hethom: counts.truth_tp.het_hom_ratio(),

        truth_fn: counts.truth_fn.total,
        truth_fn_ti: format_titv_count(is_snp, counts.truth_fn.ti),
        truth_fn_tv: format_titv_count(is_snp, counts.truth_fn.tv),
        truth_fn_het: counts.truth_fn.het,
        truth_fn_homalt: counts.truth_fn.homalt,
        truth_fn_titv: if is_snp {
            counts.truth_fn.titv_ratio()
        } else {
            None
        },
        truth_fn_hethom: counts.truth_fn.het_hom_ratio(),

        query_total: query_total.total,
        query_total_ti: format_titv_count(is_snp, query_total.ti),
        query_total_tv: format_titv_count(is_snp, query_total.tv),
        query_total_het: query_total.het,
        query_total_homalt: query_total.homalt,
        query_total_titv: if is_snp { query_total.titv_ratio() } else { None },
        query_total_hethom: query_total.het_hom_ratio(),

        query_tp: counts.query_tp.total,
        query_tp_ti: format_titv_count(is_snp, counts.query_tp.ti),
        query_tp_tv: format_titv_count(is_snp, counts.query_tp.tv),
        query_tp_het: counts.query_tp.het,
        query_tp_homalt: counts.query_tp.homalt,
        query_tp_titv: if is_snp {
            counts.query_tp.titv_ratio()
        } else {
            None
        },
        query_tp_hethom: counts.query_tp.het_hom_ratio(),

        query_fp: counts.query_fp.total,
        query_fp_ti: format_titv_count(is_snp, counts.query_fp.ti),
        query_fp_tv: format_titv_count(is_snp, counts.query_fp.tv),
        query_fp_het: counts.query_fp.het,
        query_fp_homalt: counts.query_fp.homalt,
        query_fp_titv: if is_snp {
            counts.query_fp.titv_ratio()
        } else {
            None
        },
        query_fp_hethom: counts.query_fp.het_hom_ratio(),

        query_unk: counts.query_unk.total,
        query_unk_ti: format_titv_count(is_snp, counts.query_unk.ti),
        query_unk_tv: format_titv_count(is_snp, counts.query_unk.tv),
        query_unk_het: counts.query_unk.het,
        query_unk_homalt: counts.query_unk.homalt,
        query_unk_titv: if is_snp {
            counts.query_unk.titv_ratio()
        } else {
            None
        },
        query_unk_hethom: counts.query_unk.het_hom_ratio(),
    }
}

#[allow(clippy::too_many_arguments)]
fn aggregate_subset_rows(
    subset_name: &str,
    subset_bed: Option<&BedRegions>,
    subset_size: u64,
    subset_conf_size: u64,
    truth: &[Variant],
    truth_spans: &[(usize, usize, bool)],
    query: &[Variant],
    query_spans: &[(usize, usize, bool)],
    passes: &[EvalPassResult],
) -> Vec<ExtendedRow> {
    let truth_in: Vec<bool> = match subset_bed {
        None => vec![true; truth.len()],
        Some(bed) => truth
            .iter()
            .zip(truth_spans)
            .map(|(v, &(s, e, ins))| bed.matches_variant(&v.chrom, s, e, ins))
            .collect(),
    };
    let query_in: Vec<bool> = match subset_bed {
        None => vec![true; query.len()],
        Some(bed) => query
            .iter()
            .zip(query_spans)
            .map(|(v, &(s, e, ins))| bed.matches_variant(&v.chrom, s, e, ins))
            .collect(),
    };

    let mut rows = Vec::new();
    let indel_subtypes = [
        VariantSubtype::I1_5,
        VariantSubtype::I6_15,
        VariantSubtype::I16Plus,
        VariantSubtype::D1_5,
        VariantSubtype::D6_15,
        VariantSubtype::D16Plus,
        VariantSubtype::C1_5,
        VariantSubtype::C6_15,
        VariantSubtype::C16Plus,
    ];

    for pass in passes {
        let mut snp_all = BucketCounts::default();
        let mut indel_all = BucketCounts::default();
        let mut snp_ti = BucketCounts::default();
        let mut snp_tv = BucketCounts::default();
        let mut indel_by_sub: [BucketCounts; 9] = Default::default();

        for ((variant, &outcome), &included) in truth
            .iter()
            .zip(&pass.truth_outcomes)
            .zip(&truth_in)
        {
            if !included {
                continue;
            }
            match variant.variant_type() {
                VariantType::Snp => {
                    snp_all.add_truth(variant, outcome);
                    match variant.subtype() {
                        VariantSubtype::Ti => snp_ti.add_truth(variant, outcome),
                        VariantSubtype::Tv => snp_tv.add_truth(variant, outcome),
                        _ => {}
                    }
                }
                VariantType::Indel => {
                    indel_all.add_truth(variant, outcome);
                    if let Some(pos) = indel_subtypes.iter().position(|&s| s == variant.subtype()) {
                        indel_by_sub[pos].add_truth(variant, outcome);
                    }
                }
            }
        }

        for (&orig_q_idx, &outcome) in pass.query_indices.iter().zip(&pass.query_outcomes) {
            if !query_in[orig_q_idx] {
                continue;
            }
            let variant = &query[orig_q_idx];
            match variant.variant_type() {
                VariantType::Snp => {
                    snp_all.add_query(variant, outcome);
                    match variant.subtype() {
                        VariantSubtype::Ti => snp_ti.add_query(variant, outcome),
                        VariantSubtype::Tv => snp_tv.add_query(variant, outcome),
                        _ => {}
                    }
                }
                VariantType::Indel => {
                    indel_all.add_query(variant, outcome);
                    if let Some(pos) = indel_subtypes.iter().position(|&s| s == variant.subtype()) {
                        indel_by_sub[pos].add_query(variant, outcome);
                    }
                }
            }
        }

        // Always emit overall SNP and INDEL rows for every subset.
        rows.push(build_extended_row(
            VariantType::Indel,
            "*",
            subset_name,
            pass.filter_name,
            subset_size,
            subset_conf_size,
            &indel_all,
        ));
        rows.push(build_extended_row(
            VariantType::Snp,
            "*",
            subset_name,
            pass.filter_name,
            subset_size,
            subset_conf_size,
            &snp_all,
        ));

        // For the top-level "*" subset, also emit GA4GH subtype breakdowns
        // (ti/tv for SNPs; I/D/C length buckets for INDELs).
        if subset_name == "*" {
            rows.push(build_extended_row(
                VariantType::Snp,
                "ti",
                subset_name,
                pass.filter_name,
                subset_size,
                subset_conf_size,
                &snp_ti,
            ));
            rows.push(build_extended_row(
                VariantType::Snp,
                "tv",
                subset_name,
                pass.filter_name,
                subset_size,
                subset_conf_size,
                &snp_tv,
            ));
            for (sub, bucket) in indel_subtypes.iter().zip(&indel_by_sub) {
                if bucket.truth_total().total > 0 || bucket.query_total().total > 0 {
                    rows.push(build_extended_row(
                        VariantType::Indel,
                        sub.as_str(),
                        subset_name,
                        pass.filter_name,
                        subset_size,
                        subset_conf_size,
                        bucket,
                    ));
                }
            }
        }
    }

    rows
}

/// Build the full `.summary.csv` and `.extended.csv` tables, computing all
/// stratifications in parallel.
pub fn build_report(
    result: &BenchmarkResult,
    reference: &ReferenceFasta,
    conf_bed: Option<&BedRegions>,
    stratifications: Option<&StratificationSet>,
) -> BenchmarkReport {
    let allowed = (!result.evaluated_contigs.is_empty()).then_some(&result.evaluated_contigs);
    let total_ref_size: u64 = result
        .evaluated_contigs
        .iter()
        .filter_map(|c| reference.contig_length(c))
        .sum();
    let total_conf_size: u64 = match conf_bed {
        Some(bed) => bed.total_size(allowed),
        None => total_ref_size,
    };

    let truth_spans: Vec<(usize, usize, bool)> =
        result.truth.iter().map(Variant::region_span).collect();
    let query_spans: Vec<(usize, usize, bool)> =
        result.query.iter().map(Variant::region_span).collect();

    let mut extended = aggregate_subset_rows(
        "*",
        None,
        total_ref_size,
        total_conf_size,
        &result.truth,
        &truth_spans,
        &result.query,
        &query_spans,
        &result.passes,
    );

    if let Some(strats) = stratifications
        && !strats.is_empty()
    {
        let strat_rows: Vec<Vec<ExtendedRow>> = strats
            .entries
            .par_iter()
            .map(|strat| {
                let s_size = strat.regions.total_size(allowed);
                let s_conf = match conf_bed {
                    Some(bed) => strat.regions.intersection_size(bed, allowed),
                    None => s_size,
                };
                aggregate_subset_rows(
                    &strat.name,
                    Some(&strat.regions),
                    s_size,
                    s_conf,
                    &result.truth,
                    &truth_spans,
                    &result.query,
                    &query_spans,
                    &result.passes,
                )
            })
            .collect();
        for batch in strat_rows {
            extended.extend(batch);
        }
    }

    // Sort identically to hap.py (happyroc.py line 260).
    extended.sort_by(|a, b| {
        a.variant_type
            .cmp(&b.variant_type)
            .then_with(|| a.subtype.cmp(&b.subtype))
            .then_with(|| a.subset.cmp(&b.subset))
            .then_with(|| a.filter.cmp(&b.filter))
            .then_with(|| a.genotype.cmp(&b.genotype))
            .then_with(|| a.qq_field.cmp(&b.qq_field))
            .then_with(|| a.qq.cmp(&b.qq))
    });

    let summary: Vec<SummaryRow> = extended
        .iter()
        .filter(|r| r.subtype == "*" && r.subset == "*" && r.genotype == "*" && r.qq == "*")
        .map(|r| SummaryRow {
            variant_type: r.variant_type.clone(),
            filter: r.filter.clone(),
            truth_total: r.truth_total,
            truth_tp: r.truth_tp,
            truth_fn: r.truth_fn,
            query_total: r.query_total,
            query_fp: r.query_fp,
            query_unk: r.query_unk,
            fp_gt: r.fp_gt,
            fp_al: r.fp_al,
            recall: r.recall,
            precision: r.precision,
            frac_na: r.frac_na,
            f1_score: r.f1_score,
            truth_titv_ratio: r.truth_total_titv,
            query_titv_ratio: r.query_total_titv,
            truth_het_hom_ratio: r.truth_total_hethom,
            query_het_hom_ratio: r.query_total_hethom,
        })
        .collect();

    BenchmarkReport { summary, extended }
}

pub fn write_summary_csv(path: &Path, rows: &[SummaryRow]) -> Result<()> {
    let mut writer =
        csv::Writer::from_path(path).with_context(|| format!("creating {}", path.display()))?;
    for row in rows {
        writer
            .serialize(row)
            .with_context(|| format!("writing summary CSV {}", path.display()))?;
    }
    writer.flush()?;
    Ok(())
}

pub fn write_extended_csv(path: &Path, rows: &[ExtendedRow]) -> Result<()> {
    let mut writer =
        csv::Writer::from_path(path).with_context(|| format!("creating {}", path.display()))?;
    for row in rows {
        writer
            .serialize(row)
            .with_context(|| format!("writing extended CSV {}", path.display()))?;
    }
    writer.flush()?;
    Ok(())
}

/// Write a BGZF-compressed GA4GH annotated VCF (`<prefix>.vcf.gz`) using
/// `noodles::bgzf::io::Writer` with `TRUTH` and `QUERY` sample columns and
/// `FORMAT/GT:BD:BK:BI:BVT:BLT` + `INFO/Regions`.
pub fn write_annotated_vcf(
    path: &Path,
    result: &BenchmarkResult,
    reference: &ReferenceFasta,
    stratifications: Option<&StratificationSet>,
) -> Result<()> {
    let file = File::create(path).with_context(|| format!("creating {}", path.display()))?;
    let mut writer = BufWriter::with_capacity(256 * 1024, bgzf::io::Writer::new(file));

    writeln!(writer, "##fileformat=VCFv4.2")?;
    writeln!(writer, "##source=happy-eval {}", env!("CARGO_PKG_VERSION"))?;
    for contig in reference.contig_order() {
        if result.evaluated_contigs.contains(contig)
            && let Some(len) = reference.contig_length(contig)
        {
            writeln!(writer, "##contig=<ID={contig},length={len}>")?;
        }
    }
    writeln!(
        writer,
        "##INFO=<ID=Regions,Number=.,Type=String,Description=\"Tags for regions.\">"
    )?;
    writeln!(
        writer,
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    )?;
    writeln!(
        writer,
        "##FORMAT=<ID=BD,Number=1,Type=String,Description=\"Decision for call (TP/FP/FN/UNK)\">"
    )?;
    writeln!(
        writer,
        "##FORMAT=<ID=BK,Number=1,Type=String,Description=\"Sub-type for decision (gm/am/lm/.)\">"
    )?;
    writeln!(
        writer,
        "##FORMAT=<ID=BI,Number=1,Type=String,Description=\"Additional comparison information\">"
    )?;
    writeln!(
        writer,
        "##FORMAT=<ID=BVT,Number=1,Type=String,Description=\"High-level variant type (SNP|INDEL).\">"
    )?;
    writeln!(
        writer,
        "##FORMAT=<ID=BLT,Number=1,Type=String,Description=\"High-level location type (het|homref|hetalt|homalt|nocall).\">"
    )?;
    writeln!(
        writer,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTRUTH\tQUERY"
    )?;

    let Some(pass) = result.passes.first() else {
        writer.flush()?;
        return Ok(());
    };

    // Map contig order for deterministic sorting.
    let contig_rank: HashMap<&str, usize> = reference
        .contig_order()
        .iter()
        .enumerate()
        .map(|(i, c)| (c.as_str(), i))
        .collect();

    // Pair identical-locus truth & query records (exact chrom, start, ref, alts)
    // so matching calls occupy a single combined VCF line like hap.py/vcfeval.
    let mut query_by_key: HashMap<(&str, usize, &[u8], String), VecDeque<usize>> = HashMap::new();
    for (local_q, &orig_q) in pass.query_indices.iter().enumerate() {
        let q = &result.query[orig_q];
        query_by_key
            .entry((q.chrom.as_str(), q.start, q.reference.as_slice(), q.alternate_text()))
            .or_default()
            .push_back(local_q);
    }

    let mut query_emitted = vec![false; pass.query_indices.len()];
    let mut rows: Vec<(usize, usize, String)> = Vec::with_capacity(
        result.truth.len() + pass.query_indices.len(),
    );

    let format_regions = |v: &Variant, in_conf: bool| -> String {
        let mut tags: Vec<&str> = Vec::new();
        if in_conf {
            tags.push("CONF");
        }
        if let Some(strats) = stratifications {
            let (s, e, ins) = v.region_span();
            for strat in &strats.entries {
                if strat.regions.matches_variant(&v.chrom, s, e, ins) {
                    tags.push(strat.name.as_str());
                }
            }
        }
        if tags.is_empty() {
            ".".to_owned()
        } else {
            format!("Regions={}", tags.join(","))
        }
    };

    let format_sample_with_gt = |v: &Variant, out: CallOutcome, gt_str: String| -> String {
        format!(
            "{}:{}:{}:{}:{}:{}",
            gt_str,
            out.decision.as_str(),
            out.kind.as_str(),
            v.subtype().as_str(),
            v.variant_type().as_str(),
            v.location_type().as_str()
        )
    };

    // Normalize an unpaired query record's ALT ordering and GT indices to match
    // hap.py annotated VCF output:
    // - Multiallelic ALTs are sorted ascending by (len(alt), alt).
    // - GT allele indices are remapped to the sorted ALT order.
    // - Unphased hetalt calls (a/b with a > 0, b > 0, a != b) are emitted in
    //   descending allele index order (max/min, e.g. 2/1) so the first GT allele
    //   is always the (len, lex)-largest called ALT allele regardless of input
    //   VCF ALT order.
    let format_unpaired_query_alts_and_gt = |v: &Variant| -> (String, String) {
        if v.alternates.len() <= 1 {
            return (v.alternate_text(), v.genotype_text());
        }
        let mut order: Vec<usize> = (0..v.alternates.len()).collect();
        order.sort_by(|&i, &j| {
            v.alternates[i]
                .len()
                .cmp(&v.alternates[j].len())
                .then_with(|| v.alternates[i].cmp(&v.alternates[j]))
        });
        let mut old_to_new = vec![0usize; v.alternates.len()];
        for (new_idx, &old_idx) in order.iter().enumerate() {
            old_to_new[old_idx] = new_idx + 1;
        }
        let remap = |allele: usize| -> usize {
            if allele == 0 {
                0
            } else {
                old_to_new.get(allele - 1).copied().unwrap_or(allele)
            }
        };
        let a = remap(v.gt[0]);
        let b = remap(v.gt[1]);
        let gt_str = if !v.phased && a > 0 && b > 0 && a != b {
            format!("{}/{}", a.max(b), a.min(b))
        } else {
            let sep = if v.phased { "|" } else { "/" };
            format!("{a}{sep}{b}")
        };
        let alt_text = order
            .iter()
            .map(|&idx| String::from_utf8_lossy(&v.alternates[idx]))
            .collect::<Vec<_>>()
            .join(",");
        (alt_text, gt_str)
    };

    for (t_idx, t_var) in result.truth.iter().enumerate() {
        let t_out = pass.truth_outcomes[t_idx];
        let key = (
            t_var.chrom.as_str(),
            t_var.start,
            t_var.reference.as_slice(),
            t_var.alternate_text(),
        );
        let paired_q = query_by_key
            .get_mut(&key)
            .and_then(VecDeque::pop_front);

        let (filter_str, qual_str, q_col, in_conf) = if let Some(local_q) = paired_q {
            query_emitted[local_q] = true;
            let q_var = &result.query[pass.query_indices[local_q]];
            let q_out = pass.query_outcomes[local_q];
            let qual_s = q_var
                .qual
                .map(|v| format!("{v:.2}"))
                .unwrap_or_else(|| ".".to_owned());
            (
                q_var.filter.as_str(),
                qual_s,
                format_sample_with_gt(q_var, q_out, q_var.genotype_text()),
                t_out.in_conf || q_out.in_conf,
            )
        } else {
            (
                t_var.filter.as_str(),
                t_var
                    .qual
                    .map(|v| format!("{v:.2}"))
                    .unwrap_or_else(|| ".".to_owned()),
                "./.:.:.:.:.:.".to_owned(),
                t_out.in_conf,
            )
        };

        let info = format_regions(t_var, in_conf);
        let line = format!(
            "{}\t{}\t.\t{}\t{}\t{}\t{}\t{}\tGT:BD:BK:BI:BVT:BLT\t{}\t{}\n",
            t_var.chrom,
            t_var.start + 1,
            String::from_utf8_lossy(&t_var.reference),
            t_var.alternate_text(),
            qual_str,
            filter_str,
            info,
            format_sample_with_gt(t_var, t_out, t_var.genotype_text()),
            q_col,
        );
        let rank = contig_rank.get(t_var.chrom.as_str()).copied().unwrap_or(usize::MAX);
        rows.push((rank, t_var.start, line));
    }

    for (local_q, &orig_q) in pass.query_indices.iter().enumerate() {
        if query_emitted[local_q] {
            continue;
        }
        let q_var = &result.query[orig_q];
        let q_out = pass.query_outcomes[local_q];
        let qual_s = q_var
            .qual
            .map(|v| format!("{v:.2}"))
            .unwrap_or_else(|| ".".to_owned());
        let info = format_regions(q_var, q_out.in_conf);
        let (alt_text, gt_str) = format_unpaired_query_alts_and_gt(q_var);
        let line = format!(
            "{}\t{}\t.\t{}\t{}\t{}\t{}\t{}\tGT:BD:BK:BI:BVT:BLT\t./.:.:.:.:.:.\t{}\n",
            q_var.chrom,
            q_var.start + 1,
            String::from_utf8_lossy(&q_var.reference),
            alt_text,
            qual_s,
            q_var.filter,
            info,
            format_sample_with_gt(q_var, q_out, gt_str),
        );
        let rank = contig_rank.get(q_var.chrom.as_str()).copied().unwrap_or(usize::MAX);
        rows.push((rank, q_var.start, line));
    }

    rows.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    for (_, _, line) in rows {
        writer.write_all(line.as_bytes())?;
    }
    writer.flush()?;
    Ok(())
}

/// Print a concise `hap.py`-style benchmarking summary table to stdout.
pub fn print_summary_table(rows: &[SummaryRow]) {
    println!("Benchmarking Summary:");
    println!(
        "{:<6} {:<6} {:>11} {:>9} {:>9} {:>11} {:>9} {:>9} {:>6} {:>6} {:>10} {:>10} {:>10} {:>10}",
        "Type",
        "Filter",
        "TRUTH.TOTAL",
        "TRUTH.TP",
        "TRUTH.FN",
        "QUERY.TOTAL",
        "QUERY.FP",
        "QUERY.UNK",
        "FP.gt",
        "FP.al",
        "Recall",
        "Precision",
        "Frac_NA",
        "F1_Score"
    );
    for r in rows {
        let f1_s = r
            .f1_score
            .map(|v| format!("{v:.6}"))
            .unwrap_or_else(|| "NA".to_owned());
        println!(
            "{:<6} {:<6} {:>11} {:>9} {:>9} {:>11} {:>9} {:>9} {:>6} {:>6} {:>10.6} {:>10.6} {:>10.6} {:>10}",
            r.variant_type,
            r.filter,
            r.truth_total,
            r.truth_tp,
            r.truth_fn,
            r.query_total,
            r.query_fp,
            r.query_unk,
            r.fp_gt,
            r.fp_al,
            r.recall,
            r.precision,
            r.frac_na,
            f1_s
        );
    }
}

/// 95% Wilson score confidence interval for binomial proportion `k / n`.
fn wilson_ci_95(k: u64, n: u64) -> (f64, f64, f64) {
    if n == 0 {
        return (0.0, 0.0, 0.0);
    }
    let nf = n as f64;
    let p = k as f64 / nf;
    let z = 1.959_963_984_540_054_f64;
    let z2 = z * z;
    let denom = 1.0 + z2 / nf;
    let center = (p + z2 / (2.0 * nf)) / denom;
    let half = (z * (p * (1.0 - p) / nf + z2 / (4.0 * nf * nf)).sqrt()) / denom;
    (p, (center - half).clamp(0.0, 1.0), (center + half).clamp(0.0, 1.0))
}

/// Write a `som.py` / MultiQC `sompy`-compatible `.stats.csv` file (`indels`,
/// `SNVs`, and combined `records` rows) using the `PASS` evaluation pass.
pub fn write_sompy_stats_csv(
    path: &Path,
    result: &BenchmarkResult,
    reference: &ReferenceFasta,
    conf_bed: Option<&BedRegions>,
    cmd_line: &str,
) -> Result<()> {
    let pass = result
        .passes
        .iter()
        .find(|p| p.filter_name == "PASS")
        .or_else(|| result.passes.first());

    let mut snv = BucketCounts::default();
    let mut indel = BucketCounts::default();
    if let Some(p) = pass {
        for (v, &out) in result.truth.iter().zip(&p.truth_outcomes) {
            match v.variant_type() {
                VariantType::Snp => snv.add_truth(v, out),
                VariantType::Indel => indel.add_truth(v, out),
            }
        }
        for (&q_idx, &out) in p.query_indices.iter().zip(&p.query_outcomes) {
            let v = &result.query[q_idx];
            match v.variant_type() {
                VariantType::Snp => snv.add_query(v, out),
                VariantType::Indel => indel.add_query(v, out),
            }
        }
    }

    let allowed = (!result.evaluated_contigs.is_empty()).then_some(&result.evaluated_contigs);
    let total_ref_size: u64 = result
        .evaluated_contigs
        .iter()
        .filter_map(|c| reference.contig_length(c))
        .sum();
    let fp_region_size: u64 = match conf_bed {
        Some(bed) => bed.total_size(allowed),
        None => total_ref_size,
    };

    let version = format!("happy-eval-{}", env!("CARGO_PKG_VERSION"));
    let mut writer =
        csv::Writer::from_path(path).with_context(|| format!("creating {}", path.display()))?;
    writer.write_record([
        "",
        "type",
        "total.truth",
        "total.query",
        "tp",
        "fp",
        "fn",
        "unk",
        "ambi",
        "recall",
        "recall_lower",
        "recall_upper",
        "recall2",
        "precision",
        "precision_lower",
        "precision_upper",
        "na",
        "ambiguous",
        "fp.region.size",
        "fp.rate",
        "sompyversion",
        "sompycmd",
    ])?;

    let combined_truth_tp = snv.truth_tp.total + indel.truth_tp.total;
    let combined_truth_fn = snv.truth_fn.total + indel.truth_fn.total;
    let combined_query_tp = snv.query_tp.total + indel.query_tp.total;
    let combined_query_fp = snv.query_fp.total + indel.query_fp.total;
    let combined_query_unk = snv.query_unk.total + indel.query_unk.total;

    let rows = [
        (
            "indels",
            indel.truth_tp.total,
            indel.truth_fn.total,
            indel.query_tp.total,
            indel.query_fp.total,
            indel.query_unk.total,
        ),
        (
            "SNVs",
            snv.truth_tp.total,
            snv.truth_fn.total,
            snv.query_tp.total,
            snv.query_fp.total,
            snv.query_unk.total,
        ),
        (
            "records",
            combined_truth_tp,
            combined_truth_fn,
            combined_query_tp,
            combined_query_fp,
            combined_query_unk,
        ),
    ];

    for (idx, (label, t_tp, t_fn, q_tp, q_fp, q_unk)) in rows.into_iter().enumerate() {
        let total_truth = t_tp + t_fn;
        let total_query = q_tp + q_fp + q_unk;
        let (recall, recall_lo, recall_hi) = wilson_ci_95(t_tp, total_truth);
        let recall2 = if total_truth > 0 {
            t_tp as f64 / total_truth as f64
        } else {
            0.0
        };
        let (precision, prec_lo, prec_hi) = wilson_ci_95(q_tp, q_tp + q_fp);
        let na = if total_query > 0 {
            q_unk as f64 / total_query as f64
        } else {
            0.0
        };
        let fp_rate = if fp_region_size > 0 {
            1e6 * (q_fp as f64) / (fp_region_size as f64)
        } else {
            0.0
        };

        writer.write_record(&[
            idx.to_string(),
            label.to_owned(),
            total_truth.to_string(),
            total_query.to_string(),
            t_tp.to_string(),
            q_fp.to_string(),
            t_fn.to_string(),
            q_unk.to_string(),
            "0".to_owned(),
            format!("{recall:.8}"),
            format!("{recall_lo:.8}"),
            format!("{recall_hi:.8}"),
            format!("{recall2:.8}"),
            format!("{precision:.8}"),
            format!("{prec_lo:.8}"),
            format!("{prec_hi:.8}"),
            format!("{na:.8}"),
            "0.00000000".to_owned(),
            fp_region_size.to_string(),
            format!("{fp_rate:.8}"),
            version.clone(),
            cmd_line.to_owned(),
        ])?;
    }

    writer.flush()?;
    Ok(())
}
