use std::collections::HashMap;
use std::fs::{self, File};
use std::io::BufReader;
use std::path::{Path, PathBuf};
use std::process::Command;

use noodles::bgzf;
use noodles::vcf;
use noodles::vcf::variant::record::samples::Sample as _;
use noodles::vcf::variant::record::samples::series::Value;

fn fixtures_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/happy")
}

fn temp_out_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "happy_eval_refsuite_{name}_{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

/// Parse a `.summary.csv` file into a map keyed by `(Type, Filter) -> column -> value`.
fn load_csv_by_keys(
    path: &Path,
    key_cols: &[&str],
) -> HashMap<Vec<String>, HashMap<String, String>> {
    let mut rdr = csv::Reader::from_path(path).unwrap();
    let headers: Vec<String> = rdr.headers().unwrap().iter().map(str::to_owned).collect();
    let mut out = HashMap::new();
    for rec in rdr.records() {
        let rec = rec.unwrap();
        let row: HashMap<String, String> = headers
            .iter()
            .zip(rec.iter())
            .map(|(h, v)| (h.clone(), v.to_owned()))
            .collect();
        let key: Vec<String> = key_cols
            .iter()
            .map(|k| row.get(*k).cloned().unwrap_or_default())
            .collect();
        out.insert(key, row);
    }
    out
}

fn assert_summary_matches(actual_csv: &Path, expected_csv: &Path, check_cols: &[&str]) {
    let actual = load_csv_by_keys(actual_csv, &["Type", "Filter"]);
    let expected = load_csv_by_keys(expected_csv, &["Type", "Filter"]);

    for (key, exp_row) in &expected {
        let act_row = actual
            .get(key)
            .unwrap_or_else(|| panic!("missing row {key:?} in {}", actual_csv.display()));
        for &col in check_cols {
            let exp_val = exp_row.get(col).map(String::as_str).unwrap_or("");
            let act_val = act_row.get(col).map(String::as_str).unwrap_or("");
            if exp_val.is_empty() || exp_val == "." {
                continue;
            }
            if let (Ok(e_f), Ok(a_f)) = (exp_val.parse::<f64>(), act_val.parse::<f64>()) {
                assert!(
                    (e_f - a_f).abs() <= 1e-5,
                    "row {key:?} col {col}: expected {e_f}, got {a_f}"
                );
            } else {
                assert_eq!(
                    act_val, exp_val,
                    "row {key:?} col {col}: expected {exp_val}, got {act_val}"
                );
            }
        }
    }
}

#[test]
fn happy_reference_per_sample_ft_filtering() {
    let fx = fixtures_dir().join("per_sample_ft");
    let out_dir = temp_out_dir("per_sample_ft");
    let prefix = out_dir.join("out");

    let status = Command::new(env!("CARGO_BIN_EXE_happy-eval"))
        .args([
            "--truth",
            fx.join("per_sample_ft_lhs.vcf").to_str().unwrap(),
            "--query",
            fx.join("per_sample_ft_rhs.vcf").to_str().unwrap(),
            "--ref",
            fx.join("chrQ.fa").to_str().unwrap(),
            "-o",
            prefix.to_str().unwrap(),
            "--quiet",
        ])
        .status()
        .unwrap();
    assert!(status.success());

    assert_summary_matches(
        &out_dir.join("out.summary.csv"),
        &fx.join("per_sample_ft_summary.csv"),
        &[
            "TRUTH.TOTAL",
            "TRUTH.TP",
            "TRUTH.FN",
            "QUERY.TOTAL",
            "QUERY.FP",
            "QUERY.UNK",
            "FP.gt",
            "METRIC.Recall",
            "METRIC.Precision",
            "METRIC.Frac_NA",
            "TRUTH.TOTAL.TiTv_ratio",
            "QUERY.TOTAL.TiTv_ratio",
        ],
    );

    let _ = fs::remove_dir_all(&out_dir);
}

#[test]
fn happy_reference_fp_region_accuracy() {
    let fx = fixtures_dir().join("fp_region_accuracy");
    let out_dir = temp_out_dir("fp_region_accuracy");
    let prefix = out_dir.join("out");

    let status = Command::new(env!("CARGO_BIN_EXE_happy-eval"))
        .args([
            "--truth",
            fx.join("truth.vcf").to_str().unwrap(),
            "--query",
            fx.join("query.vcf").to_str().unwrap(),
            "--ref",
            fx.join("test.fa").to_str().unwrap(),
            "--bed",
            fx.join("fp.bed").to_str().unwrap(),
            "--region",
            "chrQ",
            "--write-vcf",
            "-o",
            prefix.to_str().unwrap(),
            "--quiet",
        ])
        .status()
        .unwrap();
    assert!(status.success());

    assert_summary_matches(
        &out_dir.join("out.summary.csv"),
        &fx.join("expected.summary.csv"),
        &[
            "TRUTH.TOTAL",
            "TRUTH.TP",
            "TRUTH.FN",
            "QUERY.TOTAL",
            "QUERY.FP",
            "QUERY.UNK",
            "FP.gt",
            "METRIC.Recall",
            "METRIC.Precision",
            "METRIC.Frac_NA",
        ],
    );

    // Verify annotated VCF normalizes unpaired multiallelic query chrQ:110 A->ATT,ATC (2/1)
    // to A->ATC,ATT (2/1), matching hap.py expected.vcf line 9.
    let mut vcf_text = String::new();
    std::io::Read::read_to_string(
        &mut bgzf::io::Reader::new(File::open(out_dir.join("out.vcf.gz")).unwrap()),
        &mut vcf_text,
    )
    .unwrap();
    let has_normalized_110 = vcf_text.lines().any(|line| {
        if line.starts_with('#') {
            return false;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        cols.len() >= 11
            && cols[0] == "chrQ"
            && cols[1] == "110"
            && cols[3] == "A"
            && cols[4] == "ATC,ATT"
            && cols[10].starts_with("2/1:TP:")
    });
    assert!(
        has_normalized_110,
        "expected chrQ:110 A->ATC,ATT 2/1:TP in annotated VCF, got:\n{vcf_text}"
    );

    let _ = fs::remove_dir_all(&out_dir);
}

#[test]
fn happy_reference_haploid_chrx() {
    let fx = fixtures_dir().join("haploid");
    let out_dir = temp_out_dir("haploid");
    let prefix = out_dir.join("out");

    let status = Command::new(env!("CARGO_BIN_EXE_happy-eval"))
        .args([
            "--truth",
            fx.join("truth.vcf").to_str().unwrap(),
            "--query",
            fx.join("query.vcf").to_str().unwrap(),
            "--ref",
            fx.join("test.fa").to_str().unwrap(),
            "--write-vcf",
            "-o",
            prefix.to_str().unwrap(),
            "--quiet",
        ])
        .status()
        .unwrap();
    assert!(status.success());

    let summary = load_csv_by_keys(&out_dir.join("out.summary.csv"), &["Type", "Filter"]);
    let snp_pass = &summary[&vec!["SNP".to_owned(), "PASS".to_owned()]];
    assert_eq!(snp_pass["TRUTH.TOTAL"], "1");
    assert_eq!(snp_pass["TRUTH.TP"], "1");
    assert_eq!(snp_pass["TRUTH.FN"], "0");
    assert_eq!(snp_pass["QUERY.FP"], "0");

    // Verify annotated BGZF VCF matches hap.py's haploid TP/gm/tv/SNP/homalt annotation
    let vcf_file = File::open(out_dir.join("out.vcf.gz")).unwrap();
    let mut reader = vcf::io::Reader::new(BufReader::new(bgzf::io::Reader::new(vcf_file)));
    let header = reader.read_header().unwrap();
    let mut record = vcf::Record::default();
    assert!(reader.read_record(&mut record).unwrap() > 0);
    assert_eq!(record.reference_sequence_name(), "chrX");
    assert_eq!(usize::from(record.variant_start().unwrap().unwrap()), 5);
    let samples = record.samples();
    let truth_sample = samples.get_index(0).unwrap();
    let query_sample = samples.get_index(1).unwrap();
    for sample in [truth_sample, query_sample] {
        for (k, expected_v) in [
            ("BD", "TP"),
            ("BK", "gm"),
            ("BI", "tv"),
            ("BVT", "SNP"),
            ("BLT", "homalt"),
        ] {
            let val = sample.get(&header, k).unwrap().unwrap().unwrap();
            assert!(
                matches!(val, Value::String(ref s) if s == expected_v),
                "expected {k}={expected_v}, got {val:?}"
            );
        }
    }

    let _ = fs::remove_dir_all(&out_dir);
}

#[test]
fn happy_reference_numeric_and_chr_prefixed_contigs() {
    let fx = fixtures_dir().join("numeric_chrs");
    for (label, t, q, b, r) in [
        ("numeric", "truth.vcf", "query.vcf", "fp.bed", "test.fa"),
        (
            "chr_prefix",
            "chrtruth.vcf",
            "chrquery.vcf",
            "chrfp.bed",
            "chrtest.fa",
        ),
    ] {
        let out_dir = temp_out_dir(&format!("numeric_chrs_{label}"));
        let prefix = out_dir.join("out");

        let status = Command::new(env!("CARGO_BIN_EXE_happy-eval"))
            .args([
                "--truth",
                fx.join(t).to_str().unwrap(),
                "--query",
                fx.join(q).to_str().unwrap(),
                "--ref",
                fx.join(r).to_str().unwrap(),
                "--bed",
                fx.join(b).to_str().unwrap(),
                "-o",
                prefix.to_str().unwrap(),
                "--quiet",
            ])
            .status()
            .unwrap();
        assert!(status.success(), "case {label} failed");

        assert_summary_matches(
            &out_dir.join("out.summary.csv"),
            &fx.join("expected.summary.csv"),
            &[
                "TRUTH.TOTAL",
                "TRUTH.TP",
                "TRUTH.FN",
                "QUERY.TOTAL",
                "QUERY.FP",
                "QUERY.UNK",
                "FP.gt",
                "METRIC.Recall",
                "METRIC.Precision",
                "METRIC.Frac_NA",
                "TRUTH.TOTAL.TiTv_ratio",
                "QUERY.TOTAL.TiTv_ratio",
            ],
        );

        let _ = fs::remove_dir_all(&out_dir);
    }
}

#[test]
fn happy_reference_leftshifting_indels_and_subtypes() {
    let fx = fixtures_dir().join("leftshifting_example");
    let out_dir = temp_out_dir("leftshifting");
    let prefix = out_dir.join("out");

    let status = Command::new(env!("CARGO_BIN_EXE_happy-eval"))
        .args([
            "--truth",
            fx.join("truth.vcf").to_str().unwrap(),
            "--query",
            fx.join("query.vcf").to_str().unwrap(),
            "--ref",
            fx.join("ref.fa").to_str().unwrap(),
            "--preprocess-truth",
            "-o",
            prefix.to_str().unwrap(),
            "--quiet",
        ])
        .status()
        .unwrap();
    assert!(status.success());

    let actual = load_csv_by_keys(
        &out_dir.join("out.extended.csv"),
        &["Type", "Subtype", "Subset", "Filter"],
    );
    let expected = load_csv_by_keys(
        &fx.join("expected.extended.csv"),
        &["Type", "Subtype", "Subset", "Filter"],
    );

    // Verify overall SNP, overall INDEL, and every populated INDEL subtype bucket
    // matches hap.py's expected.extended.csv counts and metrics exactly!
    for (type_name, subtype) in [
        ("SNP", "*"),
        ("INDEL", "*"),
        ("INDEL", "D1_5"),
        ("INDEL", "D6_15"),
        ("INDEL", "D16_PLUS"),
        ("INDEL", "I1_5"),
        ("INDEL", "I6_15"),
    ] {
        for filter in ["ALL", "PASS"] {
            let key = vec![
                type_name.to_owned(),
                subtype.to_owned(),
                "*".to_owned(),
                filter.to_owned(),
            ];
            let exp = &expected[&key];
            let act = actual
                .get(&key)
                .unwrap_or_else(|| panic!("missing extended row {key:?}"));
            for col in [
                "TRUTH.TOTAL",
                "TRUTH.TP",
                "TRUTH.FN",
                "QUERY.TOTAL",
                "QUERY.TP",
                "QUERY.FP",
                "QUERY.UNK",
                "METRIC.Recall",
                "METRIC.Precision",
                "METRIC.F1_Score",
            ] {
                let e_f: f64 = exp[col].parse().unwrap();
                let a_f: f64 = act[col].parse().unwrap();
                assert!(
                    (e_f - a_f).abs() <= 1e-5,
                    "leftshifting {key:?} {col}: expected {e_f}, got {a_f}"
                );
            }
        }
    }

    let _ = fs::remove_dir_all(&out_dir);
}
