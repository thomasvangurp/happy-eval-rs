use std::fs::{self, File};
use std::io::{BufReader, Write};
use std::path::PathBuf;
use std::process::Command;

use noodles::bgzf;
use noodles::vcf;

const EXPECTED_SUMMARY_HEADER: &str = "Type,Filter,TRUTH.TOTAL,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK,FP.gt,FP.al,METRIC.Recall,METRIC.Precision,METRIC.Frac_NA,METRIC.F1_Score,TRUTH.TOTAL.TiTv_ratio,QUERY.TOTAL.TiTv_ratio,TRUTH.TOTAL.het_hom_ratio,QUERY.TOTAL.het_hom_ratio";

const EXPECTED_EXTENDED_HEADER: &str = "Type,Subtype,Subset,Filter,Genotype,QQ.Field,QQ,METRIC.Recall,METRIC.Precision,METRIC.Frac_NA,METRIC.F1_Score,FP.gt,FP.al,Subset.Size,Subset.IS_CONF.Size,Subset.Level,TRUTH.TOTAL,TRUTH.TOTAL.ti,TRUTH.TOTAL.tv,TRUTH.TOTAL.het,TRUTH.TOTAL.homalt,TRUTH.TOTAL.TiTv_ratio,TRUTH.TOTAL.het_hom_ratio,TRUTH.TP,TRUTH.TP.ti,TRUTH.TP.tv,TRUTH.TP.het,TRUTH.TP.homalt,TRUTH.TP.TiTv_ratio,TRUTH.TP.het_hom_ratio,TRUTH.FN,TRUTH.FN.ti,TRUTH.FN.tv,TRUTH.FN.het,TRUTH.FN.homalt,TRUTH.FN.TiTv_ratio,TRUTH.FN.het_hom_ratio,QUERY.TOTAL,QUERY.TOTAL.ti,QUERY.TOTAL.tv,QUERY.TOTAL.het,QUERY.TOTAL.homalt,QUERY.TOTAL.TiTv_ratio,QUERY.TOTAL.het_hom_ratio,QUERY.TP,QUERY.TP.ti,QUERY.TP.tv,QUERY.TP.het,QUERY.TP.homalt,QUERY.TP.TiTv_ratio,QUERY.TP.het_hom_ratio,QUERY.FP,QUERY.FP.ti,QUERY.FP.tv,QUERY.FP.het,QUERY.FP.homalt,QUERY.FP.TiTv_ratio,QUERY.FP.het_hom_ratio,QUERY.UNK,QUERY.UNK.ti,QUERY.UNK.tv,QUERY.UNK.het,QUERY.UNK.homalt,QUERY.UNK.TiTv_ratio,QUERY.UNK.het_hom_ratio";

fn test_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "happy_eval_integ_{name}_{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn cli_produces_exact_ga4gh_csvs_stratifications_and_bgzf_vcf() {
    let dir = test_dir("full_pipeline");

    // 40 bp reference with .fai index
    let fa_path = dir.join("ref.fa");
    let seq = "AACCTTGGAAACCCGGGTTTACGTACGTACGTACGTACGT";
    assert_eq!(seq.len(), 40);
    let fa_text = format!(">chr1\n{seq}\n");
    fs::write(&fa_path, &fa_text).unwrap();
    let fai_path = dir.join("ref.fa.fai");
    fs::write(&fai_path, "chr1\t40\t6\t40\t41\n").unwrap();

    // High-confidence BED covers [0, 30)
    let conf_bed = dir.join("conf.bed");
    fs::write(&conf_bed, "chr1\t0\t30\n").unwrap();

    // Stratification BED covers [0, 15) as "coding"
    let coding_bed = dir.join("coding.bed");
    fs::write(&coding_bed, "chr1\t0\t15\n").unwrap();
    let strat_tsv = dir.join("strats.tsv");
    fs::write(&strat_tsv, "coding\tcoding.bed\n").unwrap();

    // Truth VCF:
    //  pos 2 (0-based 1): A>G 0/1 (in CONF & coding) -> PASS TP
    //  pos 5 (0-based 4): T>C 0/1 (in CONF & coding) -> LowQual in query (ALL TP, PASS FN)
    //  pos 10 (0-based 9): A>C 0/1 (in CONF & coding) -> query calls 1/1 -> FP.gt
    //  pos 18 (0-based 17): G>A 0/1 (in CONF, outside coding) -> query calls G>T -> FP.al
    //  pos 22 (0-based 21): C>CT 1/1 (in CONF, outside coding) -> PASS TP INDEL
    let truth_vcf = dir.join("truth.vcf");
    fs::write(
        &truth_vcf,
        concat!(
            "##fileformat=VCFv4.2\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTRUTH\n",
            "chr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n",
            "chr1\t5\t.\tT\tC\t50\tPASS\t.\tGT\t0/1\n",
            "chr1\t10\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n",
            "chr1\t18\t.\tG\tA\t50\tPASS\t.\tGT\t0/1\n",
            "chr1\t22\t.\tC\tCT\t50\tPASS\t.\tGT\t1/1\n",
        ),
    )
    .unwrap();

    // Query VCF:
    //  pos 2: A>G PASS 0/1 -> TP
    //  pos 5: T>C LowQual 0/1 -> TP in ALL, omitted in PASS
    //  pos 10: A>C PASS 1/1 -> FP (BK=am -> FP.gt)
    //  pos 18: G>T PASS 0/1 -> FP (BK=lm -> FP.al)
    //  pos 22: C>CT PASS 1/1 -> TP INDEL
    //  pos 26: C>A PASS 0/1 -> pure FP in CONF
    //  pos 35: G>A PASS 0/1 -> UNK (outside CONF [0,30))
    let query_vcf = dir.join("query.vcf");
    fs::write(
        &query_vcf,
        concat!(
            "##fileformat=VCFv4.2\n",
            "##FILTER=<ID=LowQual,Description=\"Low quality\">\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tQUERY\n",
            "chr1\t2\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n",
            "chr1\t5\t.\tT\tC\t10\tLowQual\t.\tGT\t0/1\n",
            "chr1\t10\t.\tA\tC\t55\tPASS\t.\tGT\t1/1\n",
            "chr1\t18\t.\tG\tT\t55\tPASS\t.\tGT\t0/1\n",
            "chr1\t22\t.\tC\tCT\t60\tPASS\t.\tGT\t1/1\n",
            "chr1\t26\t.\tC\tA\t45\tPASS\t.\tGT\t0/1\n",
            "chr1\t35\t.\tG\tA\t50\tPASS\t.\tGT\t0/1\n",
        ),
    )
    .unwrap();

    let out_prefix = dir.join("out");
    let status = Command::new(env!("CARGO_BIN_EXE_happy-eval"))
        .args([
            "--truth",
            truth_vcf.to_str().unwrap(),
            "--query",
            query_vcf.to_str().unwrap(),
            "--ref",
            fa_path.to_str().unwrap(),
            "--bed",
            conf_bed.to_str().unwrap(),
            "--stratifications",
            strat_tsv.to_str().unwrap(),
            "--write-vcf",
            "-o",
            out_prefix.to_str().unwrap(),
            "--quiet",
        ])
        .status()
        .unwrap();
    assert!(status.success());

    // 1. Validate exact 18-column .summary.csv schema & numbers
    let summary_text = fs::read_to_string(dir.join("out.summary.csv")).unwrap();
    let mut lines = summary_text.lines();
    assert_eq!(lines.next().unwrap(), EXPECTED_SUMMARY_HEADER);
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split(',').collect()).collect();
    assert_eq!(rows.len(), 4);

    // Row 0: INDEL ALL -> 1 truth TP, 0 FN, 0 FP, 0 UNK
    assert_eq!(rows[0][0], "INDEL");
    assert_eq!(rows[0][1], "ALL");
    assert_eq!(&rows[0][2..10], &["1", "1", "0", "1", "0", "0", "0", "0"]);

    // Row 2: SNP ALL -> 4 truth (2 TP, 2 FN), 6 query (2 TP, 3 FP, 1 UNK), FP.gt=1, FP.al=1
    assert_eq!(rows[2][0], "SNP");
    assert_eq!(rows[2][1], "ALL");
    assert_eq!(&rows[2][2..10], &["4", "2", "2", "6", "3", "1", "1", "1"]);

    // Row 3: SNP PASS -> 4 truth (1 TP, 3 FN), 5 query (1 TP, 3 FP, 1 UNK), FP.gt=1, FP.al=1
    assert_eq!(rows[3][0], "SNP");
    assert_eq!(rows[3][1], "PASS");
    assert_eq!(&rows[3][2..10], &["4", "1", "3", "5", "3", "1", "1", "1"]);

    // 2. Validate exact 65-column .extended.csv schema & stratification rows
    let ext_text = fs::read_to_string(dir.join("out.extended.csv")).unwrap();
    let mut ext_lines = ext_text.lines();
    assert_eq!(ext_lines.next().unwrap(), EXPECTED_EXTENDED_HEADER);
    let coding_snp_all = ext_lines
        .find(|l| l.starts_with("SNP,*,coding,ALL,"))
        .expect("missing SNP,*,coding,ALL row");
    let cols: Vec<&str> = coding_snp_all.split(',').collect();
    assert_eq!(cols.len(), 65);
    assert_eq!(cols[11], "1"); // FP.gt = 1 inside coding
    assert_eq!(cols[12], "0"); // FP.al = 0 inside coding (pos 18 is outside coding)
    assert_eq!(cols[13], "15"); // Subset.Size = 15
    assert_eq!(cols[14], "15"); // Subset.IS_CONF.Size = 15

    // 3. Validate BGZF-compressed GA4GH annotated VCF can be read back via noodles::vcf + noodles::bgzf
    let vcf_file = File::open(dir.join("out.vcf.gz")).unwrap();
    let mut vcf_reader = vcf::io::Reader::new(BufReader::new(bgzf::io::Reader::new(vcf_file)));
    let header = vcf_reader.read_header().unwrap();
    let samples: Vec<&str> = header.sample_names().iter().map(String::as_str).collect();
    assert_eq!(samples, vec!["TRUTH", "QUERY"]);

    let mut record_count = 0usize;
    let mut saw_coding_tag = false;
    let mut record = vcf::Record::default();
    while vcf_reader.read_record(&mut record).unwrap() != 0 {
        record_count += 1;
        let info = record.info();
        let info_str = info.as_ref();
        if info_str.contains("coding") && info_str.contains("CONF") {
            saw_coding_tag = true;
        }
    }
    assert!(record_count >= 7);
    assert!(saw_coding_tag);

    // 4. Validate --json and --pass-only
    let out = Command::new(env!("CARGO_BIN_EXE_happy-eval"))
        .args([
            "--truth",
            truth_vcf.to_str().unwrap(),
            "--query",
            query_vcf.to_str().unwrap(),
            "--ref",
            fa_path.to_str().unwrap(),
            "--bed",
            conf_bed.to_str().unwrap(),
            "--pass-only",
            "--json",
        ])
        .output()
        .unwrap();
    assert!(out.status.success());
    let json: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    let arr = json.as_array().unwrap();
    assert_eq!(arr.len(), 2);
    assert_eq!(arr[0]["Type"], "INDEL");
    assert_eq!(arr[0]["Filter"], "PASS");
    assert_eq!(arr[1]["Type"], "SNP");
    assert_eq!(arr[1]["Filter"], "PASS");
    assert_eq!(arr[1]["FP.gt"], 1);
    assert_eq!(arr[1]["FP.al"], 1);
    assert_eq!(arr[1]["QUERY.UNK"], 1);

    // 5. Validate --region restricts evaluation
    let region_out = Command::new(env!("CARGO_BIN_EXE_happy-eval"))
        .args([
            "--truth",
            truth_vcf.to_str().unwrap(),
            "--query",
            query_vcf.to_str().unwrap(),
            "--ref",
            fa_path.to_str().unwrap(),
            "--region",
            "chr1:1-12",
            "--pass-only",
            "--json",
        ])
        .output()
        .unwrap();
    assert!(region_out.status.success());
    let rjson: serde_json::Value = serde_json::from_slice(&region_out.stdout).unwrap();
    assert_eq!(rjson[1]["TRUTH.TOTAL"], 3); // pos 2, 5, 10

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn cli_supports_targets_bed_filtering() {
    let dir = test_dir("targets_bed");
    let fa_path = dir.join("ref.fa");
    fs::write(&fa_path, ">chr1\nAAACCCGGGTTT\n").unwrap();

    let mut truth = File::create(dir.join("truth.vcf")).unwrap();
    writeln!(
        truth,
        "##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\nchr1\t2\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\nchr1\t10\t.\tT\tC\t50\tPASS\t.\tGT\t0/1"
    )
    .unwrap();
    fs::copy(dir.join("truth.vcf"), dir.join("query.vcf")).unwrap();
    fs::write(dir.join("targets.bed"), "chr1\t0\t5\n").unwrap();

    let out = Command::new(env!("CARGO_BIN_EXE_happy-eval"))
        .args([
            "--truth",
            dir.join("truth.vcf").to_str().unwrap(),
            "--query",
            dir.join("query.vcf").to_str().unwrap(),
            "--ref",
            fa_path.to_str().unwrap(),
            "--regions",
            dir.join("targets.bed").to_str().unwrap(),
            "--pass-only",
            "--json",
        ])
        .output()
        .unwrap();
    assert!(out.status.success());
    let json: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(json[1]["TRUTH.TOTAL"], 1);
    assert_eq!(json[1]["TRUTH.TP"], 1);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn annotated_vcf_emits_unpaired_unphased_hetalt_as_2_1() {
    let dir = test_dir("hetalt_gt_order");
    let fa_path = dir.join("ref.fa");
    fs::write(&fa_path, ">chr1\nAACCTTGGAAACCCGGGTTT\n").unwrap();
    fs::write(dir.join("ref.fa.fai"), "chr1\t20\t6\t20\t21\n").unwrap();

    // Truth has a paired hetalt at pos 3 (C -> A,G 1/2), nothing at pos 7 or pos 12
    let truth_vcf = dir.join("truth.vcf");
    fs::write(
        &truth_vcf,
        concat!(
            "##fileformat=VCFv4.2\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTRUTH\n",
            "chr1\t3\t.\tC\tA,G\t50\tPASS\t.\tGT\t1/2\n",
        ),
    )
    .unwrap();

    // Query has:
    //  pos 3: paired hetalt 1/2 -> stays A,G 1/2
    //  pos 7: unpaired unphased hetalt 1/2 (already sorted) -> emitted as A,T 2/1
    //  pos 10: unpaired unphased reversed-length hetalt C -> CTT,CT 1/2 -> sorted to CT,CTT 2/1
    //  pos 12: unpaired phased hetalt C -> A,T 1|2 -> stays A,T 1|2
    //  pos 14: unpaired phased reversed-length hetalt C -> CTT,CT 1|2 -> sorted to CT,CTT 2|1
    //  pos 16: unpaired unphased equal-length reversed-lex hetalt G -> ATT,ATC 2/1 -> sorted to ATC,ATT 2/1
    let query_vcf = dir.join("query.vcf");
    fs::write(
        &query_vcf,
        concat!(
            "##fileformat=VCFv4.2\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tQUERY\n",
            "chr1\t3\t.\tC\tA,G\t60\tPASS\t.\tGT\t1/2\n",
            "chr1\t7\t.\tG\tA,T\t55\tPASS\t.\tGT\t1/2\n",
            "chr1\t10\t.\tA\tATT,AT\t55\tPASS\t.\tGT\t1/2\n",
            "chr1\t12\t.\tC\tA,T\t55\tPASS\t.\tGT\t1|2\n",
            "chr1\t14\t.\tC\tCTT,CT\t55\tPASS\t.\tGT\t1|2\n",
            "chr1\t16\t.\tG\tGTT,GTC\t55\tPASS\t.\tGT\t2/1\n",
        ),
    )
    .unwrap();

    let out_prefix = dir.join("out");
    let status = Command::new(env!("CARGO_BIN_EXE_happy-eval"))
        .args([
            "--truth",
            truth_vcf.to_str().unwrap(),
            "--query",
            query_vcf.to_str().unwrap(),
            "--ref",
            fa_path.to_str().unwrap(),
            "--write-vcf",
            "-o",
            out_prefix.to_str().unwrap(),
            "--quiet",
        ])
        .status()
        .unwrap();
    assert!(status.success());

    let gz_file = File::open(dir.join("out.vcf.gz")).unwrap();
    let mut reader = bgzf::io::Reader::new(gz_file);
    let mut vcf_text = String::new();
    std::io::Read::read_to_string(&mut reader, &mut vcf_text).unwrap();

    let mut pos_to_alt_gt = std::collections::HashMap::new();
    for line in vcf_text.lines() {
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        let pos: u64 = cols[1].parse().unwrap();
        let alt = cols[4].to_owned();
        let query_gt = cols[10].split(':').next().unwrap().to_owned();
        pos_to_alt_gt.insert(pos, (alt, query_gt));
    }

    assert_eq!(pos_to_alt_gt.get(&3), Some(&("A,G".to_owned(), "1/2".to_owned())));
    assert_eq!(pos_to_alt_gt.get(&7), Some(&("A,T".to_owned(), "2/1".to_owned())));
    assert_eq!(pos_to_alt_gt.get(&10), Some(&("AT,ATT".to_owned(), "2/1".to_owned())));
    assert_eq!(pos_to_alt_gt.get(&12), Some(&("A,T".to_owned(), "1|2".to_owned())));
    assert_eq!(pos_to_alt_gt.get(&14), Some(&("CT,CTT".to_owned(), "2|1".to_owned())));
    assert_eq!(pos_to_alt_gt.get(&16), Some(&("GTC,GTT".to_owned(), "2/1".to_owned())));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn cli_squash_ploidy_handles_somatic_missing_gt_and_writes_sompy_stats_csv() {
    let dir = std::env::temp_dir().join(format!(
        "happy_eval_squash_cli_{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let fa_path = dir.join("ref.fa");
    fs::write(&fa_path, ">chr1\nAAACCCGGGTTTAAACCCGG\n").unwrap();

    // Sites-only somatic truth VCF (no sample columns)
    let truth_vcf = dir.join("truth.vcf");
    fs::write(
        &truth_vcf,
        concat!(
            "##fileformat=VCFv4.2\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
            "chr1\t2\t.\tA\tG\t.\tPASS\t.\n",
            "chr1\t6\t.\tC\tCA\t.\tPASS\t.\n",
            "chr1\t11\t.\tT\tC\t.\tPASS\t.\n",
        ),
    )
    .unwrap();

    // Strelka2-style somatic query VCF (no GT field on SNV, 1/1 on indel, 0/0 ignored, plus 1 FP)
    let query_vcf = dir.join("query.vcf");
    fs::write(
        &query_vcf,
        concat!(
            "##fileformat=VCFv4.2\n",
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\n",
            "chr1\t2\t.\tA\tG\t.\tPASS\t.\tDP\t55\n",
            "chr1\t6\t.\tC\tCA\t.\tPASS\t.\tGT:DP\t1/1:40\n",
            "chr1\t11\t.\tT\tC\t.\tPASS\t.\tGT:DP\t0/0:60\n",
            "chr1\t14\t.\tA\tT\t.\tPASS\t.\tDP\t35\n",
        ),
    )
    .unwrap();

    let out_prefix = dir.join("somatic_out");
    let status = Command::new(env!("CARGO_BIN_EXE_happy-eval"))
        .args([
            "--truth",
            truth_vcf.to_str().unwrap(),
            "--query",
            query_vcf.to_str().unwrap(),
            "--ref",
            fa_path.to_str().unwrap(),
            "--squash-ploidy",
            "-o",
            out_prefix.to_str().unwrap(),
            "--quiet",
        ])
        .status()
        .unwrap();
    assert!(status.success());

    let stats_csv = fs::read_to_string(dir.join("somatic_out.stats.csv")).unwrap();
    let lines: Vec<&str> = stats_csv.lines().collect();
    assert_eq!(lines.len(), 4);
    assert!(lines[0].starts_with(",type,total.truth,total.query,tp,fp,fn,unk,ambi,recall,"));
    assert!(lines[1].starts_with("0,indels,1,1,1,0,0,0,0,1.00000000,"));
    assert!(lines[2].starts_with("1,SNVs,2,2,1,1,1,0,0,0.50000000,"));
    assert!(lines[3].starts_with("2,records,3,3,2,1,1,0,0,0.66666667,"));

    let _ = fs::remove_dir_all(&dir);
}
