# Release 2.1 review (2026-12-01)

An external code review of release 2.0 and wen_coloc v1.1 was checked item by item (item codes B1-B6 for code defects, F1-F3D for
forensic checks). The confirmed defects were fixed in release 2.1 (`../../CHANGELOG.md`). Defects that need a rebuild are described in
`release3_memo.md`.

| file | contents |
|---|---|
| remediation_report.md | what each review item found, what changed, and the verification numbers |
| verification_table.tsv | one row per review item: status, evidence, files, commits |
| release21_data_fixes.tsv | before/after counts of every 2.1 data fix |
| hdbr_genotype_forensics.md, hdbr_af_forensics.png | F1: the HDBR genotype errors (origin, scale, samples, propagation) |
| hdbr_site_summary.tsv, hdbr_chip_error_summary.tsv | F1 strata: anomaly rates by R2, typed status, palindrome, origin, MAF; chip-input vs post-imputation errors |
| hdbr_qtl_impact.tsv, calibration_hdbr_impact.png | effect of the HDBR errors on QTL estimates (refits with and without HDBR) and genome-wide calibration |
| fillin_calibration_genome.tsv | lambda_GC, fraction P < 1e-5 and P < 0.05 by table x origin (v1 / fill-in) x MAF bin x HDBR flag, all chromosomes |
| test_results.tsv | test suites of the installed wen_coloc v1.2 and hub runner, and the SCZ parity check against release 2.0 |
| qtl_gate_sensitivity.tsv | SCZ example with the hub-default QTL gate (lead + >= 95% ABF mass) instead of the release's proxy gate |
| f2_ld_pvar_check.tsv, f3a_p_zero.tsv | F2 (LD panel coordinates before the fix) and F3A (no P = 0 rows) checks |
| release3_memo.md | go/no-go memo for a full GRCh38 rebuild (release 3.0); not executed |

Sample-level results (identity of every RNA BAM, HDBR per-sample scores, proposed release 3.0 exclusions) are in
`../../00_restricted/sample_qc/`.
