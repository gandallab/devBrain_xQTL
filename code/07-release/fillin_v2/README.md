# Release 2.0 fill-in pipeline (ALT-major variants, nominal FastQTL)

Scripts that built the release 2.0 fill-in rows of `01-coloc-ready/` (see `docs/fillin_v2/fillin_v2_report.md` in the release).
Order: `s2_*` site QC per genotype set -> `s2b_relift.py` -> `s3_*` genotype VCFs (chr22 reproduction gate `s3_check22.py`,
`s4_gate*.sh`, `s4_compare.py`) -> `s5_nominal.sh` genome-wide FastQTL nominal pass -> `s6_validate.py` / `s6c_external.py`
-> `s7_*` release build (`s7_fill.py` rows, `s7_fmin.py` feature minima, `s7_variants.py`, `s7_ld.sh` LD panels,
`s7_untested.py`, `s7_validate.py`) -> `s8_cov.py` GWAS-lead coverage. Parameters: `fillin_recipe.tsv`; input paths: `paths.txt`.

Sample-ID lists used by these scripts (`keep_*.txt`, `keep654_merge.txt`, `rename654.txt`) are not in this public
repository; they are in the release tarball `docs/fillin_v2/scripts.tar.gz` (lab-restricted folder on Respublica).
Paths point to the Respublica scratch work directory `/scr1/users/gandalm/wen_fillin` used for the 2026-11-27/28 build.
