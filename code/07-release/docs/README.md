# Wen et al. 2024 (Science) developing-human-brain xQTL release — lab copy

> **Historical guide for Release 2.1.** Use [Release 3.1](release_3.1/README.md) for new work on GRCh38. It corrects two reversed splicing labels retained in 2.1 and 3.0. The instructions below, including `wen_coloc`, refer to 2.1.

Paper: Wen C, ..., Gandal MJ. "Cross-ancestry atlas of gene, isoform, and splicing regulation in the developing human brain."
Science 384(6698):eadh0829 (2024). doi:10.1126/science.adh0829. PMCID PMC12147038. Preprint 2023, so older lab paths say "Wen2023"/"WenGandal2023".
Code: https://github.com/gandallab/devBrain_xQTL . Public release: Synapse syn50897018 (login needed to download) and the GitHub release assets.

Path: `/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024/` (Respublica; group gandal_lab). Built 2026-11-25/26; release 2.0 (fill-in of the missing ALT-major variants) 2026-11-28; release 2.1 (corrections after an external
code review) 2026-12-01 (see CHANGELOG.md).

## TL;DR
- **Colocalisation with any GWAS is one command** (SuSiE-coloc against every fetal eQTL/isoQTL/sQTL panel): see
  `QUICKSTART_coloc.md`, or run `tools/wen_coloc/wen_coloc --help`.
- **`01-coloc-ready/`** holds one GRCh38, position-sorted, tabix-indexed table per QTL type x panel, with alleles, effect allele,
  SE, z, MAF, N and gene names. Use these for any lookup or coloc. Effect allele = the allele whose dosage the slope counts.
- **`00-original/`** holds the paper's own files, unchanged (Synapse file names where one exists). Their old paths under
  `globus/hoffman2_cindywen/isoform_twas/` still work: each is now a symlink to the file here.
- **Release 2.0 closes the coverage gap of the nominal tables.** The 2022 genotype pipeline had dropped every ALT-major variant (15-30% of common
  variants). Release 2.0 mapped the missing 1.38-1.46 M SNVs per genotype set with the paper's own samples, covariates and FastQTL settings and
  added them to `01-coloc-ready/` (v1 rows unchanged byte for byte). Common-SNV coverage went from 76-80% to 94-95%, and 363 of 395 brain-GWAS
  leads are now tested in the mixed panel (was 277). Permutation/eGene, conditional, SuSiE and TWAS-weight files are still the paper's (v1).
  See "Release 2.0 fill-in" below.
- **Release 2.1 corrects the coloc tool, the variant and intron annotation tables and the LD panels' coordinates, and flags unreliable HDBR
  genotypes.** `wen_coloc` v1.2 gives the QTL side
  the same lead-or-r2 >= 0.8-proxy evidence gate as the GWAS side (in v1.1 that gate could not see QTL variants absent from the GWAS or UKB) and
  applies the 0.5 overlap minimum to the GWAS side only. On SCZ PGC3 it computes posteriors for 11,993 pairs (v1.1: 10,887). For the 10,239
  features with a posterior in both versions, the median |change in PP.H4| is 3e-8; 8 change by more than 0.05 (largest 0.29) and one
  moves across 0.8 (0.797 -> 0.808). The LD panels' `.pvar` files now carry GRCh38 positions. `variants_*` flags and minus-strand intron coordinates are
  fixed. 298,065 variants at which the HDBR samples' genotypes are wrong are listed in `02-annotation/hdbr_genotype_flags.GRCh38.tsv.gz`
  (Known issue 8). No QTL estimate changed.

Terms: **eQTL** = gene expression QTL; **isoQTL** = transcript (isoform) usage/expression QTL; **sQTL** = intron-excision ratio QTL from LeafCutter;
**HCP** = hidden covariates (latent expression factors used as QTL covariates; the paper's tuned number per panel);
**nominal** = every variant-feature test in the +-1 Mb cis window; **perm** = one top variant per feature with permutation P;
**grp_perm** = permutation over all isoforms/introns of a gene; **mixed** = all ancestries pooled; **Tri1/Tri2** = first/second-trimester
donors (EUR only); **ALT-major** = a variant whose genome ALT allele has frequency > 0.5; **fill-in** = the release 2.0 associations for those variants.

## Panels
| QTL | panel | ancestry | N | HCP | genotypes | coloc-ready |
|---|---|---|---|---|---|---|
| eqtl | mixed | mixed | 629 | 90 | mixed | yes |
| eqtl | eur | EUR | 280 | 50 | eur | yes |
| eqtl | amr | AMR | 162 | 15 | amr | yes |
| eqtl | afr | AFR | 135 | 25 | afr | yes |
| eqtl | tri1 | EUR | 137 | 25 | eur | yes |
| eqtl | tri2 | EUR | 141 | 15 | eur | yes |
| eqtl | female | mixed | 297 | 50 | mixed | yes |
| eqtl | male | mixed | 332 | 50 | mixed | yes |
| isoqtl | mixed | mixed | 626 | 70 | mixed | yes |
| isoqtl | eur | EUR | 277 | 60 | eur | yes |
| isoqtl | amr | AMR | 162 | 15 | amr | yes |
| isoqtl | afr | AFR | 135 | 20 | afr | yes |
| isoqtl | tri1 | EUR | 136 | 35 | eur | yes |
| isoqtl | tri2 | EUR | 139 | 20 | eur | yes |
| sqtl | mixed | mixed | 640 | 40 | mixed | yes |
| sqtl | eur | EUR | 288 | 20 | eur | yes |
| sqtl | amr | AMR | 162 | 10 | amr | yes |
| sqtl | afr | AFR | 137 | 12 | afr | yes |
| sqtl | tri1 | EUR | 141 | 15 | eur | yes |
| sqtl | tri2 | EUR | 143 | 10 | eur | yes |
| sqtl | female | mixed | 305 | 20 | mixed | no (P only) |
| sqtl | male | mixed | 335 | 30 | mixed | no (P only) |

N = samples actually in the QTL model (VCF ∩ expression ∩ covariates, minus related samples and expression outliers); exact sample lists are in
`00_restricted/panel_samples/`. Full table: `02-annotation/panels.tsv`.

## Layout
```
00-original/<qtl>/<panel>/<kind>/   the paper's files, unchanged (213 files, 296 GB). kind = nominal | perm | grp_perm | conditional | susie | comparison
    nominal/<panel>_nominal_<qtl>_<H>HCP_all_assoc.txt.gz   all cis tests: pid sid dist npval slope fdr  (no alleles; slope counts hg19 VCF ALT)
    perm/<panel>_perm_<qtl>_<H>HCP_all_assoc.txt.gz         one row per feature (top variant), despite the 'all_assoc' name
    perm/sig_pheno*.txt                                     features significant at the paper's FDR
    susie/*_purity_filtered.txt.gz                          SuSiE credible sets (has ref/alt and z)
    conditional/conditional_top_variants.txt                QTLtools conditional independent signals
01-coloc-ready/<qtl>_<panel>.GRCh38.tsv.gz (+ .tbi)          harmonised tables, v1 + fill-in rows (see column dictionary)
01-coloc-ready/feature_min_p.<qtl>_<panel>.tsv.gz           per feature: minimum nominal P, its GRCh38 position, origin (v1/fillin), v1 minimum
02-annotation/
    panels.tsv                         one row per panel (N, HCP, ancestry, sample list, covariates)
    variants_<mixed|eur|amr|afr>.tsv.gz  every variant of each genotype panel: QTL-table ID, rsID, hg19 and GRCh38 position, alleles, effect allele, flags
    features_genes|isoforms|introns.tsv.gz   feature -> gene, symbol, biotype, hg19 and GRCh38 coordinates (GENCODE v33 / v33lift37)
    leafcutter_clusters_to_genes.txt, all.introns.tested.tsv   paper's sQTL annotation files
    untested_common_variants.GRCh38.tsv.gz   common (cohort AF 1-99%) variants still absent from >=1 panel after release 2.0, for proxy lookups
    hdbr_genotype_flags.GRCh38.tsv.gz        variants whose HDBR genotypes are wrong (allele frequency off by > 0.2 vs the other studies; Known issue 8)
    palindromic_swapped_snvs.tsv.gz          minus-strand palindromic SNVs whose REF/ALT labels are inverted or unverifiable (all coloc_usable FALSE)
03-twas-weights/
    fusion/gene_{eur,afr,amr}{,_rn}, fusion/gene_all_LDREF_rn   FUSION gene weights (WEIGHTS.tar.gz + .pos + WGTLIST + models_sum)
    predixcan/fetalBrain_geneWeights_predictDB.signfixed.db     corrected PrediXcan db (use this; the sign-inverted public .db was deleted 2026-11-29, see WARNING_*.txt)
    POINTER_isoTWAS_Wen2023.txt                                 where the isoform TWAS weights are and how to use them
04-supplementary/  ST1-ST7.xlsx (paper tables), data_S1-S9/ (Data S1-S9: purity-filtered SuSiE eQTL, Tri1/Tri2 cis-h2, module eQTL)
00_restricted/     individual-level or sample-level inputs (group gandal_lab only; never copy off Respublica)
    panel_samples/<qtl>_<panel>.samples.txt   ld_genotypes/<mixed|eur|amr|afr>.{pgen,pvar,psam}  (QTL genotypes; IDs and, since 2.1, POS in GRCh38)
    sample_qc/                                RNA-vs-genotype identity of all 654 BAMs; sample exclusions proposed for release 3.0
    sample_metadata/metadata_654.tsv          qtl_inputs_from_gandalNAS/ (covariate files restored from the NAS backup)
    ukb_eur20k_hg38/ukb_eur20k_hg38.afreq.gz  allele frequencies of the UKB EUR 20k LD panel (palindrome strand check)
tools/             wen_coloc (one-command SuSiE-coloc, v1.2; wen_coloc_v1.0/ holds only a README, code deleted 2026-11-29), env/ (conda env), hub_colocalization/ (pinned hub runner + PATCHES.md),
                   convert_wen_to_hub_schema.py, validate_coloc_ready.py
05-example-runs/   scz_pgc3_2021/ (wen_coloc v1.2 output for PGC3 SCZ EUR, all 20 panels, release 2.1) + comparison with the paper's coloc
                   and with the release 2.0 run;
                   archive_v1.1_scz_pgc3_2021/, archive_v1.0_scz_pgc3_2021/: README only (obsolete runs deleted 2026-11-29)
99-superseded/     DELETED_2026-11-29.tsv, DELETED_2026-12-02.tsv: superseded files deleted on those dates (release 1.2 files replaced in
                   2.0, the public PrediXcan db; release 2.0 files replaced in 2.1), with md5 and replacement for each; v2.0/: README only
docs/fillin_v2/    release 2.0 methods report and validation tables
docs/release_2.1/  release 2.1 review report: HDBR genotype forensics, genome-wide fill-in calibration, verification table
MANIFEST/          README.md, release_catalog.tsv, moves.tsv (old -> new path, inode), undo_moves.sh, v2_moves.tsv, v21_moves.tsv, md5_check_2.1.log,
                   MD5SUMS.00-original.txt, table_validation.tsv, github_release_assets.md5
FILES.tsv          every file in 00_restricted, 01-05 and 99 with size, md5 and one-line description;  MD5SUMS.txt  md5sum -c list
```

## Which file do I use?
| I want to... | Use |
|---|---|
| colocalise a GWAS with fetal-brain QTLs | `tools/wen_coloc/wen_coloc` (see QUICKSTART_coloc.md) |
| look up QTL effects for variants/genes/regions | `01-coloc-ready/<qtl>_<panel>.GRCh38.tsv.gz` with `tabix` (e.g. `tabix eqtl_mixed.GRCh38.tsv.gz 17:45000000-46000000`) |
| the list of significant e/iso/sGenes as in the paper | `00-original/<qtl>/<panel>/perm/sig_pheno*.txt` |
| fine-mapped QTL credible sets | `00-original/<qtl>/<panel>/susie/*_purity_filtered.txt.gz` |
| independent conditional signals | `00-original/<qtl>/<panel>/conditional/conditional_top_variants.txt` |
| TWAS | `03-twas-weights/` (FUSION gene weights; read the PrediXcan warning; isoTWAS pointer) |
| exactly what the paper released | `00-original/` (same bytes as the Hoffman2 originals; names match Synapse syn50897018) |

**Direct `tabix` lookups: keep only rows with `coloc_usable == TRUE`.** The other rows are inverted-allele indels, SNVs whose REF/ALT strings
swap between builds (some with inverted labels), rows without a finite SE and the P-only sex-specific sQTL tables; matching them to other data
by allele string can flip the sign. At variants in `02-annotation/hdbr_genotype_flags.GRCh38.tsv.gz`, effects in panels with HDBR samples are attenuated (Known issue 8).

## Column dictionary: `01-coloc-ready/<qtl>_<panel>.GRCh38.tsv.gz`
bgzip + tabix (`-s1 -b2 -e2 -S1`), sorted by GRCh38 position, header line first. One row per feature x variant cis test.
| column | meaning |
|---|---|
| chrom, pos | GRCh38 chromosome (no `chr`) and position |
| snp | GRCh38 `chrom:pos:REF:ALT` (genome reference orientation) |
| effect_allele | allele whose dosage `beta` counts (the QTL VCF ALT allele), written on the GRCh38 + strand |
| other_allele | the other allele |
| feature_id | eQTL: Ensembl gene (no version); isoQTL: GENCODE v33lift37 transcript ID; sQTL: LeafCutter intron `chr:start:end:cluster` (hg19 coordinates, as in the paper) |
| gene_symbol, ensg | gene symbol and Ensembl gene ID of the feature (sQTL: gene of the intron from `all.introns.tested.tsv`) |
| modality | eqtl / isoqtl / sqtl |
| beta | FastQTL slope (original string), per effect-allele dosage on the rank-normalised phenotype (so sdY = 1 before covariate adjustment) |
| se | |beta / z| (derived): a normal-equivalent SE, not the regression SE. It is larger than the regression SE when the residual df are small and P is tiny: with 100 df (the smallest panels) by 5%, 12%, 27% and 68% at P = 1e-5, 1e-10, 1e-20 and 1e-40; with 600 df by < 4% up to P = 1e-20 |
| z | sign(beta) x Phi^-1(1 - p/2) (derived from the FastQTL t-test P) |
| p_value | FastQTL nominal P (original string) |
| maf | minor-allele frequency in this panel's own QTL samples |
| n | panel sample size |
| dataset | `Wen2024_fetalbrain_<qtl>_<panel>` |
| variant_id | the variant ID used in the original tables (rsID, or `chrN:pos` with the hg38 position for variants without an rsID). Fill-in rows (release 2.0): `chrN:pos:REF:ALT` (GRCh38), which also marks a row as fill-in |
| rsid | rsID if known (fill-in rows: from the lab GRCh38 position-to-rsID map) |
| pos_hg19 | GRCh37 position (as in the original tables and genotypes) |
| tss_dist | FastQTL distance variant - feature start (hg19) |
| coloc_usable | FALSE for the inverted-allele indels, every SNV with `match = swapped` (see Known issue 2), rows without a finite SE, and the P-only sex-specific sQTL tables |

`feature_min_p.<qtl>_<panel>.tsv.gz`: feature_id, min_p, chrom, pos_hg38_of_min_p, origin_of_min_p (v1/fillin), min_p_v1 (release 1.2 value).
`02-annotation/variants_<panel>.tsv.gz`: sid (= variant_id above), snp, rsid, chr, pos_hg19, pos_hg38, ref_hg19, alt_hg19 (VCF alleles),
effect_allele/other_allele (GRCh38 strand), is_indel, indel_alleles_inverted (indels only, since 2.1), match (`same` = placed by the cohort's own hg38 record;
`lifted_chain` = placed by GRCh37->GRCh38 chain liftover with the GRCh38 REF base confirmed; `swapped` = REF/ALT strings inverted between
builds: indels, and minus-strand palindromic SNVs listed in `palindromic_swapped_snvs.tsv.gz`; `pos_only` = unusable), strand_flip_hg19_to_hg38 (True when the GRCh37 -> GRCh38 mapping is on the minus strand, so `ref_hg19`/`alt_hg19`
are the complements of the GRCh38 alleles; 508-605 variants per panel), alt_af_genotype_panel, in_ukb_ld, coloc_usable, origin (v1 / fillin; fill-in
variants have sid = `chrN:pos:REF:ALT`, match = `same`, REF/ALT = genome REF/ALT on both builds).

## Original tables (`00-original/`), in one line each
- nominal `*_all_assoc.txt.gz`: `pid sid dist npval slope fdr` (eQTL Tri1/Tri2: `T1/T2-all.chunks.txt.gz`, no header, `pid sid dist npval slope`;
  sex-specific sQTL: `phenotype_id variant_id pval_nominal`, no slope). No allele columns: **slope counts the hg19 VCF ALT allele**
  (verified by refitting 1,700 pairs from genotypes; see Known issues). Use `02-annotation/variants_<panel>.tsv.gz` to get alleles.
- perm `*_perm_*_all_assoc.txt.gz`: `pid nvar shape1 shape2 dummy sid dist npval slope ppval bpval qval pval_nominal_threshold` (one top variant per feature).
- SuSiE `*_purity_filtered.txt.gz`: `phenotype_id variant_id chr pos ref alt cs_id cs_index finemapped_region pip z cs_min_r2 cs_avg_r2 cs_size posterior_mean posterior_sd cs_log10bf` (hg19).

## Colocalisation method (what `wen_coloc` does)
- SuSiE-coloc (coloc 5.2.3, susieR 0.14.2) run through the hub colocalization runner (`tools/hub_colocalization`, mgandal/AgentIc-bioskills
  commit `a66a3c30973f`) with three opt-in patches described in `tools/hub_colocalization/PATCHES.md` (proposed upstream). `wen_coloc` only
  prepares inputs, runs every pair through the runner, and collects results; every runner check still runs for every pair.
- GWAS side: the user's GWAS (EUR), lifted to GRCh38 if needed (UCSC chain), INFO >= 0.7, MAF >= 0.01, matched to the UKB EUR 20k unrelated
  GRCh38 LD panel (`shared/biobank/UKBB/derived/app104375_ld_ref_eur20k_hg38/`) by position and allele set. LD = signed Pearson r of allele counts in those 20,000 people, missing calls mean-imputed
  (plink2 `--export Av`). The UKB hard-call panel has up to ~5% missing calls per variant; plink2's pairwise r is then not positive
  semidefinite, which the runner rejects.
- QTL side: every `coloc_usable` variant of the feature in the window (wen_coloc v1.2; v1.1 dropped QTL variants absent from the GWAS before
  the runner, so the QTL-side gate below could not see them). LD = signed Pearson r of mean-imputed allele counts in exactly that panel's QTL
  samples (`00_restricted/ld_genotypes`, `--keep` the panel's sample list), so mixed/AMR/AFR panels get ancestry-matched LD.
- Loci: significant GWAS SNPs (P < 5e-8) are grouped when their +-500 kb windows touch; each locus spans its first to last significant
  SNP +-500 kb, so every significant SNP has 500 kb of flank inside a tested window. A locus is split, at a gap >= 100 kb between significant
  SNPs, only when it would hold more than 6,000 GWAS SNPs; split loci can overlap (`overlaps_loci` in `loci.tsv`). MHC (chr6:25-35 Mb) and
  the chr8 inversion (chr8:8.1-11.9 Mb) are excluded; or give your own windows with `--loci`. Features tested: TSS (isoQTL: transcript start;
  sQTL: intron start) within 1 Mb of any significant SNP of the locus (a significant SNP lies in the feature's cis window) and minimum QTL
  P < 1e-5 inside the window. Each pair is analysed over the part of the locus window covered by that feature's cis-window variants
  (GWAS lead and proxy r2 defined within that span).
- Runner settings: L = 10, p1 = p2 = 1e-4, p12 = 5e-6 (sensitivity grid 1e-7 .. 1e-5), PP.H4 threshold 0.8, LD/z consistency s <= 0.05,
  >= 50 shared SNPs, min_overlap 0.5 applied to the GWAS side only (patch `min_overlap_traits`: at least half of the GWAS variants in the pair
  span must be in the QTL table; QTL-side coverage is judged by the evidence gate below), sdY = 1 for QTLs.
- Evidence gates (patch `association_gate`, both sides): the GWAS lead, or a retained SNP with r2 >= 0.8 to it in UKB EUR, must be in the
  shared variant set; likewise the QTL lead, or a shared SNP with r2 >= 0.8 to it in the panel's own QTL samples. The hub default (lead +
  >= 95% of the regional ABF weight) stopped 82.5% of SCZ pairs at the QTL gate (28,344 of 34,345) once v1.2 stopped pre-filtering the QTL
  table: two thirds kept the QTL lead but shared < 95% of its ABF weight, one third had a QTL lead absent from the GWAS or the SNP-only UKB panel (SNVs the
  GWAS lacks, indels) (decision of 2026-12-01, CHANGELOG). The GWAS side uses a
  proxy gate because about 5% of common SNVs are still untested in the panels (15-30% before release 2.0, when the default gate stopped 71% of
  pairs in a genome-wide SCZ test).
  Every pair reports `gwas_gate`, `gwas_lead_retained`, `gwas_best_proxy`, `gwas_best_proxy_r2`, `gwas_abf_mass_retained` and the same for the
  QTL side (`qtl_*`); posteriors with `gwas_lead_retained = FALSE` or `qtl_lead_retained = FALSE` rest on a proxy and should be described as such.
- Palindromic (A/T, C/G) SNPs (patch `verified_palindromes`) are kept only if strand-verified: MAF < 0.4 in UKB EUR, |GWAS EAF - UKB
  frequency of the same allele| < 0.1, and the opposite-strand reading at least 0.2 away (QTL alleles are hg38-FASTA confirmed); others are
  dropped. Only an effect-allele frequency column counts; a MAF column cannot verify strand. A GWAS file without an allele-frequency
  column keeps no palindromes (warning in run_report.md), which costs ~10-15% of the association evidence at a typical locus.
- Status per pair: `complete` (posterior computed), `review_required` (an evidence gate stopped inference; see `reason`), `unresolved` (SuSiE
  found no credible set on one side; not evidence for distinct signals), `failed` (usually: fewer than half of the GWAS variants in the pair span are in the QTL table).

## Release 2.0 fill-in (2026-11-28)
What was added: every common SNV that the 2022 pipeline dropped because its genome ALT allele is the major allele (the "coverage gap" of
releases 1.x), mapped in every panel with exactly the paper's model, and appended to the 22 coloc-ready tables.
- Genotypes: rebuilt from the cohort's TOPMed hg38 `merge.vcf.gz` (GT only, the same 654 samples) with the original variant QC re-applied
  per genotype set (duplicated positions removed; `--hwe 1e-6 --maf 0.01 --geno 0.05`) but with genome REF/ALT kept. Fill-in variants =
  SNVs that pass this QC, have genome ALT frequency >= 0.5 in the genotype set, are absent from v1, and map to the same chromosome on the plus
  strand of GRCh37 with an identical reference base. Counts: mixed 1,382,058; EUR 1,414,442; AMR 1,449,523; AFR 1,460,873.
  The rebuilt QC rejects no v1 variant except 1-2 per genotype set among sites whose hg38 and GRCh37 reference bases differ.
- Association: FastQTL nominal pass (`--window 1e6 --normal`) with the paper's binaries (FastQTL 2.184; GTEx fork for the trimester panels),
  phenotype beds, covariates/HCPs and sample lists (`00_restricted/panel_samples/`, which equal the paper's samples in all 22 panels; the four
  identity-problem samples of Known issue 5 are kept so v2 is a strict superset of v1). Nominal tests are independent per variant, so these rows
  are what a full re-run would give for the same variants.
- Effect allele for fill-in rows = genome ALT (the major allele at these sites); `variant_id` = `chrN:pos:REF:ALT` (GRCh38).
- Coverage: common SNVs tested per genotype set rose from 79/76/78/80% to 94/95/95/95% (mixed/EUR/AMR/AFR); 363 of 395 SCZ/BIP/MDD/ADHD/ASD
  GWAS leads are tested in the mixed panel (was 277) and 370 in EUR (was 270).
- Not changed (still the paper's, v1 coverage): permutation / eGene files, conditional signals, SuSiE credible sets, FUSION/PrediXcan/isoTWAS
  weights, and `00-original/`. Still untested: SNVs that do not lift to GRCh37 (~0.46 M), sites whose hg38 and GRCh37 reference bases differ,
  and duplicated positions (`02-annotation/untested_common_variants.GRCh38.tsv.gz`).
- Calibration (genome-wide, release 2.1 check of 5 tables): at MAF >= 0.05 fill-in rows match v1 rows of the same MAF (lambda_GC within
  0.015; P < 1e-5 rate 0.56-1.06x). At MAF 0.01-0.05 they carry more P < 1e-5 associations in 4 of 5 tables (1.4-2.6x; lambda_GC +0.04 in
  eqtl_mixed), so treat low-MAF fill-in associations with more caution (`docs/release_2.1/fillin_calibration_genome.tsv`).
- Methods report and validation tables: `docs/fillin_v2/`.

## Validation (2026-11-26; release 2.0 additions 2026-11-28)
- Release 2.0, before mapping: on chr22, the rebuilt pipeline reproduced every v1 association of all 22 panels exactly (same pair set; identical
  slope and P strings), and the rebuilt genotypes equal the v1 QTL genotypes at all 355,862 control sites.
- Release 2.0 tables: v1 rows are byte-identical to release 1.2 (md5 per chromosome, 22 x 22), fill-in row counts equal the expected
  sites x features within the cis window on every chromosome, no position carries both v1 and fill-in rows, and in sampled fill-in rows the
  effect allele is the GRCh38 ALT and REF equals the hg38 FASTA (100%).
- Release 2.0 effects: for strong fill-in associations, the sign agrees with sign(r) x z of the best-tagging v1 variant in the panel's own
  genotypes in 1,102 of 1,102 tests (22 panels); eQTL sign concordance with Walker 2019 fetal eQTLs is 99.6-99.7% for fill-in rows
  (v1 99.6%) and with MetaBrain adult cortex 92.1-93.8% (v1 93.3-95.1%).
- Tables: all 22 coloc-ready tables were checked against the originals (row balance; 100,000 random source rows found with identical P and
  slope strings; derived z/SE; effect allele vs the variant table and the hg19 VCF ALT; MAF vs the panel's own genotypes; tabix regions;
  and an independent refit from genotypes for eqtl/isoqtl/sqtl mixed and eqtl EUR, r = 1.0). All checks pass: `MANIFEST/table_validation.tsv`.
- Tool: synthetic tests (shared, distinct and null genes; lost lead; allele swaps; palindromic causal SNP) recover the simulated truth, and all
  nine test suites (the three original hub runner suites, one per runner patch, the QTL-side gate, and wen_coloc's prep and LD tests) pass on the
  installed tools (`docs/release_2.1/test_results.tsv`).
- Real data: PGC3 SCZ EUR (2021 public release, 67,390 cases / 94,015 controls), all 20 panels, release 2.1 tables and wen_coloc v1.2: 221 loci,
  34,345 locus x feature pairs; posteriors for 11,993 pairs at 184 of 215 loci with candidate features; 426 credible-set pairs with PP.H4 >= 0.8
  at 47 loci (92 genes). Of the paper's 1,308 SCZ coloc features, 195 have PP.H4 >= 0.8 (162 in the release 2.0 run). See
  `05-example-runs/scz_pgc3_2021/`, including the comparison with the paper's coloc.abf results and with the release 2.0 run.

## Known issues (read before interpreting results)
1. **Coverage gap (fixed in release 2.0 for the nominal / coloc-ready tables only).** The 2022 genotype pipeline (plink 1.9 without
   `--keep-allele-order`, then CrossMap to hg19) dropped every variant whose ALT allele is the major allele (15.6-19.8% of common SNVs).
   Release 2.0 added them to `01-coloc-ready/` (see above). They are still missing from `00-original/` (perm/eGene, conditional, SuSiE),
   from all TWAS weights, and from the paper's own analyses. The effect sign of every v1 variant was always correct.
2. **Indels with inverted alleles.** 58-63k ALT-major indels per panel survived liftover with REF/ALT strings swapped. Their slopes are correct
   for the allele labelled ALT in the VCF, but harmonising them to other data by allele string flips the sign. They are flagged
   (`indel_alleles_inverted`) and excluded from coloc (`coloc_usable = FALSE`). The 5.6-5.9k SNVs per panel with `match = swapped` are also
   `coloc_usable = FALSE`: 1,321-1,430 minus-strand palindromic SNVs, 454-553 of which have inverted labels by allele frequency (listed in
   `02-annotation/palindromic_swapped_snvs.tsv.gz`), and 4.3-4.5k plus-strand SNVs whose reference base differs between GRCh37 and GRCh38
   (labels correct; excluded conservatively). Up to release 2.0 these SNVs also carried `indel_alleles_inverted = True`.
3. **PrediXcan db:** the public file has inverted signs and no `extra` table, so MetaXcan cannot load it. Use
   `03-twas-weights/predixcan/fetalBrain_geneWeights_predictDB.signfixed.db` (alleles swapped, `extra` added, verified against the FUSION
   enet weights; see `WARNING_predixcan_db_sign_inverted.txt`). The public file itself was deleted here on 2026-11-29 (it remains a GitHub
   release asset). S-PrediXcan also needs a covariance file, which is not in the release.
   FUSION weights are correct as released.
4. **isoTWAS (Bhattacharya 2023, Wen2023 panel):** two allele-label conventions across models; use only with `counted_allele = "bim"`
   (`03-twas-weights/POINTER_isoTWAS_Wen2023.txt`).
5. **Sample identity:** four QTL samples do not match their own genotype or are contaminated (HSB289, HSB615, 1781, 11449). They are in
   the published QTLs and, deliberately, in the release 2.0 fill-in (so v2 is a strict superset of v1); drop them in any full re-map.
   A check of all 654 RNA BAMs against all 654 genotypes (release 2.1) found no other mismatch among QTL samples. Br1779 does not match
   its genotype but is in no QTL panel; the HDBR BAM `1707` is genotype `1707.1` and the Walker BAM `1707` is genotype `1707`, as the panels
   assume. Five Werling samples (HSB152, HSB568, HSB627, HSB425, HSB221) carry an estimated 10-20% foreign RNA. Details:
   `00_restricted/sample_qc/`.
6. **Sex-specific sQTL** tables: v1 rows have P only (no slope), so the tables are lookup-only and not used by `wen_coloc`. Fill-in rows
   carry slopes, but `coloc_usable` stays FALSE for the whole table. Release 1.x copies held every row of some variants twice (identical lines);
   release 2.0 keeps one copy (87,878,344 duplicate lines removed per table).
7. `perm` files named `*_all_assoc*` hold one top variant per feature, not all associations.
8. **HDBR genotype errors.** The HDBR chip genotypes (Illumina HumanOmni5, converted in 2020) carry systematic calling errors. In the
   imputation input, 10.4% of typed common SNVs differ in allele frequency by > 0.2 from the other studies, almost all at two-colour
   (Infinium II) probes and in every HDBR sample. Imputation corrected about a third and spread the rest to nearby imputed variants:
   2.3% of common EUR SNVs (3.0% AFR) are affected, mostly at HDBR imputation R2 < 0.9. HDBR samples are in every panel (6-14% of AMR,
   AFR and Tri2 samples, 20-37% of mixed, EUR and sex-specific panels, 68% of Tri1). At affected variants they add noise, not signal:
   in refits of eqtl_eur, HDBR-only slopes are 0.58x those of the other studies (1.06x at matched control variants), and lambda_GC and
   P < 1e-5 rates are lower than at other variants in every table checked. The 298,065 affected variants are in
   `02-annotation/hdbr_genotype_flags.GRCh38.tsv.gz`; evidence in `docs/release_2.1/`. Release 3.0 is to re-call HDBR from the raw
   IDATs (ArrayExpress E-MTAB-4843).


## Provenance
- `00-original/` files were moved (rename, same inode) on 2026-11-25 from the Globus mirror of Cindy Wen's Hoffman2 account
  (`/mnt/isilon/gandal_lab/globus/hoffman2_cindywen/isoform_twas/{eqtl_new,isoqtl_new,sqtl_new}/results/` and `TWAS/results/`); every old
  path is now a symlink here. Map: `MANIFEST/moves.tsv`; undo: `bash MANIFEST/undo_moves.sh`. 742 GB of these results had been restored
  from gandalNAS on 2026-11-21 (MD5-verified, `isoform_twas/RESTORE_gandalNAS_2026-11-21/`).
- Second copy: gandalNAS `/volume2/gandal_share2/hoffman2_backup/hoffman2_cindywen/isoform_twas_final_backup_from_h2/`.
  Public copies: Synapse syn50897018; GitHub gandallab/devBrain_xQTL releases (ST1-ST7, Data S1-S9, TWAS weights).
- Not here (pointers only): RNA-seq BAMs (`globus/hoffman2_cindywen/isoform_twas_final_backup_from_h2/star/`, 7.2 TB), imputed genotypes
  (`.../isoform_twas/genotype/all_data/isec_R2_greater_than_3/`), expression matrices, HCP sweeps and duplicate formats (still in the mirror).
- Checksums: `md5sum -c MD5SUMS.txt` from this folder (data folders); `MANIFEST/MD5SUMS.00-original.txt` for `00-original/`.
- Protection: the Isilon export ignores chmod write-bit removal, so files here stay group-writable. Integrity rests on these checksums and
  the daily Isilon snapshots (`/mnt/isilon/gandal_lab/.snapshot/gandal_lab_daily_*`); restore a damaged file from the newest snapshot.

## Rules
- Individual-level data (`00_restricted/`) stay on Respublica, group gandal_lab only.
- Do not edit files in place; this folder is the lab reference copy. Put derived results in your own project folder.
- Cite Wen et al. 2024 Science when using any of this.
