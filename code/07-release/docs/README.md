# Wen et al. 2024 (Science) developing-human-brain xQTL release — lab copy

Paper: Wen C, ..., Gandal MJ. "Cross-ancestry atlas of gene, isoform, and splicing regulation in the developing human brain."
Science 384(6698):eadh0829 (2024). doi:10.1126/science.adh0829. PMCID PMC12147038. Preprint 2023, so older lab paths say "Wen2023"/"WenGandal2023".
Code: https://github.com/gandallab/devBrain_xQTL . Public release: Synapse syn50897018 (login needed to download) and the GitHub release assets.

Path: `/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024/` (Respublica; group gandal_lab). Built 2026-11-25/26 (see CHANGELOG.md).

## TL;DR
- **Colocalisation with any GWAS is one command** (SuSiE-coloc against every fetal eQTL/isoQTL/sQTL panel): see
  `QUICKSTART_coloc.md`, or run `tools/wen_coloc/wen_coloc --help`.
- **`01-coloc-ready/`** holds one GRCh38, position-sorted, tabix-indexed table per QTL type x panel, with alleles, effect allele,
  SE, z, MAF, N and gene names. Use these for any lookup or coloc. Effect allele = the allele whose dosage the slope counts.
- **`00-original/`** holds the paper's own files, unchanged (Synapse file names where one exists). Their old paths under
  `globus/hoffman2_cindywen/isoform_twas/` still work: each is now a symlink to the file here.
- **Read "Known issues" before interpreting a negative result.** About 15-30% of common variants (the ALT-major ones) are missing
  from every panel. A GWAS lead that is missing can only colocalise through an LD proxy (r2 >= 0.8 in UKB EUR); without one, the coloc tool reports `review_required`.

Terms: **eQTL** = gene expression QTL; **isoQTL** = transcript (isoform) usage/expression QTL; **sQTL** = intron-excision ratio QTL from LeafCutter;
**HCP** = hidden covariates (latent expression factors used as QTL covariates; the paper's tuned number per panel);
**nominal** = every variant-feature test in the +-1 Mb cis window; **perm** = one top variant per feature with permutation P;
**grp_perm** = permutation over all isoforms/introns of a gene; **mixed** = all ancestries pooled; **Tri1/Tri2** = first/second-trimester
donors (EUR only); **ALT-major** = a variant whose genome ALT allele has frequency > 0.5.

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
01-coloc-ready/<qtl>_<panel>.GRCh38.tsv.gz (+ .tbi)          harmonised tables (see column dictionary)
01-coloc-ready/feature_min_p.<qtl>_<panel>.tsv.gz           per feature: minimum nominal P and its GRCh38 position
02-annotation/
    panels.tsv                         one row per panel (N, HCP, ancestry, sample list, covariates)
    variants_<mixed|eur|amr|afr>.tsv.gz  every variant of each genotype panel: QTL-table ID, rsID, hg19 and GRCh38 position, alleles, effect allele, flags
    features_genes|isoforms|introns.tsv.gz   feature -> gene, symbol, biotype, hg19 and GRCh38 coordinates (GENCODE v33 / v33lift37)
    leafcutter_clusters_to_genes.txt, all.introns.tested.tsv   paper's sQTL annotation files
    untested_common_variants.GRCh38.tsv.gz   common (cohort AF 1-99%) variants absent from >=1 panel, for proxy lookups
03-twas-weights/
    fusion/gene_{eur,afr,amr}{,_rn}, fusion/gene_all_LDREF_rn   FUSION gene weights (WEIGHTS.tar.gz + .pos + WGTLIST + models_sum)
    predixcan/fetalBrain_geneWeights_predictDB.signfixed.db     corrected PrediXcan db (use this; original .db kept, see WARNING_*.txt)
    POINTER_isoTWAS_Wen2023.txt                                 where the isoform TWAS weights are and how to use them
04-supplementary/  ST1-ST7.xlsx (paper tables), data_S1-S9/ (Data S1-S9: purity-filtered SuSiE eQTL, Tri1/Tri2 cis-h2, module eQTL)
00_restricted/     individual-level or sample-level inputs (group gandal_lab only; never copy off Respublica)
    panel_samples/<qtl>_<panel>.samples.txt   ld_genotypes/<mixed|eur|amr|afr>.{pgen,pvar,psam}  (QTL genotypes, IDs = GRCh38 chr:pos:REF:ALT)
    sample_metadata/metadata_654.tsv          qtl_inputs_from_gandalNAS/ (covariate files restored from the NAS backup)
    ukb_eur20k_hg38/ukb_eur20k_hg38.afreq.gz  allele frequencies of the UKB EUR 20k LD panel (palindrome strand check)
tools/             wen_coloc (one-command SuSiE-coloc; wen_coloc_v1.0/ = previous version), env/ (conda env), hub_colocalization/ (pinned hub runner + PATCHES.md),
                   convert_wen_to_hub_schema.py, validate_coloc_ready.py
05-example-runs/   scz_pgc3_2021/ (wen_coloc output for PGC3 SCZ EUR, all 20 panels) + comparison with the paper's coloc
MANIFEST/          release_catalog.tsv, moves.tsv (old -> new path, inode), undo_moves.sh, MD5SUMS.*, table_validation.tsv, github_release_assets.md5
FILES.tsv          every file in 01-05 and 00_restricted with size, md5 and one-line description;  MD5SUMS.txt  md5sum -c list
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
| beta | FastQTL slope (original string), per effect-allele dosage on the rank-normalised phenotype (so sdY = 1) |
| se | |beta / z| (derived) |
| z | sign(beta) x Phi^-1(1 - p/2) (derived from the FastQTL t-test P) |
| p_value | FastQTL nominal P (original string) |
| maf | minor-allele frequency in this panel's own QTL samples |
| n | panel sample size |
| dataset | `Wen2024_fetalbrain_<qtl>_<panel>` |
| variant_id | the variant ID used in the original tables (rsID, or `chrN:pos` with the hg38 position for variants without an rsID) |
| rsid | rsID if known |
| pos_hg19 | GRCh37 position (as in the original tables and genotypes) |
| tss_dist | FastQTL distance variant - feature start (hg19) |
| coloc_usable | FALSE for the inverted-allele indels, rows without a finite SE, and the P-only sex-specific sQTL tables |

`feature_min_p.<qtl>_<panel>.tsv.gz`: feature_id, min_p, chrom, pos_hg38_of_min_p.
`02-annotation/variants_<panel>.tsv.gz`: sid (= variant_id above), snp, rsid, chr, pos_hg19, pos_hg38, ref_hg19, alt_hg19 (VCF alleles),
effect_allele/other_allele (GRCh38 strand), is_indel, indel_alleles_inverted, match (`same` = placed by the cohort's own hg38 record;
`lifted_chain` = placed by GRCh37->GRCh38 chain liftover with the GRCh38 REF base confirmed; `swapped` = indel with inverted REF/ALT
strings; `pos_only` = unusable), strand_flip_hg19_to_hg38 (True when the GRCh37 -> GRCh38 mapping is on the minus strand, so `ref_hg19`/`alt_hg19`
are the complements of the GRCh38 alleles; 508-605 variants per panel), alt_af_genotype_panel, in_ukb_ld, coloc_usable.

## Original tables (`00-original/`), in one line each
- nominal `*_all_assoc.txt.gz`: `pid sid dist npval slope fdr` (eQTL Tri1/Tri2: `T1/T2-all.chunks.txt.gz`, no header, `pid sid dist npval slope`;
  sex-specific sQTL: `phenotype_id variant_id pval_nominal`, no slope). No allele columns: **slope counts the hg19 VCF ALT allele**
  (verified by refitting 1,700 pairs from genotypes; see Known issues). Use `02-annotation/variants_<panel>.tsv.gz` to get alleles.
- perm `*_perm_*_all_assoc.txt.gz`: `pid nvar shape1 shape2 dummy sid dist npval slope ppval bpval qval pval_nominal_threshold` (one top variant per feature).
- SuSiE `*_purity_filtered.txt.gz`: `phenotype_id variant_id chr pos ref alt cs_id cs_index finemapped_region pip z cs_min_r2 cs_avg_r2 cs_size posterior_mean posterior_sd cs_log10bf` (hg19).

## Colocalisation method (what `wen_coloc` does)
- SuSiE-coloc (coloc 5.2.3, susieR 0.14.2) run through the hub colocalization runner (`tools/hub_colocalization`, mgandal/AgentIc-bioskills
  commit `a66a3c30973f`) with two opt-in patches described in `tools/hub_colocalization/PATCHES.md` (proposed upstream). `wen_coloc` only
  prepares inputs, runs every pair through the runner, and collects results; every runner check still runs for every pair.
- GWAS side: the user's GWAS (EUR), lifted to GRCh38 if needed (UCSC chain), INFO >= 0.7, MAF >= 0.01, matched to the UKB EUR 20k unrelated
  GRCh38 LD panel (`shared/biobank/UKBB/derived/app104375_ld_ref_eur20k_hg38/`) by position and allele set. LD = signed Pearson r of allele counts in those 20,000 people, missing calls mean-imputed
  (plink2 `--export Av`). The UKB hard-call panel has up to ~5% missing calls per variant; plink2's pairwise r is then not positive
  semidefinite, which the runner rejects.
- QTL side: the coloc-ready table of each panel; LD = in-sample genotypes of exactly that panel's QTL samples (`00_restricted`), plink2
  `--r-unphased square bin ref-based`. Mixed/AMR/AFR panels therefore get ancestry-matched LD.
- Loci: significant GWAS SNPs (P < 5e-8) are grouped when their +-500 kb windows touch; each locus spans its first to last significant
  SNP +-500 kb, so every significant SNP has 500 kb of flank inside a tested window. A locus is split, at a gap >= 100 kb between significant
  SNPs, only when it would hold more than 6,000 GWAS SNPs; split loci can overlap (`overlaps_loci` in `loci.tsv`). MHC (chr6:25-35 Mb) and
  the chr8 inversion (chr8:8.1-11.9 Mb) are excluded; or give your own windows with `--loci`. Features tested: TSS (isoQTL: transcript start;
  sQTL: intron start) within 1 Mb of any significant SNP of the locus (a significant SNP lies in the feature's cis window) and minimum QTL
  P < 1e-5 inside the window. Each pair is analysed over the part of the locus window covered by that feature's cis-window variants
  (GWAS lead and proxy r2 defined within that span).
- Runner settings: L = 10, p1 = p2 = 1e-4, p12 = 5e-6 (sensitivity grid 1e-7 .. 1e-5), PP.H4 threshold 0.8, LD/z consistency s <= 0.05,
  >= 50 shared SNPs, min_overlap 0.5 (the panels lack 15-30% of common variants, so retention is ~0.6-0.85 by construction), sdY = 1 for QTLs.
- Evidence gates. QTL side (hub default): the QTL lead and >= 95% of the QTL's regional ABF weight must survive harmonisation.
  GWAS side (patch `association_gate`): the GWAS lead, or a retained SNP with r2 >= 0.8 to it in UKB EUR, must survive. The GWAS side cannot
  use the default gate because the ALT-major variants are missing from every panel: with it, 71% of pairs stopped in a genome-wide SCZ test.
  Every pair reports `gwas_gate`, `gwas_lead_retained`, `gwas_best_proxy`, `gwas_best_proxy_r2` and `gwas_abf_mass_retained`; posteriors with
  `gwas_lead_retained = FALSE` rest on a proxy and should be described as such.
- Palindromic (A/T, C/G) SNPs (patch `verified_palindromes`) are kept only if strand-verified: MAF < 0.4 in UKB EUR and |GWAS EAF - UKB
  frequency of the same allele| < 0.1 (QTL alleles are hg38-FASTA confirmed); others are dropped. A GWAS file without an allele-frequency
  column keeps no palindromes (warning in run_report.md), which costs ~10-15% of the association evidence at a typical locus.
- Status per pair: `complete` (posterior computed), `review_required` (an evidence gate stopped inference; see `reason`), `unresolved` (SuSiE
  found no credible set on one side; not evidence for distinct signals), `failed` (usually < 50% variant overlap).

## Validation (2026-11-26)
- Tables: all 22 coloc-ready tables were checked against the originals (row balance; 100,000 random source rows found with identical P and
  slope strings; derived z/SE; effect allele vs the variant table and the hg19 VCF ALT; MAF vs the panel's own genotypes; tabix regions;
  and an independent refit from genotypes for eqtl/isoqtl/sqtl mixed and eqtl EUR, r = 1.0). All checks pass: `MANIFEST/table_validation.tsv`.
- Tool: synthetic tests (shared, distinct and null genes; lost lead; allele swaps; palindromic causal SNP) recover the simulated truth, and the
  five hub runner test suites pass with both patches.
- Real data: PGC3 SCZ EUR (2021 public release, 67,390 cases / 94,015 controls), all 20 panels: 221 loci, 26,564 locus x feature pairs;
  posteriors for 9,332 pairs at 176 of 211 loci with candidate features; 318 credible-set pairs with PP.H4 >= 0.8 at 46 loci (75 genes).
  See `05-example-runs/scz_pgc3_2021/`, including the comparison with the paper's coloc.abf results.

## Known issues (read before interpreting results)
1. **Coverage gap (important).** The 2022 genotype pipeline (plink 1.9 without `--keep-allele-order`, then CrossMap to hg19) dropped every
   variant whose ALT allele is the major allele. About 15.6% of common SNVs (mixed panel; 15.7-19.8% per ancestry) and ~29% of HapMap3 SNPs
   are absent from every QTL table and weight set; 30% of 395 SCZ/BIP/MDD/ADHD/ASD GWAS leads are untested, and 14% have no tested proxy
   at r2 >= 0.8. A negative coloc at a locus whose lead is missing is uninformative. `wen_coloc` reports lead coverage per locus, uses an
   r2 >= 0.8 proxy when the GWAS lead is untested, and returns `review_required` when there is none;
   `02-annotation/untested_common_variants.GRCh38.tsv.gz` lists the missing variants.
   The effect sign of every variant that *is* present is correct. Fix requires re-mapping the QTLs from `merge.vcf.gz` (not done).
2. **Indels with inverted alleles.** 64-69k ALT-major indels per panel survived liftover with REF/ALT strings swapped. Their slopes are correct
   for the allele labelled ALT in the VCF, but harmonising them to other data by allele string flips the sign. They are flagged
   (`indel_alleles_inverted`) and excluded from coloc (`coloc_usable = FALSE`).
3. **PrediXcan db:** the public file has inverted signs and no `extra` table, so MetaXcan cannot load it. Use
   `03-twas-weights/predixcan/fetalBrain_geneWeights_predictDB.signfixed.db` (alleles swapped, `extra` added, verified against the FUSION
   enet weights; see `WARNING_predixcan_db_sign_inverted.txt`). S-PrediXcan also needs a covariance file, which is not in the release.
   FUSION weights are correct as released.
4. **isoTWAS (Bhattacharya 2023, Wen2023 panel):** two allele-label conventions across models; use only with `counted_allele = "bim"`
   (`03-twas-weights/POINTER_isoTWAS_Wen2023.txt`).
5. **Sample identity:** four QTL samples do not match their own genotype or are contaminated (HSB289, HSB615, 1781, 11449). They are in
   the published QTLs; drop them if the QTLs are ever re-mapped.
6. **Sex-specific sQTL** tables have P only (no slope), so they are lookup-only and not used by `wen_coloc`.
7. `perm` files named `*_all_assoc*` hold one top variant per feature, not all associations.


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
