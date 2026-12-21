# QUICKSTART: colocalise any GWAS with the Wen 2024 fetal-brain QTLs

> **This command runs Release 2.1.** Its splicing inputs retain two reversed labels. For new analyses use the [3.1 guide](release_3.1/README.md). The current wrapper does not select the panel-specific donors and genotypes required by 3.1.

Runs on Respublica (log in to the login node, then submit; the tool itself submits SLURM jobs).

```bash
T=/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024/tools/wen_coloc/wen_coloc
G=/mnt/isilon/gandal_lab/shared/GWAS/01-reheadered-sumstats/SCZ_PGC3_2021.EUR_306011.OR.reheader.gz
$T --gwas $G --build GRCh37 --type cc --N 161405 --s 0.4175 --out /scr1/users/$USER/scz_wen_coloc
```
That's it (N = 67,390 cases + 94,015 controls; s = cases / N). When the jobs finish (`squeue -u $USER`), open `run_report.md`, then
`coloc_hits.tsv`. A finished example of exactly this run is in `05-example-runs/scz_pgc3_2021/`.
Write `--out` to your scratch or project space, not inside this release folder.

## Inputs
- `--gwas`: any EUR GWAS summary-statistics file (tab, comma or space separated; plain, gzip or bgzip under any file name). Needed: chromosome,
  position, effect allele, other allele, and BETA (or OR) with SE (or Z, or P). Column names are detected automatically for the
  lab's `shared/GWAS/01-reheadered-sumstats/` files, PGC daner/VCF-TSV, GWAS Catalog SSF, regenie/SAIGE/BOLT outputs.
  If detection fails, the error lists the columns it saw; add e.g. `--map chr=CHROM,pos=BP,ea=A1,oa=A2,beta=BETA,se=SE`.
  The first allele column (A1/EA/effect_allele/ALT) is taken as the effect allele: check this for your file.
  Include an effect-allele-frequency column if you have one (FRQ, EAF, freq, or daner FRQ_A_/FRQ_U_); it is needed to keep palindromic SNPs.
  A MAF column is used only for the MAF filter: it cannot verify strand.
- `--build`: GRCh37 (hg19) or GRCh38 (hg38) of the GWAS positions.
- `--type cc --s <cases/(cases+controls)>` for case-control (beta must be log OR; OR is converted), or `--type quant`.
- `--N`: GWAS sample size (for a meta-analysis of case-control cohorts, the summed effective N; s = 0.5 then).

## Options
- `--panels eqtl_mixed,isoqtl_mixed,sqtl_mixed` to restrict panels (default: all 20 coloc-ready panels; names in `02-annotation/panels.tsv`).
- `--loci my_loci.tsv` (tab-separated, header `chr start end` plus optional `locus` and `lead_pos`; GRCh38) to test chosen regions instead of every P < 5e-8 locus.
  The lead of each region is the smallest-P GWAS variant inside it (or the variant at `lead_pos` if given); regions without GWAS variants are skipped and counted in prep_report.json.
- `--feature-p 1e-4` to test weaker QTL features (default 1e-5); `--window 250000` for narrower windows (default 500 kb each side).
- `--local` runs in the current shell (only for a handful of loci).

## Outputs (in --out)
| file | contents |
|---|---|
| run_report.md | settings, counts, lead coverage per panel, status meanings |
| coloc_hits.tsv | credible-set pairs with PP.H4 >= 0.8 (status complete) |
| coloc_hits_by_gene.tsv | one row per locus x gene with a hit: panels, max PP.H4, whether every hit is proxy-based, max `hits_r2_ukb`, overlapping loci |
| coloc_all.tsv | every locus x panel x feature pair (one row per credible-set pair): status, reason, PP.H0-H4, CS lead SNPs (hit1 = GWAS, hit2 = QTL), `hits_r2_ukb` (UKB EUR r2 between hit1 and hit2), credible sets per side (`n_cs_gwas`, `n_cs_qtl`), p12 range where H4 >= 0.8, s (LD/z diagnostic) per side, GWAS gate columns (gwas_lead_retained, gwas_best_proxy, gwas_best_proxy_r2, gwas_abf_mass_retained). Added in v1.2, after the 39 v1.1 columns: `hits_r2_qtl_panel` (r2 of hit1-hit2 in the panel's own genotypes), `low_cs_lead_r2` (TRUE when either r2 < 0.5), `qtl_lead_variant` / `qtl_lead_shared` (is the QTL lead in the GWAS set), `gwas_region_lead` / `gwas_region_lead_in_ukb`, `gwas_locus_lead_in_span`, `region_start`/`region_end` (pair span), `qtl_variants_pair` / `qtl_variants_pair_shared`, `fraction_gwas` / `fraction_qtl` (share of each side's variants found in the other), `qtl_gate` / `qtl_best_proxy` / `qtl_best_proxy_r2` (QTL-side gate, as for the GWAS side) |
| review_required.tsv | pairs stopped by a runner gate, with the reason |
| coverage.tsv | per locus x panel: is the GWAS lead tested in the panel; best tested proxy and its r2 (UKB EUR) |
| loci.tsv, loci_status.tsv | loci tested: window, significant-SNP span (`sig_start`-`sig_end`), lead, SNP count, `overlaps_loci` |
| loci/<locus>/runs/<pair>/ | full hub-runner output per pair (run.json, harmonization.tsv, summary.tsv, sensitivity.tsv, aligned inputs) |

## Reading the results
- **complete + PP.H4 >= 0.8**: shared causal signal supported under the model; check `p12_pass_range` (robustness to the prior) and PP.H3.
- **complete with `gwas_lead_retained = FALSE`**: the GWAS lead is untested in the Wen panel (Known issue 1 in README.md) and the posterior
  rests on a retained proxy (`gwas_best_proxy`, r2 >= 0.8 in UKB EUR). Report such hits as proxy-based.
- **complete with `qtl_lead_retained = FALSE`**: the QTL lead is missing from the GWAS or the UKB LD panel (often an indel) and the posterior
  rests on a shared proxy (`qtl_best_proxy`, r2 >= 0.8 in the panel's own samples). Report such hits as proxy-based.
- **review_required**: no posterior was computed because an evidence gate failed: the GWAS lead is untested and has no r2 >= 0.8 proxy in
  the panel, or the QTL lead is missing from the GWAS / UKB LD panel and no shared SNP has r2 >= 0.8 to it in the panel's own samples
  (`qtl_lead_shared`, `qtl_best_proxy_r2`). This is not evidence against colocalisation. wen_coloc v1.1 could not detect the QTL-side case.
- **failed** with "Insufficient regional variant overlap": fewer than half of the GWAS variants in the pair span are in the QTL table
  (`fraction_gwas`). Such failures cluster in a few loci where the QTL tables lack many GWAS variants (SCZ example: see its README).
- Palindromic (A/T, C/G) SNPs are kept only when strand-verified (see run_report.md, section Palindromic SNPs). This needs an
  allele-frequency column in your GWAS file; without one, all palindromic SNPs are dropped and many more pairs become review_required.
- **complete + PP.H4 >= 0.8 with `low_cs_lead_r2` = TRUE**: the two credible-set leads are in weak LD (r2 < 0.5 in UKB EUR or in the QTL
  panel); inspect both credible sets (`loci/<locus>/runs/<pair>/`) before describing a shared variant.
- **unresolved**: SuSiE found no credible set for one trait (`n_cs_gwas` / `n_cs_qtl` say which). Not evidence for distinct variants. On the
  QTL side this is usually a weak QTL (|z| about 5 or less).
- Same gene in several panels (e.g. eqtl_mixed and eqtl_eur) are not independent replications; the panels share samples.

## Time and resources
One 1-CPU job per locus, all loci in parallel. Memory and time are set per locus from its number of GWAS SNPs: <= 3,000 SNPs 8 GB / 12 h,
<= 4,000 10 GB / 36 h, <= 6,500 16 GB / 48 h, more 24 GB / 48 h. Measured for PGC3 SCZ with all 20 panels (221 loci, 34,345 pairs), by tier:
- 8G/12h: 123 loci, median 22 min, longest 4.9 h, peak memory 5.3 GB
- 10G/36h: 65 loci, median 35 min, longest 12.0 h, peak memory 6.4 GB
- 16G/48h: 32 loci, median 99 min, longest 9.4 h, peak memory 11.2 GB
- 24G/48h: 1 locus, 2.6 h, peak memory 13.5 GB
Prep (GWAS liftover, UKB matching, loci) took about 18 min. With a free queue the run takes about as long as its slowest locus
(about 12 h here, for a locus with 862 panel x feature pairs); under a busy per-user CPU cap, loci start as slots free up.
Each run is independent: re-running needs a new --out directory.

## Method in one paragraph (for a Methods section)
Colocalisation used SuSiE-coloc (coloc 5.2.3, susieR 0.14.2) via the hub colocalization runner (commit a66a3c30973f, with the opt-in verified-palindrome, lead-or-proxy association-gate and per-trait overlap patches; wen_coloc v1.2). For each GWAS locus
(all P < 5e-8 variants within 1 Mb of each other grouped; window = first to last significant variant +-500 kb; MHC and chr8 inversion excluded), GWAS LD was computed in 20,000 unrelated UK Biobank EUR participants (GRCh38) and QTL LD from the genotypes of the same fetal-brain samples in
which each QTL panel was mapped (Wen et al. 2024), both as Pearson r of allele counts with missing calls mean-imputed. Features with
transcription start (or intron start) within 1 Mb of any significant GWAS variant of the locus and minimum QTL P < 1e-5 in the window were tested, each over the part of the locus window covered by the feature's cis-window variants. SuSiE was fitted
with L = 10 on the identical variant set for both traits; priors p1 = p2 = 1e-4, p12 = 5e-6 (sensitivity 1e-7 to 1e-5); PP.H4 >= 0.8 was
considered supportive. Pairs were not analysed if fewer than half of the GWAS variants in the pair span were present in the QTL data, if neither the QTL lead nor a
variant in LD with it (r2 >= 0.8 in the panel's QTL samples) was in the shared variant set, if neither the GWAS lead nor a variant in LD with
it (r2 >= 0.8, UKB EUR) was retained, or if LD/z consistency failed (estimated s > 0.05 or allele-switch candidates). Palindromic (A/T, C/G) SNPs
were retained only if strand could be verified: MAF < 0.4 in UKB EUR, GWAS effect-allele frequency within 0.1 of the UKB frequency of the
same allele and at least 0.2 from that of the other allele, with QTL alleles confirmed against the hg38 reference; other palindromic SNPs
were removed.
