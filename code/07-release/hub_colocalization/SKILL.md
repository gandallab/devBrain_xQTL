---
name: colocalization
description: Test whether two or more traits share a causal variant at a locus using Bayesian colocalization (coloc.abf, coloc.susie, HyPrColoc, moloc, eCAVIAR, SMR/HEIDI, PWCoCo, SharePro). Use when integrating GWAS with eQTL/sQTL/pQTL/mQTL, distinguishing shared causal variants from LD-driven coincidence, handling allelic heterogeneity, choosing between single-causal vs multi-causal methods, picking PP.H4 thresholds, running sensitivity over p12, or harmonising summary statistics for colocalization.
tool_type: r
primary_tool: coloc
---

## Runnable two-trait workflow

Use the hub-authored [CLI runner](references/runner.md) for reproducible one-region
GWAS–QTL or GWAS–GWAS analysis with `coloc.abf` or `coloc.susie`. It validates
canonical summary-statistic TSVs, harmonizes alleles, checks separate signed LD
for each trait, runs LD diagnostics, and writes H0–H4, a p12 sensitivity grid,
native R objects, and a versioned/checksummed QC record. Failed diagnostics and
missing credible sets have explicit statuses. Read the input contract before use.
Duplicate headers and aliases of a normalized variant are rejected. Loss of a
lead variant or substantial original marginal association evidence requires
review even when most SNPs remain. Aligned exports contain canonical values
and recomputed z-scores; unharmonized extra columns are omitted.

**UKBB LD:** the lab's UK Biobank LD panels are obtained through the
[SBayesRC GitHub Resources section](https://github.com/zhilizheng/SBayesRC#resources).
See [LD reference panels](references/ld-reference-panels.md) for ancestry choices,
provenance, and the required conversion from block eigendecompositions to signed
correlations. Raw SBayesRC binaries are not direct coloc inputs.

The runner implements ABF and SuSiE only; other methods below are guidance.
Its regression suite uses synthetic shared, distinct, and multiple-signal loci;
real-cohort and downloaded-reference validation remain separate.

## Version Compatibility

Reference examples tested with: coloc 5.2.3+, susieR 0.12.35+, hyprcoloc 1.0+ (GitHub jrs95/hyprcoloc), SMR 1.3.1+ (CLI, cnsgenomics.com), eCAVIAR 2.2+ (compiled from caviar/eCAVIAR repo), PWCoCo 1.0+ (jwr-git/pwcoco), moloc 0.1+ (clagiamba/moloc), SharePro_coloc 7.0+ (zhwm/SharePro_coloc), R >= 4.1.

Before using code patterns, verify installed versions match. If versions differ:
- R: `packageVersion('coloc')`; check `?coloc.abf`, `?coloc.susie`, `?runsusie`
- CLI: `smr --version`, `pwcoco --help`, `sharepro_coloc.py --help`

If code throws AttributeError, NULL list elements, or `Error in coloc.abf: dataset must have...`, introspect the installed package signature and adapt the example rather than retrying.

Runner check (2026-11-25): synthetic ABF/SuSiE regression cases pass with coloc 5.2.3 and susieR 0.16.5. These checks do not establish real-cohort accuracy or validate a UKBB reference conversion.

Hub check (2026-10-15): the four coloc/susieR examples and `regional_plots.R` run with coloc 5.2.3, susieR 0.14.2, R 4.6.1. HyPrColoc, moloc, eCAVIAR, SMR and PWCoCo arguments below were checked against their source or documentation, not run.

# Colocalization Analysis

## Which Hub Skill

- **One trait: which variants are causal (credible sets, PIPs).** Use `fine-mapping` (`pipelines/`). It is a pure-Python ABF / SuSiE / SuSiE-inf fine-mapper and does not test whether two traits share a variant.
- **Two or more traits: do they share a causal variant** (GWAS vs eQTL/sQTL/pQTL/mQTL, or GWAS vs GWAS)? Use this skill. For coloc.susie, run SuSiE here with the R reference implementation (`susieR::susie_rss` through `coloc::runsusie`). `coloc.susie()` reads susieR fit objects (per-effect `lbf_variable` and credible sets, keyed by SNP ID), so `fine-mapping` output cannot be passed to it.
- `post-gwas-pipeline` (`lab/`) Stage 5 uses this skill for method choice and defaults. Downstream: `mendelian-randomisation` (MR on coloc-supported instruments), `locus-to-gene-mapper`, `isotwas-run-sop` (TWAS).

**"Test whether my GWAS signal and an eQTL share the same causal variant"** -> Compute Bayesian posterior probabilities over five hypotheses (H0 neither, H1 trait-1-only, H2 trait-2-only, H3 distinct causal variants, H4 shared causal variant) to discriminate true causal overlap from LD-driven coincidence, then run sensitivity analysis over the p12 prior.

- R (single-causal, fastest): `coloc::coloc.abf(dataset1, dataset2, p12=5e-6)` -> `coloc::sensitivity(res, 'H4 > 0.75')`
- R (multi-causal, needs signed LD aligned to the betas' effect alleles): `runsusie(d1)` -> `runsusie(d2)` -> `coloc.susie(s1, s2, p12=5e-6)` -> per-credible-set PP
- R (many traits, single-causal cluster): `hyprcoloc::hyprcoloc(effect.est = betas_mat, effect.se = ses_mat, trait.names = ..., snp.id = ...)` -> trait clusters
- CLI (causality vs linkage): `smr --bfile ref --gwas-summary g.ma --beqtl-summary eqtl --out smr` (`eqtl` = prefix of eqtl.besd/.esi/.epi) -> SMR p + HEIDI p
- CLI (allelic heterogeneity): eCAVIAR `eCAVIAR -l ld1 -l ld2 -z z1 -z z2 -o out -c 2` -> CLPP per SNP
- CLI (conditional): PWCoCo conditions on each independent signal via GCTA-COJO then runs pairwise coloc.abf

## Algorithmic Taxonomy

| Method | Model | Inputs | Output | Strength | Fails when |
|--------|-------|--------|--------|----------|------------|
| coloc.abf (Giambartolomei 2014) | Single causal variant per locus; Bayesian ABF | beta+varbeta or p+MAF; sample sizes; type/s/sdY | PP.H0-H4 | Fast (~1s/locus), no LD required, mature, widely-cited | 2+ causal variants in moderate LD -> PP.H3 inflates spuriously; assumes a single causal per trait |
| coloc.susie (Wallace 2021) | Multi-causal via SuSiE; per-credible-set pairwise coloc | Summary stats + ancestry-matched signed LD matrix, signs relative to the same effect alleles as the betas | PP.H4 per (CS1, CS2) pair | Handles allelic heterogeneity; principled CS framework | Sensitive to LD-mismatch and allele-coding mismatch between z and LD; sample-size-LD mismatch -> spurious credible sets; needs in-sample or matched LD |
| SMR + HEIDI (Zhu 2016) | Tests pleiotropy (one variant -> both traits) vs linkage (two variants in LD) | GWAS .ma; eQTL BESD (.besd/.esi/.epi); LD reference (plink bfile) | SMR p (significance) + HEIDI p (null = shared causal) | Distinguishes shared-causal from linkage at a top SNP; standard for eQTLGen / GTEx integration | Fails to discriminate when LD between causal SNPs > 0.7 (HEIDI loses power); HEIDI is skipped below `--heidi-min-m` (default 3) SNPs and uses at most `--heidi-max-m` (default 20), so few SNPs means little power |
| eCAVIAR / CLPP (Hormozdiari 2016) | Fine-mapping-aware; computes Colocalization Posterior Probability per SNP | Z-scores; LD matrices per trait | CLPP per SNP; per-locus sum | Handles allelic heterogeneity natively; per-SNP resolution | Computationally heavy at -c > 3 causal variants; CLPP thresholds debated (0.01 vs 0.1) |
| PWCoCo (Robinson 2022) | Pairwise conditional via GCTA-COJO conditioning | Summary stats + individual-level LD bfile | Per-conditional-signal coloc.abf results | Cleanly handles AH at top GWAS hit + secondary signals | Needs individual-level reference; sensitive to COJO collinearity threshold |
| moloc (Giambartolomei 2018) | Multi-trait extension of coloc.abf (3-5 traits) | Per-trait summary stats | 15 (3-trait) / 52 (4-trait) / 203 (5-trait) hypothesis PPs | First principled multi-omic coloc | Hypothesis count = Bell number B(k+1) explodes; >= 6 traits computationally infeasible; minimally updated since 2019 |
| HyPrColoc (Foley 2021) | Many-trait cluster-based; iterative branch-and-bound under single-causal | Beta + SE matrices SNPs x traits (same effect allele in every column); trait correlation if samples overlap | Trait clusters sharing a causal variant | Scales to 50+ traits; identifies cluster substructure | Inherits single-causal assumption from coloc.abf; clusters can fragment under AH |
| SharePro_coloc (Zhang 2024) | Variational effect-group joint model | Beta + SE; LD per ancestry | Effect-group level PP | Handles multiple causal signals jointly; faster than coloc.susie at scale | Newer (2024); benchmarks evolving; trickier installation |
| Pullin & Wallace 2025 variant-specific priors | Function-aware p12 (e.g. up-weight coding/promoter SNPs) | Same as coloc.abf + per-SNP prior weights | PP.H0-H4 with non-uniform prior | Improves discovery when functional annotation is informative | Annotation choice is a methodological lever; report sensitivity |

Methodology evolves; verify the current Open Targets Genetics, eQTL Catalogue, and FinnGen colocalization pipelines before locking parameters. Upstream states that Open Targets uses coloc.abf at PP.H4 >= 0.75 with p12 = 1e-5 and FinnGen uses coloc.susie at PP.H4 >= 0.8 with in-sample LD. The hub has not re-checked these pipeline settings; cite the pipeline's own documentation, not this line.

## Decision Tree by Scenario

| Scenario | Recommended method | Why |
|----------|---------------------|-----|
| GWAS + single-tissue eQTL, top GWAS variant looks single-signal | coloc.abf + sensitivity() | Fast, no LD needed, well-validated; single-causal assumption typically holds at clean loci |
| GWAS + eQTL, conditional analysis shows 2+ independent signals | coloc.susie OR PWCoCo | Multi-causal handling; coloc.susie if summary-stats LD available, PWCoCo if individual-level reference accessible |
| GWAS + multi-tissue eQTL (e.g. all 49 GTEx tissues) | coloc.abf per tissue + HyPrColoc across tissues | Per-tissue PP.H4 measures shared-variant support; HyPrColoc identifies clusters, without establishing causal tissue |
| GWAS + eQTL + sQTL + mQTL (3-5 omics) | moloc (k <= 5) OR HyPrColoc | moloc gives explicit hypothesis posterior; HyPrColoc scales but loses hypothesis structure |
| Many GWAS traits at one locus (pleiotropic hub) | HyPrColoc | Designed for many-trait clustering; coloc.abf pairwise scales as k^2 |
| Top SNP has only modest GWAS p; is it the same causal as eQTL? | SMR + HEIDI | SMR tests pleiotropy/causality; HEIDI rejects shared-causal -> linkage |
| Want per-SNP credibility under allelic heterogeneity | eCAVIAR (CLPP) | Per-SNP CLPP integrates fine-mapping with coloc |
| MHC / HLA region (chr6:25-35 Mb) | HLA-coloc (Butler-Laporte 2024) OR exclude MHC | Long-range LD breaks single-causal assumption; standard PP.H4 not interpretable |
| Trans-eQTL / GWAS pair | coloc.abf with p12 lowered to 1e-6 (below the 5e-6 baseline) | Shared causality is rarer still for trans; the 1e-5 package default already over-favours H4 for cis (Wallace 2020) |
| Ancestry-mismatched GWAS vs eQTL | ancestry-matched coloc.susie OR coloc_SuSiEx | LD differs across ancestries; using EUR LD on AFR z-scores produces spurious credible sets |
| Weak QTL association evidence | Report full posterior and power limitations | No universal N cutoff; low H4 alone is not distinct-signal evidence |

## Per-Method Failure Modes

### coloc.abf -- PP.H3 inflation under multiple causal variants

**Trigger:** Locus has 2+ independent causal signals in moderate LD (r2 ~ 0.3-0.6).

**Mechanism:** The single-causal-variant assumption forces the model to allocate posterior mass to H3 (distinct causal variants) whenever the per-SNP Bayes factors for the two top SNPs do not align.

**Symptom:** Visual co-localization in LocusZoom looks convincing, but `result$summary['PP.H3.abf']` dominates over PP.H4; sensitivity() shows PP.H4 stays low across the entire p12 grid.

**Fix:** Run coloc.susie (or eCAVIAR or PWCoCo) to allow multiple causal variants. Multiple credible sets with a shared pair can support allelic heterogeneity, conditional on model fit, LD and variant coverage.

### coloc.susie -- LD reference mismatch

**Trigger:** Z-scores from GWAS / eQTL of one ancestry, LD matrix from 1000 Genomes EUR (or any non-matched reference). Or: LD signs computed for a different allele than the summary statistics' effect allele at some SNPs (PLINK 1.9 resets A1 to the minor allele unless `--keep-allele-order`; PLINK 2 `--r-[un]phased` signs r by the major allele unless `ref-based`).

**Mechanism:** SuSiE-RSS models z | R ~ N(R b, R), so z and R must describe the same alleles in the same population. A sign mismatch at one SNP makes its z incompatible with its neighbours; ancestry or sample-size mismatch does the same more diffusely. SuSiE responds with spurious credible sets that include the mismatched SNPs, or stops with "The estimated prior variance is unreasonably large".

**Symptom:** `susieR::estimate_s_rss(z, R, n)` returns a large s (the susieR docs call it lambda in the diagnostic vignette: 0 means consistent, larger means more inconsistent); `susieR::kriging_rss(z, R, n)$conditional_dist` flags SNPs with `logLR > 2` and `abs(z) > 2` (susieR's possible-allele-switch rule); credible sets are oddly large (50+ SNPs) or include SNPs distant in LD from the lead.

**Fix:** Use in-sample LD when at all possible (per-cohort PLINK 1.9 `--r square --keep-allele-order`, or PLINK 2 `--r-unphased square ref-based`). If reference must be external, match ancestry (for example UKBB via SBayesRC, or 1000 Genomes) and align every SNP's effect allele to the panel's counted allele before computing z (see LD Matrix Construction). Fix or drop the SNPs that `kriging_rss` flags and re-run. Report s. There is no package-defined cut-off: this skill treats s > 0.05 as a review trigger, not an automatic verdict; reference-panel LD gives a non-zero s even with correct alleles. If inconsistency persists, mark the multi-signal analysis unresolved. Consider coloc.abf only if its single-causal assumption is defensible; it does not fix allelic heterogeneity. Keep `susie_rss`'s default `estimate_residual_variance = FALSE` with reference-panel LD; set it to `TRUE` (passed through `runsusie(...)`) only when R and z come from the same samples, as the susieR docs recommend.

### coloc.abf default p12 too liberal (and more so for trans-eQTL)

**Trigger:** Running `coloc.abf()` without setting `p12`, which leaves the package default 1e-5; or applying a cis-calibrated p12 to a trans-eQTL / GWAS pair.

**Mechanism:** The 1e-5 default dates from Giambartolomei 2014. Wallace 2020 (PLoS Genet 16:e1008720) showed it is too permissive and recommended p12 = 5e-6. coloc itself is inconsistent here: `coloc.abf()` still defaults to 1e-5, while `coloc.bf_bf()`, which `coloc.susie()` calls, defaults to 5e-6. For trans-eQTL, shared causality is rarer still.

**Symptom:** PP.H4 > 0.8 reported, but sensitivity() reveals PP.H4 falls below threshold for p12 <= 5e-6; replication in independent data fails.

**Fix:** Always pass `p12` explicitly (5e-6 baseline for both `coloc.abf()` and `coloc.susie()`) and report it. Operational definition: "trans" = >5 Mb from TSS or different chromosome. For trans: lower p12 to 1e-6 AND raise PP.H4 threshold to >= 0.8 (compensate for higher FP risk). Cross-reference Vosa 2021 Nat Genet 53:1300 (eQTLGen trans) for empirical patterns.

### MHC / HLA + chr 8 inversion -- single-causal assumption breaks

**Trigger:** Locus within chr6:25-35 Mb (extended MHC, hg38), or chr8:8.1-11.9 Mb (chr 8 inversion, hg38).

**Mechanism:** The MHC contains classical HLA genes with extreme long-range LD (r2 > 0.5 over many Mb), multiple independent causal haplotypes, and structural variation. The chr 8p23.1 inversion similarly produces long-range LD across megabases of polymorphic inversion alleles. The single-causal-variant assumption is biologically wrong in both regions.

**Symptom:** coloc.abf almost always returns PP.H3 or fragmented PP across H1/H2/H3/H4 even when the underlying biology is well-established (e.g. HLA-DRB1 in autoimmune GWAS).

**Fix (MHC):** Use HLA-imputed classical alleles via SNP2HLA / HIBAG / HLA-TAPAS, then HLA-coloc (Butler-Laporte 2024 medRxiv) -- NOT coloc on SNPs in MHC. OR exclude MHC from genome-wide coloc and report HLA association at the haplotype/allele level. **Fix (chr 8 inversion):** Exclude chr8:8.1-11.9 Mb or pre-condition on inversion genotype before coloc. Never report a single coloc PP.H4 in either region without this caveat.

### Lead-SNP swap and window bias

**Trigger:** The two traits have different lead SNPs at the same locus; analyst centres each window on the trait-specific lead.

**Mechanism:** coloc PP is sensitive to the SNPs in the window; centring on different leads gives different per-SNP overlap and biases toward H3.

**Symptom:** Re-centring the window on the GWAS lead vs the eQTL lead produces qualitatively different PP.H4.

**Fix:** Use a SINGLE window (typically +/- 500 kb or 1 Mb) centred on the joint top-variant (the SNP with the lowest min-p across both traits), or on the GWAS lead consistently. Report PP under multiple centring choices; flag the locus if PP swings > 0.2 across centrings.

### Underpowered QTL

Power depends on effect size, allele frequency, sample size, phenotype quality,
and variant coverage. There is no universal minimum N that makes colocalization
valid or invalid. H0/H1/H2 dominance can reflect weak evidence for association;
report all hypotheses and avoid interpreting low H4 as proof of distinct signals.
Prefer a relevant tissue/cell type over an unrelated larger panel when the
scientific question is tissue-specific. Shared signals across tissues do not
identify the causal tissue by themselves.

### Reference QTL panel choice

GTEx v8 (838 donors, 49 tissues, 2020) is the most widely used multi-tissue reference. GTEx v10 (released 2024) has limited harmonisation so far. eQTLGen blood meta-eQTL (N ~ 31k) wins on sample size for blood cis-eQTL discovery, beating any single tissue on power. coloc needs the full nominal cis summary statistics (every variant-gene pair in the window, e.g. GTEx all-pairs files), not only significant eGene pairs, fine-mapped variants or TWAS prediction weights (PredictDB / MASHR models are TWAS inputs, not coloc inputs). Always pin the release and file set in methods (e.g. "GTEx v8 all-pairs cis-eQTL summary statistics, whole blood").

## PP.H4 Threshold Framework

Pre-specify a threshold appropriate to the analysis and report the complete
posterior vector. The runner defaults to H4 >= 0.8 as an operational screening
rule; this is not a universal publication, clinical, or regulatory standard.
Higher thresholds alone do not validate a drug target, mechanism, or mediation.
Pipeline-specific defaults must be checked against that pipeline's current docs.

Report H3 alongside H4 and assess sensitivity to priors, variant coverage, window,
and model assumptions. H4/(H3+H4) conditions on both traits being associated and
can be misleading when H3+H4 is small. No comparable SuSiE credible-set pair is an
unresolved analysis, not evidence for H3. A shared variant can influence two
traits through separate mechanisms; colocalization does not prove mediation.

## Default Priors and the p12 Sensitivity Question

| Prior | Default | Interpretation | When to change |
|-------|---------|----------------|----------------|
| p1 | 1e-4 | Prob a random SNP is associated with trait 1 | Rarely changed |
| p2 | 1e-4 | Prob a random SNP is associated with trait 2 | Rarely changed |
| p12 | 1e-5 in `coloc.abf()`; 5e-6 in `coloc.bf_bf()` / `coloc.susie()` | Prob a random SNP is associated with both traits | Use 5e-6 as the baseline for both functions (Wallace 2020) and pass it explicitly; lower (1e-6) for trans-eQTL or unrelated trait pairs; raise only with strong prior, e.g. molecular QTL in the same tissue as causal cell type, and show the sensitivity plot |

The p12/p1 ratio (0.1 at p12 = 1e-5, 0.05 at 5e-6) is the prior probability that a SNP associated with trait 1 is also associated with trait 2. Wallace 2020 (PLoS Genet 16:e1008720) showed the 1e-5 default is too permissive, recommended p12 = 5e-6, and recommended sensitivity analysis as standard practice. Pullin & Wallace 2025 (PLoS Genet 21:e1011697) extended this with variant-specific priors weighted by functional annotation.

### p12 Sensitivity Grid

| p12 grid point | Use case | Reporting rule |
|----------------|----------|-----------------|
| 1e-4 | Upper end of the sensitivity() grid (= p1) | PP.H4 here cannot support a publication claim |
| 1e-5 | `coloc.abf()` package default (Giambartolomei 2014) | Liberal; report only as a sensitivity point |
| 5e-6 | Wallace 2020 recommendation; `coloc.susie()` default | Recommended baseline |
| 1e-6 | Very conservative; trans coloc with weak prior | Required for cross-trait genome-rare coloc |

**Operational rule:** Report the tested p12 grid and the values where the pre-specified rule passes; adjacent grid points are not independent validation. If none pass, report no supported range on that grid. Use `coloc::sensitivity(result, rule = 'H4 > 0.75')` for the diagnostic plot. It scans p12 from p1*p2 (1e-8) to p1 (1e-4) and invisibly returns the table, so `s <- sensitivity(res, 'H4 > 0.75'); if (any(s$pass)) range(s$p12[s$pass]) else "No passing p12"` gives the passing range without treating an empty range as evidence. For a `coloc.susie()` result add `row=` (one CS pair) and `dataset1=`, `dataset2=` (or `plot.manhattans=FALSE`).

Required reporting: PP.H4 at the stated priors + p12 range over which PP.H4 stays above threshold.

## eCAVIAR CLPP Threshold Framework

CLPP (Colocalization Posterior Probability) is the per-SNP product of the two per-trait fine-mapping posteriors. Threshold conventions:

- Hormozdiari 2016 AJHG 99:1245 used CLPP >= 0.01 (validated against null simulations).
- Upstream states that 2024 GTEx / Open Targets pipelines use CLPP >= 0.05 (not re-checked by the hub; cite the pipeline's docs).
- High-confidence claims require CLPP >= 0.1.
- Report both sum-CLPP across the credible set AND max-CLPP at any single SNP -- the two answer different questions (locus-level vs lead-SNP-level confidence).

```bash
eCAVIAR -l ld_gwas.ld -l ld_eqtl.ld \
        -z gwas.z -z eqtl.z \
        -o coloc_out -c 2     # -c = max causal variants per trait (default 2)
# Output: coloc_out_col (SNP_ID, Prob_in_pCausalSet, CLPP); report sum and max CLPP.
# Also coloc_out_1_post / _2_post (per-trait posteriors) and _1_set / _2_set.
```

Inputs (from the eCAVIAR source, fhormoz/caviar): the first `-l`/`-z` pair is study 1 and the second is study 2, whatever order the flags appear in. Each z file has two columns, SNP ID and z-score, no header. Each LD file is a square matrix of signed r in the same SNP order as its z file. Both studies must list the same SNPs in the same order, and each z must be for the allele the LD sign refers to (same rule as coloc.susie). eCAVIAR enumerates causal configurations, so runtime grows roughly as m^c for m SNPs: restrict to a small window or the top SNPs (tens to low hundreds) and keep `-c` at 1-3. CAVIAR/eCAVIAR is AGPL-3.0; the hub does not bundle it.

## LD Matrix Construction for coloc.susie

**Requirements:**

- Signed Pearson r (not r2). r2 discards the sign, so z and R disagree wherever two SNPs are negatively correlated, and SuSiE returns spurious or missing credible sets.
- **Signs relative to the same effect allele as each beta.** r is computed for the allele the genotype dosage counts. Align every summary-statistic effect allele to that counted allele (negate beta, never touch SE, where the alleles are swapped; drop SNPs whose alleles match neither way, and strand-ambiguous A/T, C/G SNPs you cannot resolve by frequency) before computing z. Do this separately for each dataset (GWAS and QTL) against the same LD panel.
- Ancestry-matched to GWAS / eQTL ancestry. EUR LD on AFR z-scores produces spurious credible sets.
- SNP-order-aligned to the beta vector and named to match (row/column names = SNP IDs). `runsusie()` subsets `LD[d$snp, d$snp]` by name and stops if a SNP is missing or rownames != colnames.
- Positive semi-definite. Numerical-noise negative eigenvalues must be repaired.
- Sample size of the trait being fine-mapped: set `N` in the coloc dataset; `runsusie()` passes it to `susie_rss(n = N)`.

```bash
# PLINK 2: signed r, square matrix. 'ref-based' signs r by REF (equivalently ALT) dosage,
# so align each beta to the ALT allele in the .pvar. Without it, PLINK 2 signs r by the
# MAJOR allele, which differs from the sumstats' effect allele at some SNPs.
# Use --r-unphased for unphased genotypes, --r-phased for phased (e.g. 1000G) panels.
plink2 --pfile 1KG_EUR \
    --extract snps.txt --chr 6 --from-bp X --to-bp Y \
    --r-unphased square ref-based --out locus_ld
# -> locus_ld.unphased.vcor1 (text matrix, .pvar order; IDs in locus_ld.unphased.vcor1.vars)

# PLINK 1.9: r is signed by A1 (.bim column 5). Without --keep-allele-order PLINK 1.9
# makes A1 the minor allele, so the counted allele can differ from your sumstats.
plink --bfile 1KG_EUR --keep-allele-order \
    --extract snps.txt --r square --out locus_ld   # align betas to .bim A1
```

```r
# Alternative: in-sample LD from BED via bigsnpr. Check which allele the genotype
# matrix counts (snp_obj$map$allele1 / allele2) and align betas to it.
# snp_cor() only fills pairs within `size` (number of SNPs, or kb with infos.pos);
# set it to cover the whole locus or pairs outside the window are 0.
R <- bigsnpr::snp_cor(snp_obj$genotypes, ind.col = locus_snps, size = length(locus_snps))
# PSD repair if negative eigenvalues from numerical noise
R <- as.matrix(Matrix::nearPD(as.matrix(R), corr = TRUE)$mat)
dimnames(R) <- list(snp_ids, snp_ids)
```

**Critical:** Row and column order of R MUST match SNP order in the beta vector -- silent failure otherwise. The SuSiE objective stays finite under mis-ordering and returns nonsense credible sets. Verify with `stopifnot(rownames(R) == names(beta))` before `runsusie`. Then run the z-LD consistency checks in the coloc.susie pipeline below (`estimate_s_rss`, `kriging_rss`).

## SMR vs coloc Reconciliation

SMR (Zhu 2016) and coloc test related but non-identical questions:

- **SMR** tests an association between a genetically predicted molecular trait and the outcome. HEIDI assesses heterogeneity that can support linkage rather than a single shared signal. Mediation and horizontal pleiotropy can both produce shared genetic evidence.
- **coloc** tests shared vs distinct causal variants over an entire window of SNPs.
- **HEIDI** is SMR's heterogeneity test; null hypothesis is single shared causal SNP. Zhu 2016 Nat Genet 48:481 specifies **HEIDI p > 0.05** (NOT 0.01) as non-rejection of single shared causal. HEIDI p > 0.05 does NOT prove shared causality -- only that data cannot reject it; pair with SMR p Bonferroni-corrected across probes. When LD between causal SNPs > 0.7, HEIDI loses power same as coloc.

Strong LD can limit the ability of SMR/HEIDI and coloc to distinguish shared from distinct causal variants. There is no universal r2 cutoff: discrimination also depends on effect sizes, allele frequencies, sample size and coverage. SuSiE-coloc handles multiple signals, but cannot generally resolve variants with indistinguishable genotype columns. Report unresolved variant identity rather than promise resolution from a method switch.

**Operational rule:** Use SMR/HEIDI and coloc as complementary evidence when justified by the question and assumptions. Agreement supports a shared genetic signal under those assumptions; it does not establish expression-mediated causality or exclude horizontal pleiotropy. Disagreement requires inspection of power, LD, coverage and multiple signals.

## moloc Multi-Omic Framework (3-5 Traits)

For k traits, moloc tests every way of choosing which traits have a causal variant and grouping them into shared variants: the Bell number B(k+1) of hypotheses (2 traits -> 5, coloc's H0-H4; 3 traits -> 15; 4 traits -> 52; 5 traits -> 203). For 3 traits these are: none; a; b; c; ab; ac; bc; abc (one shared variant); and the distinct-variant configurations a,b; a,c; b,c; ab,c; ac,b; bc,a; a,b,c. The hypothesis H_{all-share} (all k share a single causal variant) is the multi-omic analog of PP.H4.

```r
# moloc 3-trait example; install via remotes::install_github('clagiamba/moloc')
library(moloc)
# Input: list of k dataframes with SNP, BETA, SE, a `type` column ('quant' or 'cc') and,
# for quant traits, either sdY or MAF + N; betas aligned to the same effect allele
# priors = (one trait, two traits share, three share); prior_var = prior effect variances averaged over
result_moloc <- moloc_test(listData=list(gwas=gwas_df, eqtl=eqtl_df, sqtl=sqtl_df),
                            prior_var=c(0.01, 0.1, 0.5), priors=c(1e-4, 1e-6, 1e-7))
# PPA: posterior over all 15 hypotheses (3-trait case)
# Key column: PPA.abc (all-three-share)
```

moloc is computationally tractable up to k = 5 but explodes beyond; use HyPrColoc for k >= 6.

## HyPrColoc Cluster-Based Coloc (Many Traits)

HyPrColoc (Foley 2021) extends single-causal coloc to many traits by clustering traits that share a causal variant. Output: per-cluster posterior + per-trait cluster assignment.

```r
library(hyprcoloc)   # remotes::install_github('jrs95/hyprcoloc')
# Inputs: SNPs-by-traits matrices of betas and standard errors
# Rows = SNPs (must be shared across all traits); Columns = traits
# No NA anywhere, no SE == 0, every column's beta for the SAME effect allele
res <- hyprcoloc(effect.est=betas, effect.se=ses,
                  trait.names=colnames(betas), snp.id=rownames(betas),
                  binary.outcomes=is_binary,  # 0/1 per column: 1 = case-control (beta = log OR)
                  prior.1=1e-4,               # P(SNP associated with one trait); default
                  prior.c=0.02,               # P(SNP associated with one more trait | associated with >= 1); default
                  reg.thresh=0.7,     # regional probability of coloc threshold (default 0.5)
                  align.thresh=0.7)   # alignment threshold for traits within a cluster (default 0.5)
res$results  # iteration, traits, posterior_prob, regional_prob, candidate_snp, posterior_explained_by_snp, dropped_trait
```

Inputs and priors (from the jrs95/hyprcoloc source):

- **Effect scale.** The prior effect SD is fixed at 0.15 for quantitative traits and 0.2 for binary ones; there is no `sdY` argument. Quantitative betas and SEs must therefore be on a per-SD scale (e.g. inverse-normal-transformed expression); divide both by the trait SD otherwise.
- **Priors.** `prior.1` (default 1e-4) and `prior.c` (default 0.02). Passing the coloc-style `prior.12` instead overrides `prior.c` with `prior.12 / (prior.1 + prior.12)`. `sensitivity.plot()` reruns over a grid of `reg.thresh`, `align.thresh` and `prior.c`; report it as you would coloc's p12 sensitivity.
- **Correlated traits.** By default traits are treated as independent (`trait.cor` = identity). When summary statistics come from overlapping samples (e.g. several UK Biobank GWAS), pass `trait.cor` (trait-by-trait correlation of the summary statistics, e.g. from LDSC cross-trait intercepts), `sample.overlap` (proportion of shared samples) and `ld.matrix` (SNP-by-SNP signed r, same alleles as the betas).
- **Thresholds.** With the branch-and-bound algorithm (`bb.alg = TRUE`), `reg.thresh` and `align.thresh` below 0.5 are refused. `snpscores = TRUE` plus `cred.sets(res)` gives per-cluster SNP credible sets.

HyPrColoc inherits the single-causal-per-cluster assumption from coloc.abf; clusters can fragment if the true biology is allelic heterogeneity.

## PWCoCo (Conditional Pairwise Coloc)

PWCoCo (Robinson 2022) wraps GCTA-COJO conditional analysis around coloc.abf. For a locus with `k1` independent trait-1 signals and `k2` independent trait-2 signals, PWCoCo runs `k1 * k2` pairwise coloc.abf tests after conditioning each summary statistic on the other independent signals.

**When to use:** When GCTA-COJO has identified >= 2 independent signals in at least one trait and individual-level reference genotypes are available. Particularly suited to bulk eQTL with secondary cis signals.

**Inputs:** Per-trait summary stats (SNP, A1, A2, freq, beta, se, p, N) + plink bfile reference. **Output:** One coloc.abf result per (conditional signal 1, conditional signal 2) pair. Interpret each row as an independent single-signal coloc.

**Caveats:** PWCoCo requires individual-level reference (plink bfile); cannot run on summary stats alone. Collinearity threshold in COJO (default `--cojo-collinear 0.9`; PWCoCo's own flag is `--collinear`, default 0.9) controls how aggressively independent signals are split; lower values fragment, higher values merge. PWCoCo defaults to be aware of (jwr-git/pwcoco README): `--coloc_pp 1e-4 1e-4 1e-5` (pass `--coloc_pp 1e-4 1e-4 5e-6` for the baseline p12), `--maf 0.1` (drops reference SNPs below MAF 0.1), and `--init_h4 80` (stops after the unconditioned coloc if its H4 >= 80%; set 0 to always condition). Worked CLI recipe in usage-guide.md.

## Standard coloc.abf Pipeline

**Goal:** Test whether a single GWAS lead variant shares a causal variant with an eQTL gene's top signal at a defined locus.

**Approach:** Extract a 1 Mb window centred on the GWAS lead; harmonise alleles between datasets; format coloc input lists with `type` ('quant' or 'cc'), sample size `N`, and either `sdY` (quant) or `s` (cc); run coloc.abf; run sensitivity() over the p12 grid.

```r
library(coloc)

# Inputs: harmonised gwas_df and eqtl_df with SNP, BETA, SE, MAF, N, POS columns
# Both must share the same SNP set and allele coding (verify with harmonise step)

gwas_input <- list(
    beta=gwas_df$BETA, varbeta=gwas_df$SE^2,
    snp=gwas_df$SNP, position=gwas_df$POS,
    type='cc',           # case-control GWAS
    s=0.30,              # case fraction
    N=50000)

eqtl_input <- list(
    beta=eqtl_df$BETA, varbeta=eqtl_df$SE^2,
    snp=eqtl_df$SNP, position=eqtl_df$POS,
    type='quant',        # quantitative eQTL
    sdY=1,               # SD(expression); 1 if standardised, else estimate from MAF+varbeta
    N=500)

res <- coloc.abf(dataset1=gwas_input, dataset2=eqtl_input,
                  p1=1e-4, p2=1e-4, p12=5e-6)   # Wallace 2020 baseline; package default is 1e-5

print(res$summary)
sens <- coloc::sensitivity(res, rule='H4 > 0.75')   # generates plot + table
range(sens$p12[sens$pass])                           # p12 range over which the rule holds
```

`sdY` semantics: when omitted, coloc estimates it from `MAF`, `varbeta` and `N` (`coloc:::sdY.est`, one regression across SNPs, with a warning); supplying `sdY=1` ASSUMES the trait is already standardised (eQTL with inverse-normal-transformed expression). The prior effect SD for a quant trait is 0.15 * sdY, so a wrong sdY gives silently wrong Bayes factors -- the most common silent failure.

- For quantitative trait: omit `sdY` (give `MAF` and `N`) to let coloc estimate it. To check consistency, compute the per-SNP value sqrt(varbeta * 2 * N * MAF * (1 - MAF)): if its CV across SNPs is > 0.5, varbeta/MAF/N are inconsistent and the estimate is unreliable.
- For inverse-normal-transformed expression: use `sdY = 1` (already standardized).
- Mismatch produces silently wrong PP -- most common silent failure.

`s` and `N` for case-control (`type='cc'`):

- With `beta` + `varbeta` (log-OR scale), coloc.abf uses neither `s` nor `N` for a cc dataset: the prior SD of the log OR is fixed at 0.2. They are required only when you supply `pvalues` + `MAF` instead of betas (coloc then derives varbeta from them).
- `s` = N_cases / N_total in the analysed sample (NOT cases-per-control; NOT 0.5 default); coloc only checks 0 < s < 1. For a population cohort analysed as case-control, that is roughly the disease prevalence in the cohort (~0.005 for rare disease).
- On p-value input a wrong `s` does not error -- it silently mis-scales varbeta and biases the PP. `N` is still required by `runsusie()` for coloc.susie.

## coloc.susie Multi-Causal Pipeline

**Goal:** Test colocalization at a locus with multiple independent signals (allelic heterogeneity).

**Approach:** Align each trait's effect alleles to the LD panel's counted allele; run SuSiE (susieR, via `runsusie`) on each trait's z-scores with that ancestry-matched signed LD; verify LD-z-score consistency; coloc-test each pair of credible sets.

```r
library(coloc); library(susieR)

# 0. Alleles: gwas_df / eqtl_df effect alleles already aligned to the allele the LD
#    signs refer to (see LD Matrix Construction), and rows in LD order.
stopifnot(identical(rownames(ld_matrix), gwas_df$SNP), identical(rownames(ld_matrix), eqtl_df$SNP))

# 1. Diagnostic: z-score vs LD consistency MUST be checked, per dataset
z_gwas <- setNames(gwas_df$BETA / gwas_df$SE, gwas_df$SNP)
lam_gwas <- susieR::estimate_s_rss(z=z_gwas, R=ld_matrix, n=gwas_n)  # 0 = consistent
kr <- susieR::kriging_rss(z=z_gwas, R=ld_matrix, n=gwas_n)
suspect <- with(kr$conditional_dist, which(logLR > 2 & abs(z) > 2))   # susieR's allele-switch flag
if (lam_gwas > 0.05 || length(suspect))
    stop('LD/z consistency requires review: s=', signif(lam_gwas, 3), '; check alleles of ',
            paste(names(z_gwas)[suspect], collapse=', '))
# repeat for the eQTL with its own N

# 2. SuSiE per trait. Reference-panel LD: keep susie_rss's estimate_residual_variance=FALSE
#    (default). In-sample LD: add estimate_residual_variance=TRUE to these calls.
s1 <- runsusie(list(beta=gwas_df$BETA, varbeta=gwas_df$SE^2,
                    snp=gwas_df$SNP, position=gwas_df$POS,
                    type='cc', s=0.3, N=50000, LD=ld_matrix), L=10)
s2 <- runsusie(list(beta=eqtl_df$BETA, varbeta=eqtl_df$SE^2,
                    snp=eqtl_df$SNP, position=eqtl_df$POS,
                    type='quant', sdY=1, N=500, LD=ld_matrix), L=10)

# 3. Every (GWAS CS, eQTL CS) pair; p12 passed explicitly (coloc.susie's default is 5e-6)
res_susie <- coloc.susie(s1, s2, p1=1e-4, p2=1e-4, p12=5e-6)
# res_susie$summary rows: one per (hit1, hit2) credible-set pair, with idx1/idx2 = CS indices.
# If either trait has no credible set, coloc.susie returns data.table(nsnps = NA) and
# res_susie$summary is NULL. Pairs whose credible sets barely overlap the shared SNPs are
# dropped (coloc.bf_bf overlap.min = 0.5).
```

LD matrix MUST be in the same SNP order as the beta vector; mis-ordering silently produces nonsense. `runsusie()` stops if the LD lacks dimnames or a SNP; pass the same SNP set to both traits so their credible sets can be compared. `coloc.susie()` matches credible sets on SNP names: if you call `susie_rss()` yourself instead of `runsusie()`, pass `z` as a vector named with the SNP IDs (and the same `n`), or the two fits share no SNPs.

## SMR + HEIDI Pipeline

```bash
# SMR is a command-line tool. Pre-format GWAS into .ma (GCTA-COJO format, header ignored):
#   SNP A1 A2 freq b se p n   -- A1 = effect allele, freq = frequency of A1, b = log OR for
#   case-control; n is not used by SMR/HEIDI and may be NA.
# eQTL data as BESD: three files eqtl_chr6.besd/.esi/.epi; pre-built BESD available from eQTLGen / GTEx.

smr --bfile 1KG_EUR_chr6 \
    --gwas-summary gwas.ma \
    --beqtl-summary eqtl_chr6 \
    --out smr_result \
    --thread-num 4 \
    --peqtl-smr 5e-8 \
    --heidi-mtd 1
# --beqtl-summary takes the PREFIX (no .besd). --peqtl-smr 5e-8 and --heidi-mtd 1 (new HEIDI,
# up to the top 20 cis-SNPs) are the defaults; --heidi-mtd 0 is the original Zhu 2016 test.
# Output smr_result.smr: ProbeID, Gene, topSNP, A1/A2/Freq, b/se/p for GWAS, eQTL and SMR,
# p_HEIDI, nsnp_HEIDI
```

Interpretation: significant `p_SMR` (Bonferroni across probes tested: 0.05 / N_probes, e.g. the 8.4e-6 used in the SMR docs' locus-plot example) AND non-rejection by HEIDI (`p_HEIDI > 0.05`, per Zhu 2016 and the SMR docs' default `heidi_thresh`) indicates pleiotropy / shared causal; `p_HEIDI <= 0.05` rejects shared-causal -> linkage. HEIDI p > 0.05 does NOT prove shared causality, only that data cannot reject it. SMR skips HEIDI below `--heidi-min-m` SNPs (default 3) and caps it at `--heidi-max-m` (default 20) after LD pruning (`--ld-lower-limit 0.05`, `--ld-upper-limit 0.9`, `--peqtl-heidi 1.57e-3`); report `nsnp_HEIDI` and treat a non-significant HEIDI from few SNPs as weak evidence (upstream suggested requiring >= 10).

Other SMR modes and inputs (from the SMR documentation):

- **Allele QC.** SMR drops SNPs whose allele frequencies differ by more than `--diff-freq` (default 0.2) between GWAS, eQTL and LD reference, and stops if more than `--diff-freq-prop` (default 0.05) of SNPs are dropped. That stop usually means a strand/allele or ancestry mismatch, not a threshold to relax.
- **Multi-SNP SMR** (Wu 2018): add `--smr-multi`; `--set-wind` (kb around the top cis-eQTL; default -9 = whole cis region) and `--ld-multi-snp` (LD pruning r2, default 0.1).
- **Making BESD.** Sparse BESD is the default for `--make-besd` (stores +/-2 Mb cis, trans windows and all SNPs with p < 1e-5); `--make-besd-dense` stores every SNP for every probe. Sources: `--eqtl-flist my.flist` (per-probe .esd text files), `--eqtl-summary <file>` with `--matrix-eqtl-format`, `--fastqtl-nominal-format`, `--qtltools-nominal-format` or `--qtltools-permu-format`, or `--qfile` (SMR query format). Fill missing SNP/probe positions and frequencies with `--update-esi`, `--update-epi`, `--update-freq`. Because BESD stores only b and SE, SMR recomputes p from b/SE under N(0,1); for small-N eQTL (e.g. GTEx) the docs recommend SE = b / z*, with z* from the original p, so the p-values are preserved.

## Allele Harmonisation (Critical Pre-Step)

Standard `coloc.abf` uses squared effect evidence and is invariant to beta-sign flips. Signed LD methods require betas aligned to the counted alleles; mismatches can corrupt fine-mapping and the resulting coloc. Variant identity, build, and allele checks matter in both cases. Required steps before coloc:

1. Merge GWAS and eQTL summary stats by SNP ID (rsID or chr:pos:ref:alt).
2. Mark SNP-pairs as `same` (A1/A2 match) or `flip` (A1/A2 swap); drop SNPs that match neither.
3. For `flip` rows, negate the second dataset's beta (and swap A1/A2).
4. Drop palindromic SNPs (A/T or C/G) at MAF > 0.42; their strand cannot be inferred from coding alone (TwoSampleMR `harmonise_data` standard cutoff). Keeping palindromic SNPs below 0.42 assumes both datasets are on the same strand; check with effect-allele frequencies where available.
5. Verify genome build alignment (hg19 vs hg38 must match; lift over if not).
6. For LD-based methods (coloc.susie, eCAVIAR, HyPrColoc with `ld.matrix`, SMR), also align every dataset's effect allele to the LD panel's counted allele (see LD Matrix Construction). Two datasets that agree with each other can still both disagree with the LD.

Worked harmonisation code and build-mismatch pitfalls: see usage-guide.md.

## Anticipated Reviewer Pushback

| Pushback | Standard response |
|----------|-------------------|
| "Sensitivity to p12 prior?" | `coloc::sensitivity()` reported; PP.H4 robust across 1e-7 to 1e-5 grid |
| "Why not coloc.susie? Multi-causal possible?" | coloc.abf single-causal assumption stated; if PP.H3 dominant or GCTA-COJO identifies >= 2 independent signals, coloc.susie / SuSiE-based run; reported |
| "LD reference matched?" | In-sample preferred; if reference panel used, ancestry-matched, alleles aligned to the panel's counted allele, `estimate_s_rss(z, R, N)` reported (< 0.05 here), `kriging_rss` shows no SNP with logLR > 2 and abs(z) > 2 |
| "PP.H4 = 0.6 is colocalization?" | Report it as uncertain under a pre-specified 0.8 rule; show all posteriors and prior sensitivity. No threshold establishes clinical validity. |
| "MHC region included?" | chr6:25-35 Mb excluded; HLA-coloc (Butler-Laporte 2024) for classical-allele-level coloc |
| "Ancestry mismatch?" | LD reference ancestry-matched to GWAS; for cross-ancestry use coloc_SuSiEx |
| "Sentinel SNP swap?" | Re-centered window on each trait's lead, joint top, eQTL top; PP.H4 stable within 0.1 |

## Common Errors

| Error / symptom | Cause | Solution |
|-----------------|-------|----------|
| `must give sdY for type quant, or, if sdY unknown, MAF and N so it can be estimated` | quant dataset without `sdY`, `MAF` or `N` | Give `sdY` (1 for standardised traits) or `MAF` + `N` |
| `require p values and MAF if beta, varbeta are unavailable` / `require, s, proportion of samples who are cases...` / `sample size N <=0 or not set` | p-value input missing `MAF`, `s` (cc) or `N` | Supply them, or supply `beta` + `varbeta` instead |
| `minimum p value is: ...` warning | varbeta given as SE, or a genuinely weak locus | `varbeta = SE^2` |
| `runsusie`: `LD rownames != colnames` / `colnames in LD do not contain all SNPs` / missing `N` | LD without SNP dimnames, or SNP sets differ | Name LD rows/cols with the `snp` IDs; give `N` |
| `susie_rss`: `The estimated prior variance is unreasonably large` | z-scores inconsistent with R (allele flip, wrong panel, unsigned r2) | Align alleles to the LD panel; run `estimate_s_rss` / `kriging_rss` |
| PP.H3 dominant despite obvious visual overlap | 2+ causal in moderate LD breaks single-causal assumption | Run coloc.susie or eCAVIAR |
| `estimate_s_rss` lambda > 0.05 | LD reference does not match z-scores (ancestry / sample / build / allele coding) | Check alleles against the panel and `kriging_rss` flags; use in-sample LD or an ancestry-matched reference; if it persists, mark unresolved; ABF requires a justified single-causal model |
| SMR stops on `--diff-freq-prop` | > 5% of SNPs differ in allele frequency by > 0.2 across GWAS, eQTL and LD panel | Fix allele coding / strand / ancestry; `freq` in .ma must be the A1 frequency |
| PP.H4 unstable across p12 sensitivity grid | Borderline evidence; default priors not justified | Report the p12 range; lower priors for trans-eQTL; do not over-claim |
| coloc.susie returns NULL summary | No comparable credible-set pairs | Unresolved: inspect credible sets, power and variant overlap; do not call distinct causal variants |
| Betas disagree in sign across traits | Biology or effect-allele mismatch | Check allele coding before interpreting direction; opposite biological effects can colocalize |
| SMR significant + HEIDI p <= 0.05 | Linkage, not shared causal | Report as linkage; do not call colocalization |
| moloc all-share PPA collapses to ~0 | Different sample sizes / power across omics | Inspect per-omic effect sizes; consider HyPrColoc for cluster output |
| HyPrColoc trait cluster fragments | Underlying biology is multi-causal | Switch to coloc.susie at each suspected cluster centre |
| MHC PP.H4 close to 0 with strong visual signal | Long-range LD breaks single-causal | Use HLA-coloc or exclude MHC; never report standard coloc PP at MHC |

## Tool Install Notes

- **coloc**: CRAN. `install.packages('coloc')`. coloc 5.2.3 imports susieR (>= 0.12.06), so installing coloc installs susieR.
- **susieR**: CRAN. `install.packages('susieR')`. `estimate_s_rss` and `kriging_rss` are present in 0.14.2 (hub-tested); upstream said >= 0.12.35.
- **HyPrColoc**: GitHub only (never CRAN). `remotes::install_github('jrs95/hyprcoloc')`. Requires R >= 3.5.
- **SMR**: Pre-compiled binary from yanglab.westlake.edu.cn/software/smr (cnsgenomics.com/software/smr redirects there). Linux/Mac/Windows binaries; no R package.
- **eCAVIAR**: Compile from GitHub fhormoz/caviar (needs GSL); C++ source, AGPL-3.0. CLI `eCAVIAR`. PAINTOR is the related multi-trait fine-mapping toolkit.
- **PWCoCo**: GitHub jwr-git/pwcoco. Compiled C++ CLI; can also be invoked from R via wrapper scripts.
- **SharePro_coloc**: GitHub only (no PyPI release). `git clone https://github.com/zhwm/SharePro_coloc` then `pip install -r requirements.txt`.
- **moloc**: GitHub clagiamba/moloc. R package; minimally updated since 2019, no CRAN release. R >= 3.5.

## Reviewer-Grade Reporting Template

For each colocalization claim, the report should include:

1. **Method and version** (e.g. coloc 5.2.3 coloc.abf, or coloc.susie with SuSiE L=10).
2. **Window definition** (e.g. +/- 500 kb around the GWAS lead rs12345 at chr6:30450000, hg38), and lead-SNP-swap sensitivity (PP.H4 at GWAS lead vs eQTL lead vs joint top).
3. **Priors** p1, p2, p12 used; **sensitivity** plot from `coloc::sensitivity()` and the p12 range over which PP.H4 stays above threshold.
4. **All five posteriors** PP.H0 through PP.H4 (not PP.H4 alone).
5. **Pre-specified threshold** and its rationale; passing it does not establish clinical validity or mediation.
6. **LD reference** ancestry, source (1000G phase 3 EUR / in-sample / UKBB), the counted allele the betas were aligned to, and lambda from `estimate_s_rss` if coloc.susie.
7. **Reference QTL panel** version and file set (e.g. GTEx v8 all-pairs cis-eQTL summary statistics; eQTLGen 2019 full cis-eQTL summary statistics).
8. **Conditional analysis** GCTA-COJO results if multi-causal; per-credible-set PP if coloc.susie.
9. **Failure-mode caveats** explicitly addressed: MHC excluded, chr 8 inversion excluded, ancestry-matched LD, sdY/s correctly specified, palindromic SNPs handled.
10. **Methods-section H0-H4 prose** describing what each hypothesis means (see usage-guide.md).

## References

- Giambartolomei C et al 2014 PLoS Genet 10:e1004383 (coloc.abf)
- Wallace C 2020 PLoS Genet 16:e1008720 (prior elicitation; relaxing the single-causal-variant assumption; default-prior sensitivity)
- Pullin JM & Wallace C 2025 PLoS Genet 21:e1011697 (variant-specific priors)
- Wallace C 2021 PLoS Genet 17:e1009440 (coloc.susie; multiple causal variants)
- Zhu Z et al 2016 Nat Genet 48:481 (SMR + HEIDI)
- Hormozdiari F et al 2016 AJHG 99:1245 (eCAVIAR / CLPP)
- Giambartolomei C et al 2018 Bioinformatics 34:2538 (moloc)
- Foley CN et al 2021 Nat Commun 12:764 (HyPrColoc)
- Robinson JW et al 2022 bioRxiv 2022.08.08.503158 (PWCoCo)
- Zhang W et al 2024 Bioinformatics 40:btae295 (SharePro_coloc)
- Butler-Laporte G et al 2024 medRxiv 2024.11.05.24316783 (hlacoloc)
- Mountjoy E et al 2021 Nat Genet 53:1527 (Open Targets Genetics colocalization pipeline)
- Vosa U et al 2021 Nat Genet 53:1300 (eQTLGen, N ~ 31,684 whole blood)
- GTEx Consortium 2020 Science 369:1318 (GTEx v8 multi-tissue eQTL)

## Related Skills

Hub skills (the upstream bioSkills cross-references are not part of this hub):

- `fine-mapping` (`pipelines/`) - Single-trait credible sets and PIPs (ABF / SuSiE / SuSiE-inf, Python); not a coloc input
- `mendelian-randomisation` (`pipelines/`) - Causal effect estimation from coloc-supported instruments
- `gwas-pipeline` (`pipelines/`) - Upstream GWAS producing the summary statistics
- `gwas-sumstats-qc-meta` (`lab/`) - Summary-statistic QC, allele/strand harmonisation and meta-analysis before coloc
- `post-gwas-pipeline` (`lab/`) - Stage 5 runs SuSiE-coloc against a QTL catalogue
- `locus-to-gene-mapper` (`tools/`) - Gene triage at a GWAS lead; coloc is one line of evidence
- `isotwas-run-sop` (`lab/`) - Isoform / gene TWAS and FOCUS, complementary to coloc
- `gtex-database` (`databases/`) - GTEx eQTL lookups for a variant or gene (not full regional summary statistics)
