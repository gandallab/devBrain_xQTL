# Example run: PGC3 schizophrenia (EUR, 2021 public release) x all 20 Wen fetal-brain QTL panels

Command (wen_coloc v1.1, run 2026-11-27 on Respublica):
```
tools/wen_coloc/wen_coloc --gwas /mnt/isilon/gandal_lab/shared/GWAS/01-reheadered-sumstats/SCZ_PGC3_2021.EUR_306011.OR.reheader.gz \
    --build GRCh37 --type cc --N 161405 --s 0.4175 --out <dir>
```
Use this folder to see what a finished run looks like, or as the SCZ reference result.

## Numbers
- GWAS: 7,585,077 rows; 6,971,210 matched to the UKB EUR 20k LD panel (GRCh38); 921,680 of 1,053,444 palindromic SNPs strand-verified.
- Loci: 221 (every P < 5e-8 variant +-500 kb; MHC / chr8 inversion excluded); 211 have at least one QTL feature passing the filter.
- Pairs (locus x panel x feature): 26,564. complete 9,332; unresolved 9,973; review_required 6,502; failed 757.
- PP.H4 >= 0.8: 318 credible-set pairs at 46 loci, 75 genes (78 locus-gene combinations; eQTL 26, isoQTL 48, sQTL 32 genes).
  In 63 pairs (16 locus-gene combinations) the GWAS lead is untested in the panel and the posterior rests on an r2 >= 0.8 proxy
  (`gwas_lead_retained = FALSE`). 18 hit rows have credible-set leads at r2 < 0.5 (`hits_r2_ukb`); check those credible sets before
  naming a shared variant. Strongest genes include GNL3, POLR2I, PBRM1, SF3B1, STAB1 and CATSPER2.

## Files
| file | contents |
|---|---|
| run_report.md | settings, counts, lead coverage per panel |
| coloc_all.tsv | every pair (one row per credible-set pair); columns as in QUICKSTART_coloc.md |
| coloc_hits.tsv | rows with status complete and PP.H4 >= 0.8 |
| coloc_hits_by_gene.tsv | one row per locus x gene: panels with a hit, max PP.H4, proxy-only flag, max `hits_r2_ukb` |
| coverage.tsv | per locus x panel: GWAS lead tested? best tested proxy and r2 |
| loci.tsv, prep_report.json | loci and GWAS processing counts |
| comparison_with_published_coloc.tsv | each feature the paper's analysis called colocalised (coloc.abf PP4 >= 0.7, SCZ) and its outcome here |
| coloc_validation.png | a: outcome of all pairs by modality; b: outcome here of the paper's hit features; c: PP.H4 here vs published PP4 |

## Agreement with the paper's colocalisation
The paper's analysis (Cindy Wen, `globus/hoffman2_cindywen/GWAS-coloc/out/coloc_fetal.tsv`) used single-causal-variant coloc.abf (p12 = 1e-5,
no LD) on the mixed and trimester panels, PP4 >= 0.7. Of its 1,308 SCZ hit features: 134 have PP.H4 >= 0.8 here,
96 are called distinct (PP.H3 >= 0.8), 126 are inconclusive, 243 unresolved, 362 stopped by an
evidence gate (mostly GWAS leads with no r2 >= 0.8 proxy in the panel), 36 failed the overlap minimum and 311 were not tested
(minimum QTL P >= 1e-5 in the window, or the feature's TSS is more than 1 Mb from every significant GWAS variant; the paper also tested
features further away). At gene level, 14 of 131 eQTL, 28 of 228 isoQTL and 17 of 196 sQTL genes have a published hit feature with PP.H4 >= 0.8 here.
Why they differ, checked by running coloc.abf with the paper's priors on the exact inputs used here:
- Shared here: ABF agrees (130 of 134 with PP4 >= 0.7).
- Unresolved here: ABF still gives PP4 >= 0.7 for 177 of 243. SuSiE found no credible set on one side, usually a weak QTL; SuSiE-coloc
  is more conservative than ABF for weak signals.
- Distinct here: ABF on the same inputs gives PP4 >= 0.7 for 41 of 96 (SuSiE separates signals ABF merges); for the other 55, ABF on these
  inputs also disagrees with the paper, so the difference lies in the tested variants and windows. In all 96 the two credible-set leads are
  weakly linked (median r2 0.12; none >= 0.8).
