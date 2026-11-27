# Example run: PGC3 schizophrenia (EUR, 2021 public release) x all 20 Wen fetal-brain QTL panels

Command (run 2026-11-26 on Respublica):
```
tools/wen_coloc/wen_coloc --gwas /mnt/isilon/gandal_lab/shared/GWAS/01-reheadered-sumstats/SCZ_PGC3_2021.EUR_306011.OR.reheader.gz \
    --build GRCh37 --type cc --N 161405 --s 0.4175 --out <dir>
```
The 20 panels were run as 19 + `sqtl_mixed` (that table finished converting later) with identical prep, loci and settings; the files here
merge both. Use this folder to see what a finished run looks like, or as the SCZ reference result.

## Numbers
- GWAS: 7,585,077 rows; 6,971,210 matched to the UKB EUR 20k LD panel (GRCh38); 921,680 of 1,053,444 palindromic SNPs strand-verified.
- Loci: 230 (lead P < 5e-8, +-500 kb, MHC / chr8 inversion excluded); 218 have at least one QTL feature passing the filter.
- Pairs (locus x panel x feature): 22,525. complete 8,107; unresolved 7,248; review_required 5,124; failed 2,046.
- PP.H4 >= 0.8: 324 credible-set pairs, 45 loci, 79 genes (eQTL 31, isoQTL 50, sQTL 32 genes). In 43 pairs the GWAS lead is untested in the panel
  and the posterior rests on an r2 >= 0.8 proxy (`gwas_lead_retained = FALSE`).

## Files
| file | contents |
|---|---|
| coloc_all.tsv | every pair (one row per credible-set pair); columns as in QUICKSTART_coloc.md |
| coloc_hits.tsv | rows with status complete and PP.H4 >= 0.8 |
| coloc_hits_by_gene.tsv | one row per locus x gene: panels with a hit, max PP.H4, whether every hit at that gene is proxy-based |
| coverage.tsv | per locus x panel: GWAS lead tested? best tested proxy and r2 |
| loci.tsv, prep_report.json | loci and GWAS processing counts |
| comparison_with_published_coloc.tsv | each feature the paper's analysis called colocalised (coloc.abf PP4 >= 0.7, SCZ) and its outcome here |
| coloc_validation.png | a: outcome of all pairs by modality; b: outcome here of the paper's hit features; c: PP.H4 here vs published PP4 |

## Agreement with the paper's colocalisation
The paper's analysis (Cindy Wen, `globus/hoffman2_cindywen/GWAS-coloc/out/coloc_fetal.tsv`) used single-causal-variant coloc.abf (p12 = 1e-5,
no LD) on the mixed and trimester panels, PP4 >= 0.7. Of its 1,308 SCZ hit features in comparable panels, 316 received a posterior here:
135 have PP.H4 >= 0.8, 54 are called distinct (PP.H3 >= 0.8; SuSiE separates signals that ABF merges), and the rest are inconclusive.
371 were not tested here (minimum QTL P >= 1e-5 in the window, or no P < 5e-8 lead within 1 Mb under this window definition), 303 were stopped
by an evidence gate (mostly GWAS leads with no r2 >= 0.8 proxy in the panel), 236 had no SuSiE credible set and 82 failed the 50% overlap
minimum. At gene level, 22 of 131 eQTL, 38 of 228 isoQTL and 25 of 197 sQTL genes reach PP.H4 >= 0.8 here. SuSiE-coloc with LD, the
evidence gates and the stricter threshold make this run deliberately more conservative; a hit here is a stronger claim than a published PP4.
