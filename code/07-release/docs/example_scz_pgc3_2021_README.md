# Example run: PGC3 schizophrenia (EUR, 2021 public release) x all 20 Wen fetal-brain QTL panels (release 2.1)

Command (wen_coloc v1.2 on the release 2.1 tables, run 2026-12-01/02 on Respublica):
```
tools/wen_coloc/wen_coloc --gwas /mnt/isilon/gandal_lab/shared/GWAS/01-reheadered-sumstats/SCZ_PGC3_2021.EUR_306011.OR.reheader.gz \
    --build GRCh37 --type cc --N 161405 --s 0.4175 --out <dir>
```
Use this folder to see what a finished run looks like, or as the SCZ reference result. The release 2.0 run (wen_coloc v1.1) was deleted on
2026-12-02 (record: `../../99-superseded/DELETED_2026-12-02.tsv`). Per-feature outcomes of the release 1.2, 2.0 and 2.1 runs are columns of
`comparison_with_published_coloc.tsv`.

## Numbers
- GWAS: 7,585,077 rows; 6,971,210 matched to the UKB EUR 20k LD panel (GRCh38); 910,489 of 1,053,444 palindromic SNPs strand-verified.
- Loci: 221 (every P < 5e-8 variant +-500 kb; MHC / chr8 inversion excluded); 215 have at least one QTL feature passing the filter.
- GWAS lead tested in the panel: 92-95% of loci per panel (`coverage.tsv`).
- Pairs (locus x panel x feature): 34,345. complete 11,993; unresolved 13,786; review_required 7,953; failed 613. Posteriors at 184 loci.
- review_required: 6,254 stopped at the QTL-side gate (the QTL lead is not among the variants shared with the GWAS and no shared variant has r2 >= 0.8 to it in the panel's QTL samples), 850 at the GWAS-side gate, 173 at both, and 676 at the LD/z consistency or allele-switch checks. Not evidence against colocalisation.
- PP.H4 >= 0.8: 426 credible-set pairs at 47 loci, 92 genes (94 locus-gene combinations). 23 pairs rest on a GWAS proxy (`gwas_lead_retained = FALSE`) and 57 on a QTL proxy (`qtl_lead_retained = FALSE`); 41 have credible-set leads at r2 < 0.5 in UKB EUR or in the panel (`low_cs_lead_r2`); check those before naming a shared variant. Genes with a hit in the most panels: *PRPSAP2* (14), *GNL3* (13), *NDUFAF7* (13), *ZNF835* (12), *NMB* (10), *FAM120AOS* (9).
- Failed pairs (613): insufficient regional variant overlap (fewer than half of the GWAS variants in the pair span are in the QTL table): 613, at loci L124, L083, L014, L103.

## Files
| file | contents |
|---|---|
| run_report.md | settings, counts, lead coverage per panel |
| coloc_all.tsv | every pair (one row per credible-set pair); columns as in QUICKSTART_coloc.md |
| coloc_hits.tsv | rows with status complete and PP.H4 >= 0.8 |
| coloc_hits_by_gene.tsv | one row per locus x gene: panels with a hit, max PP.H4, proxy-only flags, max `hits_r2_ukb` / `hits_r2_qtl_panel` |
| review_required.tsv, loci_status.tsv | pairs stopped by an evidence gate; per-locus run status |
| coverage.tsv | per locus x panel: GWAS lead tested? best tested proxy and r2 |
| loci.tsv, prep_report.json | loci and GWAS processing counts |
| comparison_with_published_coloc.tsv | each feature the paper's analysis called colocalised (coloc.abf PP4 >= 0.7, SCZ) and its outcome in the release 1.2, 2.0 and 2.1 runs |
| coloc_v2.0_vs_v2.1.tsv | run-level counts: release 2.0, release 2.1, and release 2.1 with the hub-default QTL gate |
| h4_changes_v2.0_v2.1.tsv | every feature that gained or lost PP.H4 >= 0.8 between the release 2.0 and 2.1 runs, with the reason |
| panel_gate_summary.tsv | per panel: pair status, evidence-gate stops, posteriors resting on a QTL proxy, median variant fractions |
| coloc_v2.0_vs_v2.1.png | a: pair status; b: PP.H4 of features with a posterior in both runs; c: outcome of the paper's features; d: gate stops per panel |

## Agreement with the paper's colocalisation
The paper's analysis (`globus/hoffman2_cindywen/GWAS-coloc/out/coloc_fetal.tsv`) used single-causal-variant coloc.abf (p12 = 1e-5, no LD)
on the mixed and trimester panels, PP4 >= 0.7. Of its 1,308 SCZ hit features: 195 have PP.H4 >= 0.8 here (release 2.0 run: 162), 162 are called distinct (PP.H3 >= 0.8), 170 are inconclusive, 346 unresolved, 134 stopped by an evidence gate, 23 failed the overlap minimum and 278 were not tested (minimum QTL P >= 1e-5 in the window, or the feature's TSS is more than 1 Mb from every significant GWAS variant). At gene level, 22 of 131 eQTL, 45 of 228 isoQTL, 28 of 196 sQTL genes have a published hit feature with PP.H4 >= 0.8 here.

## Changes from the release 2.0 run (wen_coloc v1.1)
- 10,239 features have a posterior in both runs: median |dPP.H4| 3.2e-08; 17 differ by more than 0.01 and 8 by more than 0.05 (largest 0.29, L173); 1 moved across 0.8 (L199 eqtl_mixed ENSG00000154898, 0.797 -> 0.808).
- What changed is which pairs reach inference. v1.1 passed the QTL side only the variants also in the GWAS and UKB, so its QTL-side gate could not see a
  QTL lead elsewhere (often an indel or a SNV the GWAS lacks); v1.2 passes every tested QTL variant and requires the QTL lead, or a shared variant
  with r2 >= 0.8 to it in the panel's QTL samples, to be shared (the same rule as the GWAS side).
- Features gaining PP.H4 >= 0.8: 79; losing it: 9 (`h4_changes_v2.0_v2.1.tsv`):
  - gained: PP.H4 rose above 0.8: 1
  - gained: release 2.0 stopped it at the QTL-side gate (QTL lead or >= 5% of QTL ABF weight not shared); passes the lead-or-proxy gate: 78
  - lost: QTL lead not among the shared variants and no shared r2 >= 0.8 proxy in panel LD (QTL gate): 5
  - lost: unresolved (no credible set on one side): 4
- With the hub-default QTL gate (lead + >= 95% of the regional ABF weight shared) the same tables give 4,022 complete pairs, 102 PP.H4 >= 0.8 pairs and 42 published features with PP.H4 >= 0.8 (`../../docs/release_2.1/qtl_gate_sensitivity.tsv`). Of the 4,015 features complete under both gates, 4,006 have the same PP.H4; 9 at L068 and L168 differ by up to 0.16 (none crosses 0.8): with identical inputs and software, the GWAS-side SuSiE fit returned a different number of credible sets in the two runs.
