# Release 3.1 validation

[Release guide](../README.md) · [Panel index](../panels.tsv) · [Analysis code](../../../release_3.1/README.md)

The 3.1 release corrects the splicing inputs for the same donors. Comparisons between versions measure the effect of the correction. Comparisons across panels may reuse donors and features. Neither establishes replication in an independent cohort.

## Aggregate results

| Table | What to check |
| --- | --- |
| [Panel counts](panel_checks.tsv) | Inherited and rebuilt results, rows without gene annotations, unusable standard errors and converted cutoff files. |
| [Installed files](installed_checks.tsv) | Sample sizes, covariates, genotype coverage, feature minima and indexed lookups across 22 panels. |
| [Significance](threshold_audit.tsv) | Which P-value comparisons reproduce the stored calls, by panel and test type. |
| [Splicing summary](summary.tsv) | Discoveries gained and lost, lead changes, conditional signals, credible sets and association rows. |
| [Chromosome 22 pilot](chr22.tsv) | Agreement of the reconstructed mapping inputs with the corrected pilot before genome-wide mapping. |
| [Chromosome 22 refits](pairing.tsv) | Agreement of independent regression fits with the installed splicing results. |
| [Discovery](panel_discovery.tsv) | Changes in feature and grouped discoveries. Here π₁ is estimated over all tested features or groups in the row. |
| [Lead stability](lead_stability.tsv) | Changes in effects at unchanged leads and squared dosage correlations for changed leads. |
| [Fine-mapping](finemap_comparison.tsv) | Conditional mapping and credible set overlap between builds. |
| [Cross-panel comparison](cross_panel_replication.tsv) | Within-study agreement between panels, with discovery and comparison panels specified. |
| [Software](versions.json) | Python package versions used in the build. |

In the comparison tables, `r3_` and `original` refer to 3.0. The prefixes `cand_` and `corrected` refer to the results installed in 3.1. In the [panel index](../panels.tsv), `r3` refers to the current build and `2020` identifies the historical analysis used in the paper. Counts sum panel–feature pairs, so a feature can contribute to multiple rows.

## Evidence for the label correction

**Which labels belong to the columns?** The [source trace](../../../release_3.1/pilot/check_splice_order.py) links the alignment file list and the junction extraction task to the study records. The task assigned a suffix to distinguish two libraries with the same base identifier. The LeafCutter library list and the normalized matrix header agreed. A later renaming step exchanged the two labels while leaving the numerical columns in place. We traced the first 24 introns through the historical inputs for each panel. The combined panel included both affected columns. Five other panels included one each. The African ancestry and second trimester panels included neither.

**Did the rebuild follow those records?** [ComBat](../../../release_3.1/pilot/rebuild.R) used the restored labels to adjust for study. For each intron, the [numerical check](../../../release_3.1/splicing/code/verify_corrected.R) estimated the relationship between raw and adjusted values from the other libraries in the same study. It then predicted each affected column in the existing adjusted matrix. The two columns were held out of this prediction step only. Both had contributed to the ComBat fit.

For each column, using the recorded library order reproduced all 6,547 adjusted chromosome 22 values within 1.8 × 10⁻¹⁵. Substituting the other library's raw values exceeded the 10⁻⁷ tolerance for every intron. This checks that the values followed the intended columns through adjustment. The test assumes the recorded library identities and cannot independently establish them.

We also matched the corrected pilot values after rank normalization to the mapping inputs, then refit all 52,376 chromosome 22 panel–intron associations at the reported lead using installed alternate-allele dosages and covariates. Effect directions agreed throughout. The largest absolute differences were 1.25 × 10⁻⁶ or less in slope and 6.42 × 10⁻⁵ or less in log₁₀ P. These checks test the library order and its use in mapping. They provide no independent RNA-to-DNA identity test for every donor. The 14 gene and transcript panels were carried forward by checksum.

## Choosing the significance threshold

Use `qval < 0.05` for the feature or grouped test of interest. We compared all 3,460,007 decisions in 36 permutation tables. In each table, `pval_true_df < pval_nominal_threshold` reproduced every stored call. An independent conversion of the threshold to the ordinary nominal P scale also reproduced every call. Only the eight splicing panels include files of converted cutoffs.

The [audit](threshold_audit.tsv) counts what would change if ordinary `pval_nominal` were compared directly with the fitted threshold. An extra call would pass that comparison despite failing the q-value rule. A missed call would fail it despite passing the q-value rule. These are potential analysis errors. No stored calls were changed.

| Test | Comparisons | Extra calls | Missed calls |
| --- | ---: | ---: | ---: |
| Gene and transcript features | 1,004,946 | 44,527 | 3 |
| Grouped transcripts | 179,672 | 12,686 | 1 |
| Introns | 2,161,387 | 57,515 | 4 |
| Grouped introns | 114,002 | 11,763 | 1 |

## How the comparison with the paper works

The original significant set consists of unique intron identifiers with q < 0.05. For the two sex-specific panels, use unique identifiers with at least one original permutation row at `fdr < 0.05`. Intersect the set with the tested features in each build. The fraction significant again is `replication_of_2020`. The estimate of π₁ among these features is one minus the smaller of 1 and twice the fraction with `pval_beta > 0.5`. These estimates compare analyses of overlapping data. The installation recomputed the 3.0 values as a check on the method, then calculated the 3.1 values from the corrected results. Other panels retain their original comparison values.

## Leads and numerical precision

Of the panel–intron pairs significant in 3.0, 101,627 retained the same lead variant in 3.1 and all of these retained the same effect direction. Another 8,589 changed lead. In 2,858 cases the old and new lead had squared dosage correlation below 0.8. Of those, 2,621 remained significant. Recheck prior locus-specific interpretations with the corrected results.

The audit compared exported minimum P values with the nominal P values in permutation files for 3,166,333 panel–feature pairs. Three differed by more than 0.006% in relative terms. Two were corrected splicing results in `sqtl_mixed`. The other was an inherited `isoqtl_mixed` result. Double-precision regression checks preserved the lead, direction and significance decision in each case. The original permutation results stand. The unrounded nominal pair file for the transcript was unavailable.

The indexed query check is separate. It tested one lead per autosome in each panel. The initial report retained the last chromosome's difference in its maximum column, although it tested every lookup against the limit. Replaying all 484 queries and taking the maximum across chromosomes gave a largest relative difference of 0.000967%. The 0.006% limit measures agreement between exports. It does not bound error relative to a double-precision fit. The [installed checks](installed_checks.tsv) express the differences as fractions.

## Coverage

The installation checked source and destination digests, sample and covariate alignment, all 16 converted cutoff tables and the chromosome lists in all 22 indexes. Association totals use feature-level variant counts, splicing conversion logs and the inherited 3.0 table audit. The install checks did not independently parse every association row or rerun genome-wide mapping. The lab copy retains the detailed logs, lookup rows and precision records. Only aggregate results are included here.
