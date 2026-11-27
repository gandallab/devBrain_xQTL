# Running two-trait regional colocalization

The hub-authored `scripts/run_coloc.R` executes `coloc.abf` or `coloc.susie` from
prepared regional summary statistics. It does not install software, fetch controlled
data, infer ancestry/build, or replace missing results with examples. Install R,
`coloc`, `susieR` (for SuSiE), and `jsonlite` in the analysis environment.

```bash
Rscript skills/pipelines/colocalization/scripts/run_coloc.R \
  --config analysis/coloc.json --out analysis/runs/locus1-attempt1
```

Paths in the config resolve relative to the config file. Use a new or empty output
directory on each attempt, including retries after failure. Run one region and one
trait pair per config; a batch controller must account for every planned pair,
including `failed`, `review_required`, and `unresolved` runs.

## Inputs

Each trait is a tab-separated file with these exact column names:

```text
snp chr position effect_allele other_allele beta se
```

The header above is space-separated for display; files must use tabs. Optional
`maf` is minor-allele frequency, **not EAF**, in (0, 0.5]. Column names must be unique.
IDs must be unique and consistent between traits and LD. Each chromosome,
position and unordered allele pair must also be unique: aliases and swapped
copies of the same normalized variant are rejected, including in LD metadata.
Different allele pairs at a shared position are distinct variants.
Use normalized, biallelic variants on the same
forward reference strand; normalize indels and resolve multiallelic sites upstream.
`beta` is log OR for case-control data; convert OR before running. `se` is SE,
not variance. Use full regional statistics, not significant hits, credible sets,
or TWAS weights alone. Source/release and ancestry are explicit metadata.

```json
{
  "method": "abf",
  "build": "GRCh38",
  "region": {"chr": "1", "start": 1000000, "end": 2000000},
  "trait1": {
    "file": "gwas.tsv", "type": "cc", "N": 50000, "s": 0.3,
    "build": "GRCh38", "ancestry": "EUR", "source": "study accession and release"
  },
  "trait2": {
    "file": "qtl.tsv", "type": "quant", "N": 800, "sdY": 1,
    "build": "GRCh38", "ancestry": "EUR", "source": "QTL dataset, tissue, release"
  },
  "p1": 0.0001, "p2": 0.0001, "p12": 0.000005,
  "p12_grid": [0.0000001, 0.0000005, 0.000001, 0.000005, 0.00001],
  "h4_threshold": 0.8, "min_snps": 20, "min_overlap": 0.8,
  "min_association_coverage": 0.95
}
```

This config describes the format; it is not a real locus or dataset. Set `sdY=1`
only for a standardized quantitative phenotype. Otherwise provide measured sdY,
or omit it and supply MAF so coloc estimates it from MAF, N, and varbeta. N is the
analyzed sample size, not population size; the runner accepts one N per trait.
Material per-variant N variation, mixed ancestry, and substantial sample overlap
need a separate methodological assessment; this runner does not model them.

## Harmonization and overlap

The runner subsets both traits to the same explicit region, rejects duplicate IDs
and conflicting positions, accepts exact allele matches or swaps (negating trait 2
beta), and excludes palindromic SNPs and incompatible allele pairs. It does not
guess strand complements. Every exclusion is recorded in `harmonization.tsv`.

Palindromic SNPs are dropped by default. A caller that has verified strand on both
traits may opt in with `"verified_palindromes": "<file>"` (one SNP ID per line; path
relative to the config). Listed palindromic SNPs are then harmonized like any other
SNP and labelled `keep_verified_palindrome` or `flip_trait2_verified_palindrome` in
`harmonization.tsv`; `run.json` records the file md5 and
`qc.verified_palindromes_kept`. The runner does not verify strand itself. A
defensible list keeps a palindrome only if both datasets carry reference-genome
(forward-strand) alleles and the effect-allele frequency agrees with the LD panel
(for example MAF < 0.4 and |EAF difference| < 0.1). Without the list, palindromes
can account for 10-15% of a GWAS locus' ABF weight and trip
`min_association_coverage`.
For standard ABF coloc, beta-sign swaps do not change the posterior, but identity,
build, and allele checks still guard variant matching. Signs are essential for LD
methods and for direction-of-effect interpretation.

The defaults require 20 retained SNPs and 80% retention relative to **each** trait's
regional input. Before inference, the runner also checks each original regional
input for association evidence lost through intersection, allele exclusions or
missing LD. At least one tied strongest variant by |beta/SE| must remain, and
the retained variants must account for at least 95% of that trait's normalized
marginal ABF weight (`min_association_coverage`). Otherwise the run stops as
`review_required` with no coloc posterior. Inspect `association_coverage.tsv`
and the per-trait lead and ABF mass metrics in `run.json`.

Opt-in proxy gate: `"association_gate": {"trait1": {"proxy_r2_file": "<file>", "min_proxy_r2": 0.8}}`
replaces the lead + ABF-mass rule for that trait only. The trait passes if its lead is retained or a
retained SNP has r2 >= `min_proxy_r2` with the lead; the file lists every SNP's r2 to the lead from the
trait's own LD panel and must contain the runner's lead with r2 = 1. `run.json` records the gate,
best retained proxy, its r2 and the retained ABF mass. Use it only when variants are missing
systematically from the other dataset (for example a QTL panel that never tested some variants), and
report proxy-gated results as such: posteriors then rest on an incomplete variant set.

ABF weights come from `coloc::finemap.abf` on the full regional input, normalized
over variants after excluding the null row. They are conditional single-causal
evidence weights, not an association probability or SuSiE credible-set coverage.
The checks are conservative operational policies; there is no universal power
or completeness guarantee. They do not establish coverage of every secondary
signal or detect causal variants missing from both input files. Inspect full
regional signals, including secondary signals, before interpretation. Do not
lower the coverage threshold simply to recover a shared-signal claim.

Aligned exports contain the canonical input fields, optional `maf`, and `z`
recomputed from aligned beta/SE. Extra input columns, including existing z/EAF,
are omitted and listed in `qc.trait1.omitted_columns` or its trait2 counterpart.
Original data remain in the checksummed input files; their allele-dependent
columns must not be copied onto aligned alleles without separate harmonization.

## SuSiE with separate LD per trait

Set `method` to `susie`, optionally set integer `L` (default 10), and add an `ld`
object within **each** trait. They may refer to the same panel when justified:

```json
{
  "matrix": "ld/region.r.tsv",
  "variants": "ld/region.variants.tsv",
  "build": "GRCh38", "ancestry": "EUR", "measure": "signed_r",
  "source": "panel release, source URL, extraction command and counted-allele convention"
}
```

`matrix` is a numeric square, tab/whitespace-separated matrix with **no header or
row names**. `variants` is a TSV with `snp, chr, position, counted_allele,
other_allele`, ordered exactly like both matrix axes. LD ancestry must equal that
trait's ancestry label. Build labels must match throughout. These checks rely on
truthful provenance; matrix values alone cannot establish their biological origin.

The runner checks finite entries, symmetry, unit diagonal, correlation bounds,
and positive semidefiniteness; limits each dense input to 10,000 variants;
reorders by SNP ID; and transforms signed LD to the
harmonized effect alleles using `D R D`. It neither repairs a materially invalid
matrix nor accepts `r2` as the declared measure. Negative entries are **not required**:
a valid signed-r matrix can contain only positive entries. Labeling r² as signed_r
cannot reliably be detected from values alone.

LD/z diagnostics run for each trait. Diagnostic errors fail the run; flagged
allele-switch candidates or estimated s above `max_s` (default 0.05) produce
`review_required` without computing coloc posteriors. This threshold is a review
policy, not a universal statistical cutoff. Investigate rather than automatically
raising it. SuSiE must converge; missing credible sets are reported as unresolved.
Residual variance estimation stays FALSE for external reference LD. Prefer
in-sample LD when available. See [UKBB/SBayesRC panels](ld-reference-panels.md).

## Outputs and interpretation

- `run.json`: status, effective config, versions, source paths/checksums, QC,
  captured warnings, and failure/review reason. Read this before using any artifact.
- `harmonization.tsv` and `trait{1,2}_aligned.tsv`: retained data and exclusion audit.
- `association_coverage.tsv`: original regional lead flags, normalized ABF weights
  and retention, updated after any LD exclusions; available on coverage review.
- `summary.tsv`: H0–H4, nsnps, operational threshold flag and interpretation;
  SuSiE rows identify credible-set pairs.
- `sensitivity.tsv`: all posteriors at each requested p12, including the baseline.
  SuSiE fits are reused; only the coloc comparison is rerun. This is a discrete
  sensitivity grid; no passing points means no supported range on that grid.
- `coloc_result.rds`, and `susie_fits.rds` for SuSiE: native results for inspection.

`complete` means computation succeeded. It does not certify scientific correctness,
mediation, gene causality, tissue specificity, or clinical validity. `unresolved`
means no comparable credible-set pairs; it must not be relabeled as H3 support.
All posteriors are conditional on the analyzed variants, model, and priors.
Report H0–H4 and prior sensitivity for each signal pair; pre-specify the threshold.
For regional and prior sensitivity plots use native objects with
`coloc::plot_dataset` and `coloc::sensitivity` (with `row=` for each SuSiE pair).
Re-run with justified alternative windows to assess window sensitivity.

## Validation boundary

Run these suites from the hub root:

```bash
Rscript skills/pipelines/colocalization/tests/test_runner.R
Rscript skills/pipelines/colocalization/tests/test_adversarial.R
Rscript skills/pipelines/colocalization/tests/test_sampling_and_examples.R
```

They cover native posterior agreement, input ambiguity, lost lead/evidence gates,
aligned exports, correctly scaled `z ~ N(R*ncp, R)` simulations, diagnostic review
outcomes and unresolved example branches. The sampling suite includes all 50
pre-specified draws at the unchanged 0.05 review threshold and prints completion
and review counts; it does not select only draws that pass diagnostics. A review
trigger can occur with correctly matched LD due to sampling variation, so it is
an investigation request, not proof of an allele or ancestry error.
These synthetic checks do not validate a real QTL cohort or downloaded UKBB panel.
