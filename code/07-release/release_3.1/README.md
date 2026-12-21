# Release 3.1 analysis code

[Release guide](../docs/release_3.1/README.md) · [Aggregate validation results](../docs/release_3.1/validation/README.md) · [Source records](sources.tsv)

This directory documents the correction of two library labels and the rebuild of all eight splicing panels. The 14 gene and transcript panels, genotypes, annotations and gene prediction weights come from 3.0. Individual-level inputs, full association results and installation records stay on Respublica.

## Check the public files

From `code/07-release/release_3.1`, run the following with Python 3.11 or later. The first command uses only the standard library. It checks the exact file digests recorded in [sources.tsv](sources.tsv) and compares panel, significance and refit summaries. The unit tests use synthetic inputs and require NumPy, SciPy, pandas and PyArrow. The library-order test uses base R.

```sh
python3 -B check_public.py
for suite in pilot splicing/code splicing/scripts precision validation
do
    (cd "$suite" && python3 -B -m unittest discover -v) || exit 1
done
(cd pilot && Rscript --vanilla test_library_order.R)
```

## Follow the analysis

| Step | Scripts and scope |
| --- | --- |
| Trace the reversal | [check_splice_order.py](pilot/check_splice_order.py) checks historical library headers and the derived matrices. [library_order.R](pilot/library_order.R) infers the reversed pair from the controlled headers and rejects other changes. |
| Reconstruct the values | [rebuild.R](pilot/rebuild.R) checks the data rows with [check_rows.sh](pilot/check_rows.sh) and adjusts for study with ComBat. [original.R](pilot/original.R), [factors.R](pilot/factors.R) and [scan.py](pilot/scan.py) support the chromosome 22 comparison. |
| Check the assignments | [verify_corrected.R](splicing/code/verify_corrected.R) tests both assignments against held-out columns and compares the corrected values and factors with the panel copies. |
| Prepare panels | [build.py](splicing/code/build.py), [source.R](splicing/code/source.R) and [variants.py](splicing/code/variants.py) prepare phenotypes, covariates and variant lookups. [gate.py](splicing/code/gate.py) checks the resulting inputs against the pilot. |
| Map and export | [Mapping scripts](splicing/scripts/) run nominal, permutation and conditional tests, SuSiE fine-mapping and conversion to indexed tables. The scripts retain the 3.0 names and file conventions used by 3.1. [verify_perm.py](splicing/code/verify_perm.py) converts thresholds to the ordinary nominal P scale and checks decisions. |
| Investigate numerical differences | [check_results.py](splicing/code/check_results.py) retains the original 0.006% limit. It stops on the two mixed splicing discrepancies. [Precision checks](precision/) and [validate_transcript.py](validation/validate_transcript.py) document the targeted follow-up for these and the separate inherited transcript discrepancy. |
| Compare versions and verify installation | [review_candidate.py](validation/review_candidate.py) compares 3.0 with the corrected candidate. [panels.py](validation/panels.py), [stage.py](validation/stage.py), [audit.py](validation/audit.py) and [verify_release.py](validation/verify_release.py) check the counts, file records and installed copies. |

## Checks with authorized data access

With only the installed lab dataset, follow the [checksum instructions](../docs/release_3.1/README.md#verify-a-lab-copy). The checks below also require the restricted build archives. The corrected phenotype matrices and the chromosome 22 pilot inputs are tracked in separate checksum lists outside the installed dataset.

Run on a Respublica compute node in a new private working directory. Export `SRC` as the absolute path of this code directory and `WEN_ROOT` as the parent of the two GRCh38 releases. For the archive paths, export `WEN_CANDIDATE` as the verified eight-panel build and `D` as the verified chromosome 22 pilot. The two table comparisons write aggregate results in the current directory. Use the [recorded environment](../docs/release_3.1/validation/versions.json) and keep assertions enabled.

```sh
set -eu
umask 077
release="$WEN_ROOT/release-3.1-GRCh38"
python3 -B "$SRC/validation/verify_release.py"
python3 -B "$SRC/validation/threshold_check.py"
cmp threshold_audit.tsv "$release/docs/validation/threshold_audit.tsv"
python3 -B "$SRC/validation/pairing.py"
cmp pairing.tsv "$release/docs/validation/pairing.tsv"
```

The first check verifies the published inventory digest, the three inventory files, all 81 metadata files, file sizes and the source records for the 532 data files. Use the full checksum command to verify the data bytes. The remaining checks compare the significance calls and chromosome 22 regressions with the installed summaries.

## Build inputs and provenance

The historical build requires the original controlled inputs, working directories, checkpoints and software. Several scripts verify specific file digests and job records. Site launchers, deployment writers and the original 3.0 build are outside this directory. The table below identifies the variables used at each stage.

In this copy, a chromosome subset given to `run_perm.py`, `run_finemap.py` or `run_susie_exact.py` only creates or resumes chromosome checkpoints. Rerun with all 22 autosomes to calculate panel-wide q-values and assemble the final tables. Keep the scripts together with this version of `tq_common.py`. Use a new workspace whenever the panel, inputs or model settings change because the mapping scripts reuse existing checkpoints.

Run `review_candidate.py` with a new or empty `REVIEW_OUT` directory. If the inventory, precision archive, donor lists, cutoffs or indexed lookups fail the audit, the script stops before writing comparison tables. Inspect `integrity.json` in that directory for the completed audit checks.

| Stage | Environment and working files |
| --- | --- |
| Original inputs | `W` points to the historical source with `eqtl_new` and `sqtl_new`. `S` points to the historical mapping workspace, `R` to the 3.0 installation and `X` to the reconstructed matrices. R analysis uses data.table and sva. |
| Pilot | `J` is the pilot working directory, `PANEL` the panel name and `INPUTS` the pilot inputs. Run reconstruction beside the pilot helpers in private scratch. Its outputs include individual-level data. |
| Mapping | `A` is the working build, `P` the panel name. The build expects `tq_common.py` in `$A/rawcode`, mapping modules in `$A/scripts` and the verified pilot scan under `$D/code/archive`. The variant array uses task indices 1 through 4 for mixed, EUR, AMR and AFR. Conversion uses GNU sort, bgzip and tabix. |
| Review and precision | `CAND` is the corrected build, `REL` is the 3.0 installation and `REVIEW_OUT` is a new private review directory. The precision checks also use `WEN_SCRATCH`, the original scratch parent. |
| Assembly | The command-line entry point of `audit.py` checks a staged tree before installation. Its `audit_panels` function also accepts the installed directory with the original copy receipts and metadata. Use `verify_release.py` for the post-installation checks. |

In [sources.tsv](sources.tsv), `repository_file` is relative to this directory. `installed_file` and `installed_sha256` refer to the file in the lab release. The `exact` rows are identical copies. The `adapted` rows include changes to paths, tool lookup, verification, chromosome checkpoint handling or omission of deployment operations and locus-specific reports. Their digests identify the archived originals. The pilot reconstruction, supplemental checks, tests and this guide provide additional context. The public pilot uses the source headers to recover the pair without publishing donor labels.
