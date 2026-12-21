# Wen et al. 2024 lab releases

**Use [Release 3.1](docs/release_3.1/README.md) for new GRCh38 analyses.** It corrects the splicing library assignments and replaces all eight splicing panels. Revisit earlier splicing analyses that depended on lead variants, effect estimates, significance or fine-mapping. The 14 gene and transcript panels are unchanged from 3.0.

| Purpose | Version and resources |
| --- | --- |
| New analyses on Respublica | [3.1 guide](docs/release_3.1/README.md), [panel index](docs/release_3.1/panels.tsv), [analysis code](release_3.1/README.md) and [validation](docs/release_3.1/validation/README.md) |
| Reproduce the first GRCh38 rebuild | 3.0, retained alongside 3.1 on Respublica |
| Reproduce the paper or the historical colocalization workflow | [2.1 guide](docs/README.md) and [2.1 quick start](docs/QUICKSTART_coloc.md) |

The lab dataset stays on Respublica. This repository contains analysis code, documentation and aggregate checks. The [changelog](docs/CHANGELOG.md) records the version history.

## Historical 2.1 workflow

The `wen_coloc` command uses 2.1. A directory change alone would use the wrong sample selection and genotype paths for 3.1. Both 2.1 and 3.0 retain the earlier splicing assignments.

| path | contents |
|---|---|
| `wen_coloc/` | one-command SuSiE-coloc of any EUR GWAS against all 20 coloc-ready panels (SLURM). Installed copy: `tools/wen_coloc/` in the release |
| `hub_colocalization/` | the hub colocalization runner pinned at mgandal/AgentIc-bioskills `a66a3c3`, with the two opt-in patches in `PATCHES.md` |
| `build/` | scripts that built the release tables (variant tables, feature annotation, untested variants, panel sample lists, coloc-ready conversion and validation; `fix_strand_flag.py` for release 1.2) |
| `docs/` | copies of the release `README.md`, `QUICKSTART_coloc.md`, `CHANGELOG.md` and the SCZ example README |

See the [historical quick start](docs/QUICKSTART_coloc.md) for the 2.1 command.
