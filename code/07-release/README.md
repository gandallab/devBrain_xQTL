# 07-release: lab release of the Wen et al. 2024 summary statistics

Code behind the curated release on Respublica, `/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024/`
(GRCh38 coloc-ready eQTL/isoQTL/sQTL tables, variant and feature annotation, and a one-command SuSiE-coloc tool).
The data stay on Respublica; this folder holds only code and the release documentation.

| path | contents |
|---|---|
| `wen_coloc/` | one-command SuSiE-coloc of any EUR GWAS against all 20 coloc-ready panels (SLURM). Installed copy: `tools/wen_coloc/` in the release |
| `hub_colocalization/` | the hub colocalization runner pinned at mgandal/AgentIc-bioskills `a66a3c3`, with the two opt-in patches in `PATCHES.md` |
| `build/` | scripts that built the release tables (variant tables, feature annotation, untested variants, panel sample lists, coloc-ready conversion and validation; `fix_strand_flag.py` for release 1.2) |
| `docs/` | copies of the release `README.md`, `QUICKSTART_coloc.md`, `CHANGELOG.md` and the SCZ example README |

Usage and the full method are in `docs/QUICKSTART_coloc.md` and `docs/README.md`.
