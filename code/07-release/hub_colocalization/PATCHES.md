# Local patches on top of the pinned hub commit (see HUB_COMMIT)

## Patch 1: `verified_palindromes` (opt-in config key) in scripts/run_coloc.R, added 2026-11-25.
Regression test: tests/test_verified_palindromes.R. Diff of both patches: PATCH_hub.diff.

- Default behaviour is unchanged: without the key, every A/T and C/G SNP is dropped (`drop_palindromic`).
- With `"verified_palindromes": "<file of SNP IDs, one per line>"`, palindromic SNPs listed in the file are
  harmonised like any other SNP and labelled `keep_verified_palindrome` / `flip_trait2_verified_palindrome`
  in harmonization.tsv; run.json records the file md5 and `qc.verified_palindromes_kept`.
- The caller is responsible for strand verification. wen_coloc lists a palindrome only when
  (GWAS) MAF in UKB EUR 20k < 0.4 and |GWAS EAF - UKB frequency of the same allele| < 0.1, and
  (Wen QTL) the variant is coloc_usable, i.e. its hg38 REF was confirmed against the hg38 FASTA without a REF/ALT swap.
- Why: the pinned runner's unconditional palindrome drop removed 14% of the SCZ PGC3 association evidence at
  the AS3MT locus, so the 0.95 association-coverage gate stopped every pilot pair.
- All original hub tests (test_runner, test_adversarial, test_sampling_and_examples) pass with the patch.

## Patch 2: `association_gate` (opt-in, per trait), added 2026-11-26

- Default unchanged: each trait must retain its lead variant and >= `min_association_coverage` (0.95) of its regional ABF weight.
- With `"association_gate": {"trait1": {"proxy_r2_file": "<tsv snp, r2>", "min_proxy_r2": 0.8}}`, trait1 passes if its lead is
  retained OR a retained SNP has r2 >= min_proxy_r2 with the lead. The r2 file gives every trait1 SNP's r2 to the lead, computed
  from that trait's own LD panel; the runner rejects a file that does not contain its own lead with r2 = 1.
  run.json records `qc.association.<trait>.gate`, `best_retained_proxy`, `best_retained_proxy_r2` and still `abf_mass_retained`.
- wen_coloc applies it to the GWAS side only (UKB EUR 20k r2); the QTL side keeps the default gate. Why: every Wen panel lacks the
  ALT-major SNPs (~15-30% of common variants), so in a genome-wide SCZ PGC3 test 71% of pairs stopped at the default gate
  (44% with an untested GWAS lead, the rest with 60-94% of GWAS ABF weight retained) and only 36 of 136 loci gave any posterior.
- Regression test: tests/test_association_gate.R. All original hub tests pass with both patches.

Upstream: both patches are proposed to mgandal/AgentIc-bioskills (branch coloc-verified-palindromes); replace this copy when merged.
