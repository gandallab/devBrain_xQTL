"""Exercise the real output paths using synthetic, already-computed checkpoints."""
from contextlib import redirect_stdout
from io import StringIO
import os
from pathlib import Path
import runpy
import sys
import tempfile
import types
import unittest
from unittest.mock import Mock, patch

import pandas as pd
import pyarrow.parquet
from tq_common import AUTOSOMES, select_chromosomes


class Checkpoints(unittest.TestCase):
    def test_chromosome_selection(self):
        self.assertEqual(select_chromosomes("all"), AUTOSOMES)
        self.assertEqual(select_chromosomes(",".join(reversed(AUTOSOMES))), AUTOSOMES)
        self.assertEqual(select_chromosomes("22"), ("22",))
        for bad in ("", "1,1", "23", "0", "1,chr2"):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                select_chromosomes(bad)

    def test_panel_outputs_require_all_autosomes(self):
        # None of the mapping functions should run when checkpoints exist.
        tq = types.ModuleType("tensorqtl")
        tq.pgen = tq.cis = object()
        tq.post = types.SimpleNamespace(calculate_qvalues=Mock())
        tq.susie = types.ModuleType("tensorqtl.susie")
        tq.susie.susie = None
        modules = {"tensorqtl": tq, "tensorqtl.susie": tq.susie, "torch": types.ModuleType("torch")}
        panel = "sqtl_mixed"
        with tempfile.TemporaryDirectory() as tmp, patch.dict(sys.modules, modules), \
                patch.dict(os.environ, A=tmp, R=tmp), patch.object(sys, "path", sys.path.copy()):
            os.environ.pop("FM_OUT", None)
            os.environ.pop("PERM_FILE", None)
            os.environ.pop("TQ_COVFILE", None)
            inputs = Path(tmp, "inputs", panel)
            inputs.mkdir(parents=True)
            (inputs.parent / "manifest_r3.tsv").write_text("panel\tgenotype_set\nsqtl_mixed\tmixed\n")
            (inputs / "samples.txt").write_text("a\nb\n")
            (inputs / "covariates.tsv").write_text("term\ta\tb\nc\t1\t2\n")
            pd.DataFrame([["chr1", 0, 1, "f1", 0, 1]], columns=[
                "#chr", "start", "end", "phenotype_id", "a", "b"
            ]).to_csv(inputs / "pheno.bed.gz", sep="\t", index=False)
            for script, folder, prefix, extension, done in [
                ("run_perm.py", "perm", "feature", "feature.cis_perm", "perm.done"),
                ("run_finemap.py", "finemap", "independent", "cis_independent_qtl", None),
                ("run_susie_exact.py", "finemap_exact", "susie", "susie_cs", "susie_exact.done"),
            ]:
                out = Path(tmp, folder, panel)
                out.mkdir(parents=True)
                for chrom in AUTOSOMES:
                    row = pd.DataFrame(dict(phenotype_id=["f" + chrom], pval_beta=[.01], qval=[.02], cs_id=[1]))
                    if folder == "perm":
                        row = row.set_index("phenotype_id")
                    row.to_parquet(out / f"{prefix}.chr{chrom}.parquet")
                    if folder == "finemap_exact":
                        (out / f"calls.chr{chrom}.tsv").write_text("has_cs\tconverged\nTrue\tTrue\n")
                args = [script, panel] + ([str(out), "feature"] if folder == "perm" else [])
                target = out / f"{panel}.{extension}.tsv.gz"
                target.write_bytes(b"existing panel")
                for extra in (["22"], []):
                    with patch.object(sys, "argv", args + extra), redirect_stdout(StringIO()):
                        try:
                            runpy.run_path(str(Path(__file__).with_name(script)), run_name="__main__")
                        except SystemExit as exc:
                            self.assertEqual(exc.code, 0)
                    if extra:
                        self.assertEqual(target.read_bytes(), b"existing panel")
                        if folder == "perm":
                            tq.post.calculate_qvalues.assert_not_called()
                    else:
                        self.assertEqual(len(pd.read_table(target)), 22)
                    if done:
                        self.assertEqual((out / done).exists(), not extra)
            tq.post.calculate_qvalues.assert_called_once()
            self.assertEqual(len(tq.post.calculate_qvalues.call_args.args[0]), 22)
