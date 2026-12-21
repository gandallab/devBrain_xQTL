"""Regression tests for the public review and installation checks."""
import os
import unittest
from pathlib import Path
from unittest.mock import patch

import review_candidate as review

with patch.dict(os.environ, WEN_ROOT="synthetic", WEN_CANDIDATE="candidate"):
    import verify_release as verify


def good_report():
    return dict(
        checks_complete_exists=True, checks_complete_text="complete",
        sha256sums_entries=194, small_files_hashed_ok=186, integrity_failures=[],
        large_tables_checked={p: dict(bytes_match=True, tbi_ok=True) for p in review.PANELS},
        mixed_validation_archive_ok=12, mixed_validation_archive_fail=[],
        sample_lists_identical_to_r3=dict.fromkeys(review.PANELS, True),
        tabix_and_thresholds={
            p: dict(feature_cutoff_scale_ok=True, group_cutoff_scale_ok=True,
                    spotcheck_ok=80, spotcheck_fail=0) for p in review.PANELS
        },
    )


class CandidateReview(unittest.TestCase):
    def test_complete(self):
        review.require_integrity(good_report())

    def test_failed_checks_block_comparisons(self):
        panel = review.PANELS[0]
        failed = good_report()
        failed["sample_lists_identical_to_r3"][panel] = False
        with patch.dict(os.environ, CAND="build", REL="old", REVIEW_OUT="output"), \
                patch.object(review, "Path") as path, \
                patch.object(review, "check_integrity", return_value=failed), \
                patch.object(review, "read_tsv") as read:
            path.return_value.iterdir.return_value = []
            with self.assertRaisesRegex(RuntimeError, "sample lists"):
                review.main()
            read.assert_not_called()

    def test_missing_or_inconsistent_records(self):
        for key, bad in [
            ("checks_complete_exists", False), ("sha256sums_entries", 193),
            ("small_files_hashed_ok", 185), ("integrity_failures", ["HASH:example"]),
            ("large_tables_checked", {}), ("mixed_validation_archive_ok", 0),
            ("mixed_validation_archive_fail", ["example"]), ("tabix_and_thresholds", {}),
        ]:
            with self.subTest(field=key), self.assertRaises(RuntimeError):
                review.require_integrity({**good_report(), key: bad})
        for key, bad in [("spotcheck_ok", 79), ("spotcheck_fail", 1),
                         ("feature_cutoff_scale_ok", False), ("group_cutoff_scale_ok", False)]:
            report = good_report()
            report["tabix_and_thresholds"][review.PANELS[-1]][key] = bad
            with self.subTest(field=key), self.assertRaises(RuntimeError):
                review.require_integrity(report)


class ReleaseInventory(unittest.TestCase):
    def test_different_index_rejected_before_reading_entries(self):
        with patch.object(verify, "sha", return_value="changed"), \
                patch.object(verify, "hashes") as parse:
            with self.assertRaisesRegex(RuntimeError, "inventory index"):
                verify.check_inventory(Path("synthetic"))
            parse.assert_not_called()

    def test_metadata_is_checked_against_recorded_digests(self):
        summary = "docs/validation/installed_checks.tsv"
        inventory = {f"other/{n}": "ok" for n in range(80)}
        inventory.update({summary: "ok", "payload": "data"})
        with patch.object(verify, "sha", return_value="ok") as sha:
            self.assertEqual(verify.check_metadata(Path("."), inventory, {"payload"}), 81)
            self.assertEqual(sha.call_count, 81)
            sha.side_effect = lambda path: "changed" if str(path) == summary else "ok"
            with self.assertRaisesRegex(RuntimeError, "installed_checks"):
                verify.check_metadata(Path("."), inventory, {"payload"})
