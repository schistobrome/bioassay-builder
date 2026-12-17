"""The published data must say which labeling rules produced it (no network, never writes).

Why this file exists
--------------------
Every usage row carries `method_version`, which until now held only the build date ("bd-20261215").
That date does not say which version of the labeling rules produced the labels underneath the
numbers, and that is the first question asked whenever a figure moves. The December shift came from
rules6 -> rules7; the only record of it was TODO.md and the git log, neither of which travels with
the data. The rules version now goes into the same field, and tools/build_db.py lifts the distinct
values into docs/assay_db.json so the published file states its own provenance.

The dangerous part is the format, not the idea. merge_into_data() decides whether it may replace a
row by testing `method_version.startswith(AUTO_PREFIXES)`. A format that loses the "bd-" prefix
makes the next merge read every automatic row as hand-made and refuse to touch it -- the merge would
report "kept because they are yours" for the whole table and quietly stop updating. That invariant
is what most of this file pins.

meta.method_versions is read off the rows rather than imported from m2_label.RULES_VERSION, because
the constant describes the rules as they stand now, not the rules that produced the stored labels. A
bumped-but-not-yet-rerun checkout would otherwise publish a relabel that never happened -- the same
shape of fault as the page asking for an effect view no build ever wrote.
"""
import csv
import json
import os
import re
import sys
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))

import build_database as bd          # noqa: E402

USAGE_CSV = os.path.join(ROOT, "data", "usage_stats.csv")
PUBLISHED = os.path.join(ROOT, "docs", "assay_db.json")
BUILDER = os.path.join(ROOT, "scripts", "build_database.py")
REBUILD = "Run `py tools\\build_db.py`."

csv.field_size_limit(10 ** 7)


def method_versions_in_data():
    """The distinct method_version values across data/usage_stats.csv."""
    with open(USAGE_CSV, encoding="utf-8", newline="") as handle:
        return sorted({(row.get("method_version") or "").strip()
                       for row in csv.DictReader(handle)} - {""})


def published():
    with open(PUBLISHED, encoding="utf-8") as handle:
        return json.load(handle)


class TestMethodVersionStaysMergeSafe(unittest.TestCase):
    """The merge may only replace rows whose method_version starts with an automatic prefix."""

    def test_every_version_in_the_data_is_recognised_as_automatic(self):
        versions = method_versions_in_data()
        self.assertTrue(versions, "data/usage_stats.csv records no method_version at all")
        for version in versions:
            with self.subTest(version=version):
                self.assertTrue(
                    version.startswith(bd.AUTO_PREFIXES) or version == "m2-labels",
                    "method_version %r starts with none of AUTO_PREFIXES %r, so the next merge "
                    "would treat those rows as hand-made and refuse to replace them"
                    % (version, bd.AUTO_PREFIXES))

    def test_adding_a_rules_suffix_does_not_break_the_prefix_test(self):
        """The whole point of the format: the suffix goes on the end, never the front."""
        self.assertTrue("bd-20261217-rules7".startswith(bd.AUTO_PREFIXES))
        self.assertFalse("rules7-bd-20261217".startswith(bd.AUTO_PREFIXES))

    def test_the_builder_still_puts_the_prefix_first(self):
        """Code against code, so a reformat that moves the prefix fails here rather than silently
        at the next merge, which is six hours of rebuild away from anyone noticing."""
        with open(BUILDER, encoding="utf-8") as handle:
            line = [ln for ln in handle if re.match(r'\s*version\s*=\s*"bd-"', ln)]
        self.assertEqual(len(line), 1,
                         "the method_version line in build_database.py was renamed or reformatted; "
                         "this test needs updating along with it")
        self.assertIn("RULES_VERSION", line[0],
                      "method_version no longer records the labeling rules version")

    def test_the_rules_version_constant_exists_and_is_not_empty(self):
        rules = getattr(bd.m2, "RULES_VERSION", "")
        self.assertTrue(rules, "scripts/m2_label.py defines no RULES_VERSION to record")
        self.assertNotIn("-", rules,
                         "RULES_VERSION %r contains '-', which would make the method_version "
                         "format ambiguous to split on" % rules)


class TestThePublishedFileRecordsIt(unittest.TestCase):
    """docs/assay_db.json must state the provenance of the numbers beside it."""

    @classmethod
    def setUpClass(cls):
        cls.meta = published()["meta"]

    def test_meta_lists_the_method_versions(self):
        listed = self.meta.get("method_versions")
        self.assertIsInstance(listed, list,
                              "meta.method_versions is missing from docs/assay_db.json. " + REBUILD)
        self.assertTrue(listed, "meta.method_versions is empty. " + REBUILD)
        self.assertTrue(all(isinstance(v, str) for v in listed))

    def test_it_is_sorted_so_the_file_is_stable_between_builds(self):
        listed = self.meta.get("method_versions") or []
        self.assertEqual(listed, sorted(listed))

    def test_it_matches_what_the_data_actually_carries(self):
        """Read off the rows, so it cannot claim a relabel that never ran."""
        self.assertEqual(self.meta.get("method_versions"), method_versions_in_data(),
                         "docs/assay_db.json disagrees with data/usage_stats.csv about which "
                         "method versions produced the numbers. " + REBUILD)

    def test_every_published_version_is_automatic(self):
        for version in self.meta.get("method_versions") or []:
            with self.subTest(version=version):
                self.assertTrue(version.startswith(bd.AUTO_PREFIXES) or version == "m2-labels")


if __name__ == "__main__":
    unittest.main()
