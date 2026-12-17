"""stat_id must identify exactly one row (no network, never writes).

Why this file exists
--------------------
stat_id is the only human handle on a usage row, and it was not unique. The readout name is cut to
SLUG_LEN characters to build the suffix, and of the 62 readout names in the data two survive that cut
identically: "Fluorescence polarization" and "Fluorescence recovery after photobleaching (FRAP)" both
reduce to "Fluorescence". Their rows were issued the same stat_id -- 8 of the 174,175 rows in
December 2026, three of them created by the "any" effect view added days earlier.

Nothing broke, which is why it went unnoticed for so long: merge_into_data() matches rows on
(entry_id, scope_type, scope_id, stage, effect, readout), accepted paper evidence is keyed on the
readout name, tools/apply_review.py never reads stat_id, and the page is never sent the column at
all. tests/test_pipeline.py does assert the ids are unique, but over a synthetic fixture, so the real
file could violate the rule while the suite stayed green. That gap is what the data-level test below
closes.

readout_slug() keeps the readable prefix and appends a digest of the whole name when, and only when,
the prefix drops characters. The digest depends on that one name, so a readout's suffix never changes
because of what else is in the table -- which is the property worth pinning, more than any particular
suffix.
"""
import csv
import os
import sys
import unittest
from collections import Counter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))

import build_database as bd          # noqa: E402

USAGE_CSV = os.path.join(ROOT, "data", "usage_stats.csv")
CONDS_CSV = os.path.join(ROOT, "data", "condition_stats.csv")
REBUILD = ("Run `py scripts\\build_database.py --aggregate-only --merge` and then "
           "`py tools\\build_db.py`.")

# The pair that collided. Kept verbatim so a change to either label is noticed here.
CLASHED = ("Fluorescence polarization", "Fluorescence recovery after photobleaching (FRAP)")

csv.field_size_limit(10 ** 7)


def stat_ids(path):
    with open(path, encoding="utf-8-sig", newline="") as handle:
        return [row["stat_id"] for row in csv.DictReader(handle)]


def duplicates(ids):
    return sorted(name for name, n in Counter(ids).items() if n > 1)


class TestReadoutSlug(unittest.TestCase):

    def test_the_pair_that_collided_no_longer_does(self):
        first, second = (bd.readout_slug(name) for name in CLASHED)
        self.assertNotEqual(first, second,
                            "%r and %r still share the suffix %r" % (CLASHED[0], CLASHED[1], first))

    def test_a_name_short_enough_to_survive_is_left_alone(self):
        """Most ids should not change, so nothing is appended when nothing is lost."""
        self.assertEqual(bd.readout_slug("ITC"), "ITC")
        self.assertEqual(bd.readout_slug("CETSA"), "CETSA")

    def test_a_truncated_name_keeps_its_readable_prefix(self):
        slug = bd.readout_slug("Mass spectrometry")
        self.assertTrue(slug.startswith("Massspectrom"),
                        "%r lost the readable prefix" % slug)

    def test_the_suffix_depends_only_on_the_name(self):
        """Deterministic across runs and independent of the rest of the table: the same readout must
        give the same suffix, or every rebuild churns ids at random."""
        for name in CLASHED + ("Mass spectrometry", "ITC", "AlphaScreen / AlphaLISA"):
            with self.subTest(name=name):
                self.assertEqual(bd.readout_slug(name), bd.readout_slug(name))

    def test_punctuation_and_case_still_collapse(self):
        self.assertEqual(bd.readout_slug("SPR / BLI"), bd.readout_slug("SPR/BLI"))

    def test_every_readout_in_the_data_gets_a_distinct_suffix(self):
        """The real vocabulary, not a fixture: a new readout that clashes fails here."""
        with open(USAGE_CSV, encoding="utf-8-sig", newline="") as handle:
            names = {row["readout"] for row in csv.DictReader(handle)
                     if row["readout"] and not row["readout"].startswith("plate:")}
        slugs = {}
        for name in sorted(names):
            slug = bd.readout_slug(name)
            self.assertNotIn(slug, slugs,
                             "%r and %r both produce the suffix %r" % (name, slugs.get(slug), slug))
            slugs[slug] = name


class TestTheStoredIdsAreUnique(unittest.TestCase):
    """The published tables, not a fixture. tests/test_pipeline.py checks synthetic rows only."""

    def test_usage_stats_has_no_duplicate_stat_id(self):
        dupes = duplicates(stat_ids(USAGE_CSV))
        self.assertEqual(dupes, [],
                         "%d stat_id(s) in data/usage_stats.csv identify more than one row: %s. %s"
                         % (len(dupes), dupes[:5], REBUILD))

    def test_condition_stats_has_no_duplicate_stat_id(self):
        dupes = duplicates(stat_ids(CONDS_CSV))
        self.assertEqual(dupes, [],
                         "%d stat_id(s) in data/condition_stats.csv identify more than one row: %s"
                         % (len(dupes), dupes[:5]))


if __name__ == "__main__":
    unittest.main()
