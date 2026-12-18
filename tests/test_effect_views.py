"""The page and the pipeline must agree on the effect-view vocabulary (no network, never writes).

Why this file exists
--------------------
docs/app.js asks the usage data for one of five effect views. scripts/build_database.py decides
which views exist. Nothing connected the two, and they drifted: effView() returns "any" when the user
picks Degradation, EFFL carries wording for it ("all directions pooled"), basis() prints
"(no degradation-specific data)" and usageFor()'s last two fallback tiers look for it -- while
EFFECT_VIEWS defined only four views and not one of the 123,947 rows in data/usage_stats.csv carried
"any". Every assay card therefore lost its usage share, its readout ranking and its plate breakdown
for the whole Degradation path, silently, because a missing view and a protein with no data look
identical to the page.

The page cannot work around it. The four original views partition campaigns into inhibition,
activation, mixed and unspecified, which gives three independent equations for four unknowns: the
pooled total is inhibition + activation - mixed, and `mixed` is published nowhere. On EGFR/K1 the
numbers are 1937, 15, 1847 and 105, consistent (A-C == D-B == 90 unspecified) and still short one
equation. So the view has to come from the aggregation step, which is where this is fixed.

Two things are pinned here:

  * TestEffectViewVocabulary -- every view the page can ask for is a view the pipeline defines, and
    every view has user-facing wording. Code against code, so it holds whatever state the data is in.
  * TestEffectViewsPresentInData -- the published data actually carries every view the pipeline
    defines. This one fails while a rules or view change is waiting for its re-aggregate, which is
    the point: the code promising a view the data lacks is exactly the original defect.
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

# effView() and EFFL live in app.js, which is where the page's JavaScript went on 2026-12-18 when
# docs/index.html was split into markup, app.css and app.js.
PAGE = os.path.join(ROOT, "docs", "app.js")
USAGE_CSV = os.path.join(ROOT, "data", "usage_stats.csv")
SHARD_DIR = os.path.join(ROOT, "docs", "usage")
REBUILD = ("Run `py scripts\\build_database.py --aggregate-only --merge` and then "
           "`py tools\\build_db.py`.")

csv.field_size_limit(10 ** 7)


def page_source():
    with open(PAGE, encoding="utf-8") as handle:
        return handle.read()


def views_the_page_requests(src):
    """Every string effView() can return.

    Read out of the page rather than hard-coded here, so that adding a branch to effView() without
    adding the view to the pipeline fails this file instead of passing it."""
    body = re.search(r"function effView\(\)\{(.*?)\n\}", src, re.S)
    assert body, "effView() not found in docs/app.js -- this test needs updating"
    return set(re.findall(r'return[^;]*?"([a-z_]+)"', body.group(1))) | set(
        re.findall(r'\?"([a-z_]+)":"([a-z_]+)"', body.group(1))[0]
        if re.findall(r'\?"([a-z_]+)":"([a-z_]+)"', body.group(1)) else set())


def effl_keys(src):
    """The keys of EFFL, the map of view -> the wording a card shows under "based on"."""
    block = re.search(r"const EFFL=\{(.*?)\};", src, re.S)
    assert block, "EFFL not found in docs/app.js -- this test needs updating"
    return set(re.findall(r'(?:^|,|\{)\s*([a-z_]+)\s*:', block.group(1)))


class TestEffectViewVocabulary(unittest.TestCase):
    """The page and the pipeline, checked against each other and nothing else."""

    def setUp(self):
        self.src = page_source()

    def test_the_page_asks_only_for_views_the_pipeline_defines(self):
        asked = views_the_page_requests(self.src)
        defined = set(bd.EFFECT_VIEWS)
        self.assertTrue(asked, "parsed no views out of effView(); the parser needs updating")
        missing = sorted(asked - defined)
        self.assertEqual(missing, [], "docs/app.js asks for effect view(s) that "
                                      "build_database.py does not define: %s. A card then shows no "
                                      "usage at all, which looks the same as a protein with no "
                                      "data." % missing)

    def test_degradation_asks_for_a_view_that_exists(self):
        """The specific path that was broken, named so a regression is unmistakable."""
        self.assertIn("any", bd.EFFECT_VIEWS,
                      "effView() returns \"any\" for Degradation, so the pipeline must define it")

    def test_the_pooled_view_covers_every_direction(self):
        """"any" has to mean all directions pooled, which is what EFFL promises the reader."""
        self.assertEqual(set(bd.EFFECT_VIEWS["any"]),
                         {"inhibition", "activation", "mixed", "unspecified"})

    def test_every_view_has_wording_on_the_card(self):
        no_wording = sorted(set(bd.EFFECT_VIEWS) - effl_keys(self.src))
        self.assertEqual(no_wording, [], "EFFL in docs/app.js has no wording for view(s) %s, so "
                                         "basis() would print \"undefined\" under the meter"
                                         % no_wording)

    def test_every_view_has_a_short_code_for_the_stat_id(self):
        missing = sorted(set(bd.EFFECT_VIEWS) - set(bd.EFFECT_SHORT))
        self.assertEqual(missing, [], "EFFECT_SHORT has no stat_id code for %s, so aggregation "
                                      "raises KeyError" % missing)

    def test_the_short_codes_are_distinct(self):
        """Two views sharing a code would silently overwrite each other's rows: the stat_id is the
        key the merge matches on."""
        codes = [bd.EFFECT_SHORT[v] for v in bd.EFFECT_VIEWS]
        self.assertEqual(len(codes), len(set(codes)), "duplicate stat_id codes: %s" % codes)


class TestEffectViewsPresentInData(unittest.TestCase):
    """The published data carries every view the pipeline defines.

    Expected to fail between a view being added and the re-aggregate being run. The failure message
    says which command to run."""

    def test_usage_stats_carries_every_view(self):
        if not os.path.exists(USAGE_CSV):
            self.skipTest("data/usage_stats.csv not present")
        with open(USAGE_CSV, newline="", encoding="utf-8-sig") as handle:
            present = {(r.get("effect") or "").strip() for r in csv.DictReader(handle)}
        missing = sorted(set(bd.EFFECT_VIEWS) - present)
        self.assertEqual(missing, [], "data/usage_stats.csv has no rows for effect view(s) %s. "
                                      "Either the view is new and the data is waiting for its "
                                      "re-aggregate, or a view was removed from the pipeline. %s"
                                      % (missing, REBUILD))

    def test_a_published_shard_carries_every_view(self):
        """docs/ is what visitors get, so a view present in data/ but missing from the shards is
        still broken for every user."""
        path = os.path.join(SHARD_DIR, "gene", "EGFR.json")
        if not os.path.exists(path):
            self.skipTest("docs/usage/gene/EGFR.json not present")
        with open(path, encoding="utf-8") as handle:
            shard = json.load(handle)
        col = shard["columns"].index("effect")
        present = {row[col] for row in shard["rows"]}
        missing = sorted(set(bd.EFFECT_VIEWS) - present)
        self.assertEqual(missing, [], "the published EGFR shard has no rows for effect view(s) %s, "
                                      "so the page shows an empty card for them. %s"
                                      % (missing, REBUILD))


if __name__ == "__main__":
    unittest.main()
