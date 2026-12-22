"""Tests for the measured HTS-suitability level (no network, never touches data/).

Until 2 December 2026 the "HTS suitability" meter was `assays.csv`'s `screening_suitability`: a
five-level curator judgment with no rubric written down anywhere in the repository. It is now
counted from public screening deposits by scripts/screening_from_pubchem.py, published per entry by
tools/build_db.py, and rendered by docs/app.js with the evidence beside it.

What has to hold, and what is pinned here:

  * a level is one of the five, and its evidence cannot be self-contradictory (more screens than
    records), because the page prints both and a reader is invited to check them against PubChem;
  * an entry with no measured level is absent from the block, never present with a zero: the page
    says there is not enough screening data, which is a different claim from "not screenable";
  * the build refuses a row that names an entry which does not exist, carries a level outside the
    five, counts something that is not a whole number, or repeats an entry;
  * the thresholds live in data/config.json, so the cutoffs can be read and changed without
    reading Python, and the published config still carries them for the glossary to quote;
  * the two curator ratings have really gone from the published file and from the page - including
    out of the ordering, so the page cannot sort by a number it no longer shows.
"""
import csv
import json
import os
import re
import sys
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "tools"))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import build_db  # noqa: E402
import screening_from_pubchem as sfp  # noqa: E402

LEVELS = ("very_low", "low", "moderate", "high", "very_high")
PUBLISHED = os.path.join(ROOT, "docs", "assay_db.json")
TABLE = os.path.join(ROOT, "data", "screening_stats.csv")
# The page is markup in docs/index.html and JavaScript in docs/app.js since 2026-12-18.
# Every check below asks whether a string is on the page, so both halves are read: naming
# one file would let a later edit pass an assertNotIn by moving the string to the other.
PAGE = (os.path.join(ROOT, "docs", "index.html"), os.path.join(ROOT, "docs", "app.js"))


def row(entry="K1", level="high", **over):
    r = {"stat_id": entry + "-screening", "entry_id": entry, "level": level, "score": "42.0",
         "basis_readout": "TR-FRET / HTRF", "n_readouts": "3", "n_records": "100",
         "n_screening": "40", "screening_share": "0.4", "n_primary": "10", "n_uhts": "25",
         "n_plate_1536": "5", "readout_labels": "TR-FRET / HTRF; Radiometric",
         "source": "test", "retrieved_on": "2026-12-02", "method_version": "scr-20261202",
         "notes": ""}
    r.update(over)
    return r


def block(rows, entries=("K1", "K3")):
    """Run the build's reader over some rows, collecting the errors instead of exiting."""
    build_db.ERRORS.clear()
    build_db.WARNINGS.clear()
    out = build_db.screening_block(rows, set(entries))
    return out, list(build_db.ERRORS)


class TestWhatTheBuildAccepts(unittest.TestCase):
    def test_a_good_row_is_published_with_its_evidence(self):
        out, errs = block([row()])
        self.assertEqual(errs, [])
        self.assertEqual(out["K1"]["level"], "high")
        self.assertEqual(out["K1"]["n_records"], 100)
        self.assertEqual(out["K1"]["n_screening"], 40)
        self.assertEqual(out["K1"]["basis_readout"], "TR-FRET / HTRF")
        self.assertEqual(out["K1"]["readout_labels"], ["TR-FRET / HTRF", "Radiometric"])

    def test_the_counts_arrive_as_numbers_not_strings(self):
        """The page formats them with toLocaleString and compares them, so they cannot be text."""
        out, _ = block([row()])
        for key in ("n_records", "n_screening", "n_primary", "n_uhts", "n_plate_1536",
                    "n_readouts"):
            self.assertIsInstance(out["K1"][key], int, key)

    def test_every_one_of_the_five_levels_is_accepted(self):
        for level in LEVELS:
            with self.subTest(level=level):
                out, errs = block([row(level=level)])
                self.assertEqual(errs, [])
                self.assertEqual(out["K1"]["level"], level)


class TestWhatTheBuildRefuses(unittest.TestCase):
    def test_a_row_for_an_entry_that_does_not_exist(self):
        out, errs = block([row(entry="NOPE")])
        self.assertEqual(out, {})
        self.assertTrue(any("no such entry" in e for e in errs), errs)

    def test_a_level_outside_the_five(self):
        for bad in ("medium", "High", "", "4"):
            with self.subTest(level=bad):
                out, errs = block([row(level=bad)])
                self.assertEqual(out, {})
                self.assertTrue(any("level must be one of" in e for e in errs), errs)

    def test_a_count_that_is_not_a_whole_number(self):
        for col in ("n_records", "n_screening", "n_readouts"):
            with self.subTest(column=col):
                out, errs = block([row(**{col: "lots"})])
                self.assertEqual(out, {})
                self.assertTrue(any("whole number" in e for e in errs), errs)

    def test_more_screens_than_records(self):
        """The page prints 'k of N', so k > N would be a visible contradiction."""
        out, errs = block([row(n_records="10", n_screening="11")])
        self.assertEqual(out, {})
        self.assertTrue(any("more than n_records" in e for e in errs), errs)

    def test_two_rows_for_one_entry(self):
        out, errs = block([row(level="high"), row(level="low")])
        self.assertTrue(any("two rows for the same entry" in e for e in errs), errs)

    def test_a_blank_entry_id(self):
        out, errs = block([row(entry="")])
        self.assertEqual(out, {})
        self.assertTrue(any("no entry_id" in e for e in errs), errs)


class TestAnEntryWithNoMeasurement(unittest.TestCase):
    def test_it_is_absent_rather_than_zero(self):
        """'Not enough data' and 'not screenable' are different claims; only absence can say the
        first, so a missing entry must never be filled in with a zero."""
        out, _ = block([row(entry="K1")], entries=("K1", "K3"))
        self.assertIn("K1", out)
        self.assertNotIn("K3", out)

    def test_the_build_says_so_without_calling_it_a_warning(self):
        """There is nothing to fix in the data, so it must not spend a warning on every build."""
        build_db.ERRORS.clear()
        build_db.WARNINGS.clear()
        build_db.screening_block([row(entry="K1")], {"K1", "K3"})
        self.assertEqual(list(build_db.WARNINGS), [])
        self.assertEqual(list(build_db.ERRORS), [])


class TestTheThresholds(unittest.TestCase):
    def test_they_live_in_config_and_are_ordered_highest_first(self):
        with open(os.path.join(ROOT, "data", "config.json"), encoding="utf-8") as h:
            cfg = json.load(h)
        levels = cfg["screening"]["levels"]
        self.assertEqual([n for n, _ in levels], list(reversed(LEVELS)))
        floors = [f for _, f in levels]
        self.assertEqual(floors, sorted(floors, reverse=True))
        self.assertEqual(floors[-1], 0)
        self.assertGreaterEqual(cfg["screening"]["min_records"], 1)

    def test_level_of_puts_a_count_in_the_right_band(self):
        levels = [("very_high", 100), ("high", 30), ("moderate", 10), ("low", 3), ("very_low", 0)]
        for count, want in ((292, "very_high"), (100, "very_high"), (99, "high"), (30, "high"),
                            (29, "moderate"), (10, "moderate"), (9, "low"), (3, "low"),
                            (2, "very_low"), (0, "very_low")):
            with self.subTest(count=count):
                self.assertEqual(sfp.level_of(count, levels), want)

    def test_the_published_config_still_carries_them_for_the_glossary(self):
        with open(PUBLISHED, encoding="utf-8") as h:
            db = json.load(h)
        self.assertIn("screening", db["config"])
        self.assertTrue(db["config"]["screening"]["levels"])


class TestWhatIsScoredAsAScreeningRecord(unittest.TestCase):
    """The three properties are read off one record, never off its campaign: a paper whose primary
    screen is HTRF at 1536-well must not credit 1536-well to its ITC follow-up."""

    def test_uhts_and_qhts_count_but_a_bare_hts_does_not(self):
        for name, want in (("uHTS identification of TNAP inhibitors", True),
                           ("qHTS Assay for Inhibitors of ALDH1A1", True),
                           ("ultra-high-throughput screen for X", True),
                           ("HTS follow-up dose response for X", False),
                           ("Inhibition of JAK2 by DELFIA", False)):
            with self.subTest(name=name):
                self.assertEqual(bool(sfp.UHTS.search(name)), want)

    def test_a_plate_format_is_read_out_of_the_text(self):
        self.assertEqual(set(sfp.PLATE.findall("run in 1536-well and 384-well plates")),
                         {"1536", "384"})
        # A space is as good as a hyphen, because deposits write it both ways.
        self.assertEqual(sfp.PLATE.findall("a 1536 well plate"), ["1536"])
        # A bare number is not a plate format: "1536 compounds" must not count.
        self.assertEqual(sfp.PLATE.findall("1536 compounds in 20 plates"), [])
        self.assertEqual(sfp.PLATE.findall("a 6-well dish"), [])

    def test_the_screening_outcome_method_is_pubchems_screening_value(self):
        """1 is `screening`; 2 is `confirmatory`, which is the majority and must not count."""
        self.assertEqual(sfp.OUTCOME_SCREENING, 1)
        self.assertEqual(sfp.SCREEN_CATEGORIES, {1, 2, 3, 4})


class TestAnEntrysReadoutsAreMappedOneItemAtATime(unittest.TestCase):
    """Readouts are a `;`-separated list, and each item names its own technology.

    Matching a pattern against the joined field instead silently loses a label when the pattern is
    anchored. IC3's `Automated patch clamp` pattern is
    `^(?!.*\\b(manual|conventional)\\b).*patch[- ]clamp|qpatch|...`, so the moment IC3 listed a
    manual rig beside the automated one, the whole field contained the word 'manual' and the
    automated label stopped matching here while still matching on the page. IC3 was then scored
    very_low on 20 records instead of low on 94."""

    PATTERNS = [("Automated patch clamp",
                 re.compile(r"^(?!.*\b(manual|conventional)\b).*patch[- ]clamp|qpatch|patchxpress",
                            re.I)),
                ("Manual patch clamp",
                 re.compile(r"\b(manual|conventional)\b[a-z -]{0,25}patch[- ]clamp", re.I))]

    def labels_for(self, readouts):
        assays = [{"entry_id": "X", "readouts": readouts}]
        return sfp.entry_readout_labels(assays, self.PATTERNS)["X"]

    def test_an_anchored_pattern_survives_a_later_item(self):
        self.assertEqual(
            self.labels_for("Planar-chip automated patch-clamp electrophysiology; "
                            "Manual whole-cell patch clamp"),
            {"Automated patch clamp", "Manual patch clamp"})

    def test_order_does_not_decide_which_labels_are_found(self):
        a = self.labels_for("Manual whole-cell patch clamp; Automated patch clamp")
        b = self.labels_for("Automated patch clamp; Manual whole-cell patch clamp")
        self.assertEqual(a, b)
        self.assertEqual(a, {"Automated patch clamp", "Manual patch clamp"})

    def test_the_pipe_is_a_separator_too(self):
        """docs/app.js splits on [;|], so this must as well."""
        self.assertEqual(
            self.labels_for("Planar-chip automated patch-clamp electrophysiology|"
                            "Manual whole-cell patch clamp"),
            {"Automated patch clamp", "Manual patch clamp"})

    def test_the_real_table_still_credits_ic3_with_the_automated_label(self):
        rows = {r["entry_id"]: r for r in
                csv.DictReader(open(os.path.join(ROOT, "data", "screening_stats.csv"),
                                    newline="", encoding="utf-8-sig"))}
        self.assertIn("Automated patch clamp", rows["IC3"]["readout_labels"])


class TestTheCommittedTable(unittest.TestCase):
    def test_every_row_names_a_real_entry_and_a_real_level(self):
        with open(TABLE, newline="", encoding="utf-8-sig") as h:
            rows = list(csv.DictReader(h))
        with open(os.path.join(ROOT, "data", "assays.csv"), newline="",
                  encoding="utf-8-sig") as h:
            entries = {r["entry_id"] for r in csv.DictReader(h)}
        self.assertTrue(rows)
        for r in rows:
            self.assertIn(r["entry_id"], entries, r["entry_id"])
            self.assertIn(r["level"], LEVELS, r["entry_id"])

    def test_the_evidence_adds_up(self):
        with open(TABLE, newline="", encoding="utf-8-sig") as h:
            for r in csv.DictReader(h):
                with self.subTest(entry=r["entry_id"]):
                    n, k = int(r["n_records"]), int(r["n_screening"])
                    self.assertLessEqual(k, n)
                    # Each of the three properties is a subset of "screening", but a record can
                    # have more than one, so no single count may exceed the total.
                    for col in ("n_primary", "n_uhts", "n_plate_1536"):
                        self.assertLessEqual(int(r[col]), k, col)

    def test_the_level_matches_the_count_under_the_configured_thresholds(self):
        with open(os.path.join(ROOT, "data", "config.json"), encoding="utf-8") as h:
            levels = [(n, int(f)) for n, f in json.load(h)["screening"]["levels"]]
        with open(TABLE, newline="", encoding="utf-8-sig") as h:
            for r in csv.DictReader(h):
                with self.subTest(entry=r["entry_id"]):
                    self.assertEqual(r["level"], sfp.level_of(float(r["score"]), levels))

    def test_all_five_levels_are_in_use(self):
        """A metric that never reaches its extremes is not discriminating. The curator column it
        replaced never used `low` or `very_low` for biological relevance at all."""
        with open(TABLE, newline="", encoding="utf-8-sig") as h:
            got = {r["level"] for r in csv.DictReader(h)}
        self.assertEqual(got, set(LEVELS))


class TestThePublishedFile(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(PUBLISHED, encoding="utf-8") as h:
            cls.db = json.load(h)

    def test_the_screening_block_is_published_and_keyed_by_entry(self):
        s = self.db["screening_stats"]
        ids = {a["entry_id"] for a in self.db["assays"]}
        self.assertTrue(s)
        for entry, v in s.items():
            with self.subTest(entry=entry):
                self.assertIn(entry, ids)
                self.assertIn(v["level"], LEVELS)
                self.assertLessEqual(v["n_screening"], v["n_records"])

    def test_the_count_in_meta_matches_the_block(self):
        self.assertEqual(self.db["meta"]["counts"]["screening_stats"],
                         len(self.db["screening_stats"]))

    def test_the_curator_ratings_are_no_longer_published(self):
        for a in self.db["assays"]:
            with self.subTest(entry=a["entry_id"]):
                self.assertNotIn("screening_suitability", a)
                self.assertNotIn("biological_relevance", a)

    def test_the_schema_version_was_raised(self):
        """At least 0.7, the version this block was added at.

        Not equality. The point of the test is that publishing screening_stats raised the version,
        and a later block raising it again does not undo that; pinning equality made this test fail
        for meta.label_paths, which is nothing to do with screening suitability. The version a block
        arrives at stays recorded in the changelog comment in tools/build_db.py.
        """
        self.assertGreaterEqual(self.db["meta"]["schema_version"], "0.7")


class TestTheCuratorRatingsAreStillRequiredInTheTable(unittest.TestCase):
    """They are no longer shown, but they are not deleted either: removing the columns is the
    owner's call, and build_db still refuses a blank one so a review chunk cannot slip an unrated
    entry in. This pins that the validation survived the change."""

    def test_assays_csv_still_carries_both_columns_filled(self):
        with open(os.path.join(ROOT, "data", "assays.csv"), newline="",
                  encoding="utf-8-sig") as h:
            rows = list(csv.DictReader(h))
        for r in rows:
            with self.subTest(entry=r["entry_id"]):
                self.assertIn(r["screening_suitability"], LEVELS)
                self.assertIn(r["biological_relevance"], LEVELS)

    def test_build_db_still_validates_them(self):
        src = open(os.path.join(ROOT, "tools", "build_db.py"), encoding="utf-8").read()
        self.assertIn('for col in ("screening_suitability", "biological_relevance")', src)


class TestThePageDoesNotUseTheRatingsAnyMore(unittest.TestCase):
    """Source checks, so a later edit that quietly puts either rating back on a card, or back into
    the ordering, fails here rather than on someone's screen."""

    @classmethod
    def setUpClass(cls):
        cls.src = "\n".join(open(p, encoding="utf-8").read() for p in PAGE)

    def test_no_meter_reads_a_curator_rating(self):
        self.assertNotIn("r.biological_relevance", self.src)
        self.assertNotIn("r.screening_suitability", self.src)

    def test_the_hts_meter_reads_the_measured_block(self):
        self.assertIn("D.screening[r.entry_id]", self.src)
        self.assertIn("not enough screening data", self.src)

    def test_the_ordering_no_longer_mixes_in_a_rating(self):
        """relevance() must be occurrence alone: ordering by a number the reader cannot see is the
        reason the term was dropped."""
        body = re.search(r"function relevance\(r,stageMax\)\{(.*?)\n\}", self.src, re.S)
        self.assertIsNotNone(body)
        self.assertNotIn("LV[", body.group(1))
        self.assertNotIn("biological", body.group(1).lower())

    def test_the_plate_estimate_reads_the_measured_level(self):
        body = re.search(r"const plateEst = r => \{(.*?)\};", self.src, re.S)
        self.assertIsNotNone(body)
        self.assertIn("D.screening[r.entry_id]", body.group(1))
        self.assertNotIn("screening_suitability", body.group(1))

    def test_the_glossary_says_the_level_is_measured_and_drops_the_other_entry(self):
        self.assertIn("Measured, not rated", self.src)
        self.assertNotIn('["Biological relevance (5 levels)"', self.src)

    def test_not_knowing_the_plate_format_does_not_dim_an_assay(self):
        self.assertIn("plate format not known", self.src)
        self.assertIn("pf.list.length>0&&specific.length>0", self.src)


if __name__ == "__main__":
    unittest.main()
