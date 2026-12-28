"""data/screening_stats.csv must be built from the tables as they stand (no network, never writes).

Why this file exists
--------------------
Nothing re-runs scripts/screening_from_pubchem.py. It is run by hand, while the three tables it
reads out of data/ are edited by work that has no reason to think about it: a review chunk edits an
entry's `readouts`, a pipeline run rewrites `usage_stats.csv`, a pattern in `readout_labels.csv` is
narrowed. The published levels then describe tables that have moved on, and because a level still
looks reasonable nobody notices.

The case that prompted this. `screening_stats.csv` was last generated on 2026-12-11.
`usage_stats.csv` was rebuilt on 12-14 (rules7), 12-16 (the pooled `any` view) and 12-17 (the
stat_id digest). Those rebuilds move the readout weights, and the weights decide which readout an
entry is scored on. When the file was finally regenerated on 12-26 -- as a side effect of an
unrelated one-word fix to a readout pattern -- twenty-nine entries changed and E6's published level
moved moderate -> low. E6 had been one run of the script away from `low` for twelve days, and the
only way anyone could have known was to run it and look.

What the digest is, and what it is not
--------------------------------------
Every row carries `inputs_digest`, a hash of what the run consumed out of data/: each entry's
technology labels, the (entry, readout) weight pairs, and the level thresholds. Consumed, not read
-- so an edit that cannot change the output does not raise an alarm. That property is what makes
the guard worth believing rather than worth muting, and half the tests below pin it.

It is not a guard against the build caches moving. build_cache/m1_data and m2_data supply the
record counts and are not committed, so no checkout can compare them. A cache refresh still needs
the script re-run by hand, and nothing here will say so.

The check is deliberately a test rather than only a line in tools/publish_check.py: publish_check
is run when someone remembers, and CI runs on every push.
"""
import csv
import os
import re
import sys
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))

import screening_from_pubchem as sfp          # noqa: E402

TABLE = os.path.join(ROOT, "data", "screening_stats.csv")
PUBLISH_CHECK = os.path.join(ROOT, "tools", "publish_check.py")
REGENERATE = "Re-run `py scripts\\screening_from_pubchem.py` and commit the result."

csv.field_size_limit(10 ** 7)

# A plausible set of consumed inputs, in the shape the three real ones arrive in.
READS = {"K1": {"TR-FRET / HTRF", "Radiometric"}, "G6": {"Luciferase reporter"}, "IC3": set()}
WEIGHTS = {("K1", "TR-FRET / HTRF"): 412, ("K1", "Radiometric"): 88,
           ("G6", "Luciferase reporter"): 3}
LEVELS = [("very_high", 100), ("high", 30), ("moderate", 10), ("low", 3), ("very_low", 0)]
FLOOR = 20


def digest(reads=None, weights=None, levels=None, floor=None):
    return sfp.input_digest(READS if reads is None else reads,
                            WEIGHTS if weights is None else weights,
                            LEVELS if levels is None else levels,
                            FLOOR if floor is None else floor)


class TestTheCommittedTableIsFresh(unittest.TestCase):
    """The guard itself. Everything else here is about whether this test can be trusted."""

    def test_the_table_records_a_digest_at_all(self):
        got = sfp.recorded_digest(TABLE)
        self.assertIsNotNone(
            got, "data/screening_stats.csv records no inputs_digest, or records more than one "
                 "value, which would mean it was assembled from two runs. " + REGENERATE)
        self.assertRegex(got, r"^[0-9a-f]{%d}$" % sfp.DIGEST_CHARS)

    def test_every_row_carries_it(self):
        """Not just most: a row written by an older run would otherwise hide inside a fresh file."""
        with open(TABLE, newline="", encoding="utf-8-sig") as handle:
            rows = list(csv.DictReader(handle))
        self.assertTrue(rows)
        blank = [r["entry_id"] for r in rows if not (r.get("inputs_digest") or "").strip()]
        self.assertEqual(blank, [], "rows with no inputs_digest: %s" % blank)

    def test_it_matches_the_tables_as_they_stand(self):
        """The whole point: data/ has moved since the levels were measured, or it has not.

        If this fails, the committed levels were computed from older readouts, older weights or
        older thresholds. The numbers are not wrong so much as out of date, and the only way to
        find out by how much is to run the script.
        """
        self.assertEqual(
            sfp.recorded_digest(TABLE), sfp.digest_from_data(),
            "data/screening_stats.csv was built from tables that have since changed, so the "
            "published HTS-suitability levels may no longer be what the data says. " + REGENERATE)


class TestAnInputThatMattersMovesTheDigest(unittest.TestCase):
    """Each of the three consumed inputs, one at a time."""

    def test_a_readout_weight(self):
        """The 12-14 case: usage_stats.csv was rebuilt and nothing else changed."""
        moved = dict(WEIGHTS)
        moved[("K1", "Radiometric")] = 500
        self.assertNotEqual(digest(), digest(weights=moved))

    def test_a_weight_pair_appearing_or_disappearing(self):
        fewer = {k: v for k, v in WEIGHTS.items() if k != ("G6", "Luciferase reporter")}
        self.assertNotEqual(digest(), digest(weights=fewer))

    def test_an_entrys_technology_labels(self):
        """A review chunk editing `readouts`, or a narrowed pattern in readout_labels.csv: both
        reach the output only through these label sets."""
        moved = dict(READS)
        moved["G6"] = {"Luciferase reporter", "Enzyme fragment complementation"}
        self.assertNotEqual(digest(), digest(reads=moved))

    def test_an_entry_gaining_its_first_label(self):
        """IC3 has none here, so it gets no row; give it one and a row appears."""
        moved = dict(READS)
        moved["IC3"] = {"Automated patch clamp"}
        self.assertNotEqual(digest(), digest(reads=moved))

    def test_a_new_entry_with_labels(self):
        moved = dict(READS, NEW1={"TR-FRET / HTRF"})
        self.assertNotEqual(digest(), digest(reads=moved))

    def test_a_level_threshold(self):
        self.assertNotEqual(digest(), digest(levels=[("very_high", 90)] + LEVELS[1:]))

    def test_the_record_floor(self):
        self.assertNotEqual(digest(), digest(floor=FLOOR + 1))


class TestAnEditThatCannotChangeTheOutputDoesNot(unittest.TestCase):
    """A guard that fires on edits it does not need to care about gets muted, and then the one
    edit it existed for goes past unremarked. These pin the cases it must stay quiet on."""

    def test_an_entry_with_no_labels_appearing(self):
        """It gets no row, so it cannot change one. assays.csv gaining an entry whose readouts name
        nothing this file can map must not send anyone to re-run the script for nothing."""
        self.assertEqual(digest(), digest(reads=dict(READS, NEW2=set())))

    def test_an_entry_with_no_labels_disappearing(self):
        fewer = {k: v for k, v in READS.items() if k != "IC3"}
        self.assertEqual(digest(), digest(reads=fewer))

    def test_the_order_the_labels_arrive_in(self):
        """`reads` holds sets and `weights` a dict; neither has an order worth hashing."""
        reordered = {k: set(reversed(sorted(v))) for k, v in reversed(list(READS.items()))}
        self.assertEqual(digest(), digest(reads=reordered))
        self.assertEqual(digest(), digest(weights=dict(reversed(list(WEIGHTS.items())))))

    def test_a_column_the_script_never_reads(self):
        """assays.csv is edited constantly by review chunks. Only `readouts` reaches this file, so
        a changed note, status or reviewer must leave the digest where it was -- otherwise every
        chunk would end with a spurious instruction to regenerate the screening levels."""
        patterns = [("TR-FRET / HTRF", re.compile(r"tr-?fret|htrf", re.I))]
        before = [{"entry_id": "K1", "readouts": "TR-FRET; ADP-Glo", "notes": "reviewed 12-01",
                   "status": "draft"}]
        after = [{"entry_id": "K1", "readouts": "TR-FRET; ADP-Glo", "notes": "reviewed 12-26",
                  "status": "published"}]
        self.assertEqual(
            sfp.input_digest(sfp.entry_readout_labels(before, patterns), WEIGHTS, LEVELS, FLOOR),
            sfp.input_digest(sfp.entry_readout_labels(after, patterns), WEIGHTS, LEVELS, FLOOR))

    def test_a_pattern_narrowed_without_changing_what_it_matches(self):
        """The 12-26 fix: `hibit` became `\\bhibit\\b`. For an entry whose readouts say 'HiBiT' that
        is the same label set, and the digest must say so."""
        loose = [("Enzyme fragment complementation", re.compile(r"hibit", re.I))]
        tight = [("Enzyme fragment complementation", re.compile(r"\bhibit\b", re.I))]
        rows = [{"entry_id": "T073", "readouts": "HiBiT degradation; luminescence"}]
        self.assertEqual(
            sfp.input_digest(sfp.entry_readout_labels(rows, loose), WEIGHTS, LEVELS, FLOOR),
            sfp.input_digest(sfp.entry_readout_labels(rows, tight), WEIGHTS, LEVELS, FLOOR))

    def test_but_the_same_narrowing_moves_it_where_it_does_change_a_label(self):
        """The other half of that fix, which is why it was made: G6's readouts say 'inhibition',
        which the loose pattern matched. Here the digest must move."""
        loose = [("Enzyme fragment complementation", re.compile(r"hibit", re.I))]
        tight = [("Enzyme fragment complementation", re.compile(r"\bhibit\b", re.I))]
        rows = [{"entry_id": "G6", "readouts": "Luciferase inhibition test"}]
        self.assertNotEqual(
            sfp.input_digest(sfp.entry_readout_labels(rows, loose), WEIGHTS, LEVELS, FLOOR),
            sfp.input_digest(sfp.entry_readout_labels(rows, tight), WEIGHTS, LEVELS, FLOOR))


class TestTheDigestIsStable(unittest.TestCase):
    def test_the_same_inputs_give_the_same_value_twice(self):
        self.assertEqual(digest(), digest())

    def test_it_is_the_recorded_length(self):
        self.assertEqual(len(digest()), sfp.DIGEST_CHARS)

    def test_recorded_digest_refuses_a_file_assembled_from_two_runs(self):
        """Two values in one file is not a digest anyone can check, so it reads as absent.

        Written to a temporary directory, not into the repository: nothing in tests/ may leave a
        file behind in data/ or build_output/.
        """
        with tempfile.TemporaryDirectory(prefix="screening_freshness_") as folder:
            path = os.path.join(folder, "two_runs.csv")
            with open(path, "w", newline="", encoding="utf-8") as handle:
                writer = csv.DictWriter(handle, fieldnames=["entry_id", "inputs_digest"])
                writer.writeheader()
                writer.writerow({"entry_id": "K1", "inputs_digest": "a" * sfp.DIGEST_CHARS})
                writer.writerow({"entry_id": "K2", "inputs_digest": "b" * sfp.DIGEST_CHARS})
            self.assertIsNone(sfp.recorded_digest(path))

    def test_recorded_digest_reads_a_file_from_one_run(self):
        """The same shape with one value, so the test above is about the disagreement and not
        about the reader simply failing on a short file."""
        with tempfile.TemporaryDirectory(prefix="screening_freshness_") as folder:
            path = os.path.join(folder, "one_run.csv")
            with open(path, "w", newline="", encoding="utf-8") as handle:
                writer = csv.DictWriter(handle, fieldnames=["entry_id", "inputs_digest"])
                writer.writeheader()
                for entry in ("K1", "K2"):
                    writer.writerow({"entry_id": entry, "inputs_digest": "a" * sfp.DIGEST_CHARS})
            self.assertEqual(sfp.recorded_digest(path), "a" * sfp.DIGEST_CHARS)


class TestACheckoutWithNoTableAtAll(unittest.TestCase):
    """screening_stats.csv is optional. tools/build_db.py publishes no levels without it and the
    page says "not enough screening data" per entry, because the table is measured from
    build_cache/, which is not committed. So the pre-commit check must report that and carry on,
    not stop with a traceback -- which is what it did until this was caught."""

    def test_publish_check_reports_it_instead_of_failing(self):
        sys.path.insert(0, os.path.join(ROOT, "tools"))
        import publish_check                  # noqa: E402

        with tempfile.TemporaryDirectory(prefix="screening_freshness_") as folder:
            empty = os.path.join(folder, "data")
            os.makedirs(empty)
            real = sfp.DATA
            try:
                sfp.DATA = empty
                ok, how = publish_check.screening_is_fresh()
            finally:
                sfp.DATA = real
        self.assertTrue(ok, "a checkout with no screening table has nothing to be stale")
        self.assertIn("not in this checkout", how)

    def test_reading_a_digest_from_a_missing_file_raises_rather_than_reading_as_absent(self):
        """"No table here" and "a table that does not say what produced it" are different, and the
        caller has to tell them apart; only the second is a reason to regenerate anything."""
        with tempfile.TemporaryDirectory(prefix="screening_freshness_") as folder:
            with self.assertRaises(OSError):
                sfp.recorded_digest(os.path.join(folder, "absent.csv"))


class TestTheGuardIsWiredIn(unittest.TestCase):
    """Source checks, so the guard cannot be quietly dropped from the places that run it."""

    def test_the_column_is_written_before_the_notes_column(self):
        self.assertIn("inputs_digest", sfp.COLUMNS)
        self.assertEqual(sfp.COLUMNS[-1], "notes",
                         "notes is a long sentence and stays last, so a reader scanning the "
                         "provenance columns does not have to step over it")

    def test_publish_check_still_reports_it_before_a_commit(self):
        src = open(PUBLISH_CHECK, encoding="utf-8").read()
        self.assertIn("recorded_digest", src)
        self.assertIn("digest_from_data", src)


if __name__ == "__main__":
    unittest.main()
