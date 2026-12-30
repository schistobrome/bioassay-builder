"""data/class_readouts.csv: the methods campaigns used, counted per function class.

The table exists so the site can say which methods public work used that the playbook does not
describe. Three properties make that claim safe to publish, and each is checked here.

  It carries counts and no verdict. Whether an entry already names a method is decided at publish
  time against the entries on screen, so adding a readout to data/assays.csv silently fixes the page
  and this file never goes stale. A verdict stored here could not be re-measured by anyone without
  build_cache/, which is not committed. TestItHoldsEvidenceAndNotAVerdict.

  The number it publishes cannot be overstated. A campaign's text commonly yields three technology
  labels at once; if the playbook lists any one of them the campaign is already on the page.
  n_campaigns_sole_label counts only campaigns that named a single method, which no readout can be
  showing. TestTheCountCannotBeOverstated.

  It is stamped with the labels it describes, and tools/build_db.py refuses to publish it when the
  stamp disagrees with the usage rows. TestTheStampTravelsWithIt.

Nothing here needs build_cache/: the fixtures are synthetic summaries in a temporary folder.
"""
import json
import os
import shutil
import sys
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
sys.path.insert(0, os.path.join(ROOT, "tools"))

import build_database as bd          # noqa: E402
import class_readouts as cr            # noqa: E402


def camp(key, techs, funcs=("Kinase activity",)):
    return {"c": key, "f": list(funcs), "t": list(techs), "e": "inhibition", "x": "cell-free",
            "r": ["unspecified"]}


class Fixture(unittest.TestCase):
    """A summary folder of our own, so no test reads the real cache."""

    KNOWN = {"Radiometric", "TR-FRET / HTRF", "Western blot"}

    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="rg_test_")
        self.summary = os.path.join(self.tmp, "summary")
        os.makedirs(self.summary)
        self.saved = {k: getattr(bd, k) for k in ("SUMMARY", "SUMMARY_BDB")}
        bd.SUMMARY = self.summary
        bd.SUMMARY_BDB = os.path.join(self.tmp, "summary_bdb")

    def tearDown(self):
        for k, v in self.saved.items():
            setattr(bd, k, v)
        shutil.rmtree(self.tmp, ignore_errors=True)

    def protein(self, acc, gene, campaigns, classes=("protein_kinase",)):
        with open(os.path.join(self.summary, acc + ".json"), "w", encoding="utf-8") as fh:
            json.dump({"acc": acc, "gene": gene, "scope": gene, "classes": list(classes),
                       "n_campaigns": len(campaigns), "campaigns": campaigns}, fh)

    def measure(self):
        return cr.measure(summary_dir=self.summary, classes_rows=[], known=self.KNOWN)

    def rows(self, min_sole=1):
        counts = self.measure()
        return {(r["class_id"], r["technology"]): r
                for r in cr.rows_for(counts, "2026-01-01", "v1", min_sole=min_sole)}


class TestItHoldsEvidenceAndNotAVerdict(Fixture):

    def test_a_method_the_playbook_lists_is_still_counted(self):
        """The file is built without reading data/assays.csv at all. If it filtered by coverage, a
        readout added to an entry later would leave a row behind claiming a gap that was filled."""
        self.protein("P1", "KIN1", [camp("doc:D1", ["TR-FRET / HTRF"])])
        rows = self.rows()
        self.assertIn(("protein_kinase", "TR-FRET / HTRF"), rows)

    def test_no_column_says_whether_anything_covers_it(self):
        for name in cr.COLUMNS:
            for word in ("covered", "gap", "missing", "suggest", "playbook_entries"):
                self.assertNotIn(word, name,
                                 "%r reads like a verdict; coverage is decided at publish time" % name)

    def test_a_technology_with_no_label_row_is_left_out(self):
        """The page decides coverage by matching readout_labels.csv patterns. Without one it could
        not tell whether an entry already names the method, so the row would be a gap claimed on no
        evidence."""
        self.protein("P1", "KIN1", [camp("doc:D1", ["Haunted resonance imaging"]),
                                    camp("doc:D2", ["Radiometric"])])
        rows = self.rows()
        self.assertEqual([("protein_kinase", "Radiometric")], sorted(rows))


class TestTheCountCannotBeOverstated(Fixture):

    def test_sole_label_counts_only_campaigns_that_named_one_method(self):
        self.protein("P1", "KIN1", [camp("doc:D1", ["Radiometric"]),
                                    camp("doc:D2", ["Radiometric", "TR-FRET / HTRF"]),
                                    camp("doc:D3", ["Radiometric", "TR-FRET / HTRF", "Western blot"])])
        row = self.rows()[("protein_kinase", "Radiometric")]
        self.assertEqual(3, row["n_campaigns"])
        self.assertEqual(1, row["n_campaigns_sole_label"])

    def test_sole_is_never_more_than_campaigns_which_is_never_more_than_the_class(self):
        self.protein("P1", "KIN1", [camp("doc:D1", ["Radiometric"]),
                                    camp("doc:D2", ["TR-FRET / HTRF"]),
                                    camp("doc:D3", [])])
        for row in self.rows().values():
            self.assertLessEqual(row["n_campaigns_sole_label"], row["n_campaigns"])
            self.assertLessEqual(row["n_campaigns"], row["n_campaigns_in_class"])

    def test_a_campaign_shared_by_two_proteins_of_a_class_counts_once(self):
        """The class saw one study. Counting it twice would inflate every number the page quotes."""
        self.protein("P1", "KIN1", [camp("pc:100", ["Radiometric"])])
        self.protein("P2", "KIN2", [camp("pc:100", ["Radiometric"])])
        row = self.rows()[("protein_kinase", "Radiometric")]
        self.assertEqual(1, row["n_campaigns"])
        self.assertEqual(1, row["n_campaigns_sole_label"])
        self.assertEqual(2, row["n_proteins"])

    def test_the_floor_drops_rows_that_say_nothing(self):
        self.protein("P1", "KIN1", [camp("doc:D%d" % i, ["Radiometric"]) for i in range(12)]
                     + [camp("doc:X", ["Western blot"])])
        kept = self.rows(min_sole=10)
        self.assertEqual([("protein_kinase", "Radiometric")], sorted(kept))

    def test_a_protein_in_two_classes_is_counted_for_both(self):
        """It is one campaign for each class, and a reader arrives at one class or the other."""
        self.protein("P1", "KIN1", [camp("doc:D1", ["Radiometric"])],
                     classes=("protein_kinase", "transporter"))
        rows = self.rows()
        self.assertEqual([("protein_kinase", "Radiometric"), ("transporter", "Radiometric")],
                         sorted(rows))


class TestTheStampTravelsWithIt(Fixture):

    def test_every_row_carries_the_stamp_it_was_given(self):
        self.protein("P1", "KIN1", [camp("doc:D1", ["Radiometric"])])
        rows = cr.rows_for(self.measure(), "2026-05-05", "bd-test-rules9", min_sole=1)
        self.assertTrue(rows)
        for r in rows:
            self.assertEqual("2026-05-05", r["retrieved_on"])
            self.assertEqual("bd-test-rules9", r["method_version"])
            self.assertIn("class_readouts.py", r["source"])

    def test_the_stamp_is_read_off_the_usage_rows_not_invented(self):
        """tools/build_db.py compares it with what the usage rows carry, which only works if this
        tool copies them rather than stamping a version of its own."""
        src = cr.stamp.__doc__ or ""
        self.assertIn("usage_stats.csv", src)
        self.assertIn("usage_stats.csv", cr.USAGE)

    def test_the_rows_are_sorted_so_a_diff_reads_as_a_change_in_the_numbers(self):
        self.protein("P1", "KIN1", [camp("doc:D1", ["Radiometric"]), camp("doc:D2", ["Western blot"])],
                     classes=("transporter", "protein_kinase"))
        rows = cr.rows_for(self.measure(), "2026-01-01", "v1", min_sole=1)
        keys = [(r["class_id"], -r["n_campaigns_sole_label"], r["technology"]) for r in rows]
        self.assertEqual(sorted(keys), keys)


class TestTheCommittedTableIsUsable(unittest.TestCase):
    """The real file, as it stands in the repository."""

    @classmethod
    def setUpClass(cls):
        path = os.path.join(ROOT, "data", "class_readouts.csv")
        cls.rows = bd.read_csv(path) if os.path.exists(path) else None

    def test_it_is_there_and_has_rows(self):
        self.assertIsNotNone(self.rows, "data/class_readouts.csv is missing; run tools/class_readouts.py")
        self.assertGreater(len(self.rows), 50)

    def test_every_technology_has_a_pattern_the_page_can_match(self):
        known = cr.known_technologies()
        for r in self.rows:
            self.assertIn(r["technology"], known,
                          "%s has no data/readout_labels.csv row, so the page cannot tell whether an "
                          "assay already names it" % r["technology"])

    def test_every_class_is_a_real_one(self):
        ids = {c["class_id"] for c in bd.read_csv(os.path.join(ROOT, "data", "function_classes.csv"))}
        for r in self.rows:
            self.assertIn(r["class_id"], ids)

    def test_the_counts_nest(self):
        for r in self.rows:
            sole, n, size = (int(r["n_campaigns_sole_label"]), int(r["n_campaigns"]),
                             int(r["n_campaigns_in_class"]))
            self.assertLessEqual(sole, n, r["technology"])
            self.assertLessEqual(n, size, r["technology"])
            self.assertGreaterEqual(sole, cr.MIN_SOLE, r["technology"])

    def test_one_stamp_for_the_whole_file(self):
        """Two would mean rows measured from different label builds sitting in one table."""
        self.assertEqual(1, len({r["method_version"] for r in self.rows}))
        self.assertEqual(1, len({r["retrieved_on"] for r in self.rows}))


class TestTheBuilderRefusesABadTable(unittest.TestCase):
    """What tools/build_db.py does with the file, run rather than read as text.

    CI has no build_cache, so it cannot re-measure the table and catch a bad one that way. These
    drive the validator directly against tables written for the occasion.
    """

    CLASSES = {"protein_kinase", "transporter"}
    LABELS = {"Radiometric", "TR-FRET / HTRF"}
    GOOD = {"class_id": "protein_kinase", "technology": "Radiometric", "n_campaigns": "40",
            "n_campaigns_sole_label": "30", "n_proteins": "7", "n_campaigns_in_class": "900",
            "source": "test", "retrieved_on": "2026-01-01", "method_version": "v1", "notes": ""}

    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, os.path.join(ROOT, "tools"))
        import build_db                                               # noqa: E402
        cls.bdb = build_db

    def build(self, rows, stamped="v1", dated="2026-01-01"):
        """Run the block over these rows. Returns (published block, errors raised)."""
        tmp = tempfile.mkdtemp(prefix="cr_build_")
        self.addCleanup(shutil.rmtree, tmp, True)
        path = os.path.join(tmp, "class_readouts.csv")
        bd.write_csv(path, rows, list(self.GOOD))
        saved = (self.bdb.DATA, self.bdb.CLASS_READOUTS, list(self.bdb.ERRORS))
        self.bdb.DATA, self.bdb.CLASS_READOUTS = tmp, path
        del self.bdb.ERRORS[:]
        try:
            block = self.bdb.class_readouts_block(self.CLASSES, self.LABELS, [stamped], [dated])
            return block, list(self.bdb.ERRORS)
        finally:
            self.bdb.DATA, self.bdb.CLASS_READOUTS = saved[0], saved[1]
            self.bdb.ERRORS[:] = saved[2]

    def test_a_good_table_is_published(self):
        block, errors = self.build([self.GOOD])
        self.assertEqual([], errors)
        self.assertEqual([{"technology": "Radiometric", "campaigns": 40, "sole": 30,
                           "proteins": 7, "class_campaigns": 900}], block["protein_kinase"])

    def test_a_technology_with_no_pattern_is_refused(self):
        """The page decides coverage with those patterns. Published without one, the row could only
        ever be shown as a gap, whatever the playbook says."""
        bad = dict(self.GOOD, technology="Haunted resonance imaging")
        block, errors = self.build([bad])
        self.assertIsNone(block)
        self.assertTrue(any("readout_labels.csv row" in e for e in errors), errors)

    def test_a_class_that_does_not_exist_is_refused(self):
        block, errors = self.build([dict(self.GOOD, class_id="wizardry")])
        self.assertIsNone(block)
        self.assertTrue(any("not a class" in e for e in errors), errors)

    def test_counts_that_do_not_nest_are_refused(self):
        """More sole-label campaigns than campaigns means the page would quote a gap bigger than
        the evidence behind it."""
        block, errors = self.build([dict(self.GOOD, n_campaigns_sole_label="99")])
        self.assertIsNone(block)
        self.assertTrue(any("more than" in e for e in errors), errors)

    def test_a_stamp_from_another_relabel_is_refused(self):
        block, errors = self.build([self.GOOD], stamped="v2")
        self.assertIsNone(block)
        self.assertTrue(any("other labels than the ones being published" in e for e in errors), errors)

    def test_two_rows_for_one_class_and_technology_are_refused(self):
        block, errors = self.build([self.GOOD, dict(self.GOOD, n_campaigns="41")])
        self.assertIsNone(block)
        self.assertTrue(any("two rows" in e for e in errors), errors)

    def test_an_empty_row_is_refused_rather_than_shown_saying_nothing(self):
        block, errors = self.build([dict(self.GOOD, n_campaigns_sole_label="0")])
        self.assertIsNone(block)
        self.assertTrue(any("says nothing" in e for e in errors), errors)

    def test_the_rows_come_out_most_used_first(self):
        rows = [dict(self.GOOD, technology="Radiometric", n_campaigns_sole_label="30"),
                dict(self.GOOD, technology="TR-FRET / HTRF", n_campaigns_sole_label="80",
                     n_campaigns="80")]
        block, errors = self.build(rows)
        self.assertEqual([], errors)
        self.assertEqual(["TR-FRET / HTRF", "Radiometric"],
                         [g["technology"] for g in block["protein_kinase"]])

    def test_no_table_at_all_is_not_an_error(self):
        """A clone has no build_cache and cannot write one; it should still build, with no note."""
        saved = (self.bdb.CLASS_READOUTS, list(self.bdb.ERRORS))
        self.bdb.CLASS_READOUTS = os.path.join(ROOT, "data", "no_such_file.csv")
        del self.bdb.ERRORS[:]
        try:
            self.assertIsNone(self.bdb.class_readouts_block(self.CLASSES, self.LABELS, ["v1"], []))
            self.assertEqual([], list(self.bdb.ERRORS))
        finally:
            self.bdb.CLASS_READOUTS = saved[0]
            self.bdb.ERRORS[:] = saved[1]


if __name__ == "__main__":
    unittest.main()
