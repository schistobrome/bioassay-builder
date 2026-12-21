"""The cards that can never show a function-occurrence share (no network, never writes).

Fifteen of the 128 assay entries carry no occurrence percentage and never will. Until 21 December
2026 their cards said "no campaign data yet", which reads as a hole in the database; there is no
campaign anyone could add that would fill it. They now say so instead.

The whole change rests on one fact about the pipeline, which is what this file checks hardest: the
usage table is produced by matching an entry's `evidence_labels` against the function labels on
campaign records, so an entry with no label has no usage row for any protein. Measured across all
174,175 rows of data\\usage_stats.csv when the change was made -- every one of the 109 entries with a
row carries labels, and not one of the 19 entries without a row carries any. If that ever stops being
true, `countable()` in the page starts telling readers a card can never carry a number when it can,
which is worse than the blank it replaced. TestLabelsAreWhatProduceAUsageRow fails first in that case.

Two things beside it are easy to break quietly.

  The order of the two branches in stdMeter(). An entry that cannot carry a count has no usage row
  either, so `!u` is true for all fifteen. Test `!u` first and the new branch becomes dead code and
  every one of them silently goes back to saying "yet".

  The four entries that do carry labels and still match nothing -- T1, T2, U3, U4. For those the
  "yet" is true and worth noticing: a degradation assay matching no campaign at all is a gap in the
  data, not a property of the assay. They must keep the old wording.
"""
import csv
import json
import os
import re
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOCS = os.path.join(ROOT, "docs")
SCRIPT = os.path.join(DOCS, "app.js")

NO_LABELS = ["ENZ2", "ENZ4", "G4", "G6", "GPCR7", "H5", "IC5", "K2", "K4",
             "N3", "P3", "PDE2", "Ph3", "Ph4", "U5"]
LABELLED_BUT_UNMATCHED = ["T1", "T2", "U3", "U4"]


def read(path):
    with open(path, encoding="utf-8") as handle:
        return handle.read()


def database():
    with open(os.path.join(DOCS, "assay_db.json"), encoding="utf-8") as handle:
        return json.load(handle)


def entry_ids_with_a_usage_row():
    """Every entry id that appears in any published usage shard, gene or class.

    The shards are what the site serves, so they are the right thing to read: 4,831 files, about a
    second. data\\usage_stats.csv says the same thing and is 49 MB.
    """
    index = database()["usage_index"]
    found = set()
    for kind, name in index["folders"].items():        # {"gene": "gene", "function_class": "class"}
        folder = os.path.join(DOCS, index["dir"], name)
        for name in os.listdir(folder):
            with open(os.path.join(folder, name), encoding="utf-8") as handle:
                shard = json.load(handle)
            position = shard["columns"].index("entry_id")
            for row in shard["rows"]:
                found.add(row[position])
    return found


class TestLabelsAreWhatProduceAUsageRow(unittest.TestCase):
    """The premise the page's countable() rests on."""

    @classmethod
    def setUpClass(cls):
        cls.db = database()
        cls.labels = {a["entry_id"]: a["evidence_labels"] for a in cls.db["assays"]}
        cls.with_rows = entry_ids_with_a_usage_row()

    def test_the_shards_were_actually_read(self):
        """A guard: an empty set would make both checks below pass by finding nothing."""
        self.assertGreater(len(self.with_rows), 90,
                           "only %d entry ids found across the usage shards" % len(self.with_rows))

    def test_no_entry_without_labels_has_a_usage_row(self):
        wrong = sorted(e for e, labels in self.labels.items() if not labels and e in self.with_rows)
        self.assertEqual([], wrong,
                         "%s carry no evidence label and yet have a usage row, so the page is wrong "
                         "to tell a reader they can never carry a count" % wrong)

    def test_every_entry_with_a_usage_row_has_labels(self):
        wrong = sorted(e for e in self.with_rows if not self.labels.get(e))
        self.assertEqual([], wrong, "%s have a usage row from something other than their labels" % wrong)

    def test_the_build_publishes_the_labels_for_every_entry(self):
        """The page reads this column and nothing else to decide; it has to be there on all 128."""
        missing = [a["entry_id"] for a in self.db["assays"] if not isinstance(a.get("evidence_labels"), list)]
        self.assertEqual([], missing)
        self.assertEqual(128, len(self.db["assays"]))


class TestWhichEntriesTheyAre(unittest.TestCase):
    """Named, so that an entry gaining or losing labels is a decision somebody makes on purpose."""

    @classmethod
    def setUpClass(cls):
        cls.db = database()
        cls.by_id = {a["entry_id"]: a for a in cls.db["assays"]}

    def test_exactly_fifteen_entries_carry_no_label(self):
        empty = sorted(a["entry_id"] for a in self.db["assays"] if not a["evidence_labels"])
        self.assertEqual(sorted(NO_LABELS), empty)

    def test_the_csv_agrees_with_what_was_published(self):
        with open(os.path.join(ROOT, "data", "assays.csv"), encoding="utf-8-sig") as handle:
            rows = list(csv.DictReader(handle))
        empty = sorted(r["entry_id"] for r in rows if not (r.get("evidence_labels") or "").strip())
        self.assertEqual(sorted(NO_LABELS), empty)

    def test_most_of_them_are_counterscreens_and_the_rest_characterise_a_mechanism(self):
        """Both wordings in the Show-details block have to have cards to appear on."""
        roles = [self.by_id[e]["role"] for e in NO_LABELS]
        self.assertEqual(11, roles.count("counterscreen"))
        self.assertEqual(4, roles.count("confirmation"))
        self.assertEqual(0, roles.count("primary"))

    def test_the_four_that_do_carry_labels_keep_the_yet(self):
        """T1, T2, U3 and U4 match nothing today, which is a gap in the data rather than a property
        of the assay. countable() must be true for them so their cards still say "yet"."""
        for entry in LABELLED_BUT_UNMATCHED:
            self.assertTrue(self.by_id[entry]["evidence_labels"],
                            "%s lost its evidence labels, so its card now claims it can never carry "
                            "a count -- if that is intended, move it into NO_LABELS here" % entry)
        with_rows = entry_ids_with_a_usage_row()
        for entry in LABELLED_BUT_UNMATCHED:
            self.assertNotIn(entry, with_rows,
                             "%s now has a usage row, so it is no longer an example of the 'yet' "
                             "case and this test should name a different entry" % entry)


class TestThePageTellsTheTwoCasesApart(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        source = read(SCRIPT)
        cls.source = source
        cls.meter = source[source.index("function stdMeter(r){"):]
        cls.meter = cls.meter[:cls.meter.index("\n}")]

    def test_the_decision_is_taken_from_the_published_label_count(self):
        self.assertIn("const countable=r=>r.labels>0;", self.source)
        self.assertIn("labels:(a.evidence_labels||[]).length", self.source,
                      "the playbook mapping no longer carries the label count, so countable() reads "
                      "undefined for every entry")

    def test_the_uncountable_branch_is_tested_before_the_no_data_branch(self):
        """All fifteen have no usage row either, so the other order makes this branch dead code."""
        never = self.meter.index("if(!countable(r))")
        yet = self.meter.index("if(!u) return")
        self.assertLess(never, yet)

    def test_the_two_cards_do_not_say_the_same_thing(self):
        self.assertIn("not defined by a target function, so there is no share to count", self.meter)
        self.assertIn("no campaign data yet", self.meter)

    def test_the_wording_does_not_imply_the_assay_is_unsupported(self):
        """The review's one risk note. "Not recommended", "unsupported" or "no data" would all say
        something untrue about an assay the playbook is recommending."""
        for word in ("unsupported", "not recommended", "unavailable", "missing"):
            self.assertNotIn(word, self.meter.lower())

    def test_show_details_explains_it_and_says_which_case(self):
        details = self.source[self.source.index("Campaign counts do not apply to this assay."):]
        details = details[:details.index("</dd>`}")]
        self.assertIn('r.role==="counterscreen"', self.source)
        self.assertIn("defined by what it rules out", details)
        self.assertIn("characterises how a compound works", details)
        self.assertIn("not a gap in the database", details)

    def test_only_one_function_occurrence_section_can_render(self):
        """The new block and the old one are both keyed off the same fact, from opposite sides, so a
        card can never show two. The browser run confirms one; this stops the guard being dropped."""
        self.assertIn("${countable(r)?\"\":`<dt>Function occurrence</dt>", self.source)
        old = self.source[self.source.index("const u=usageFor(r);if(!u||u.top.standardness.score==null)return \"\";"):]
        self.assertTrue(old.startswith("const u=usageFor(r);if(!u||"))

    def test_the_degradation_note_no_longer_promises_the_rescue_counterscreen_a_count(self):
        """U5 is one of the fifteen; saying its count has not arrived "yet" is the same mistake in
        the summary that the cards just stopped making."""
        note = self.source[self.source.index("Campaign records do not label degradation"):]
        note = note[:note.index("</div>`")]
        self.assertIn("has no target function to count", note)
        self.assertNotIn("rescue) have no campaign counts yet", note)

    def test_the_glossary_covers_both_cases(self):
        self.assertIn('["Cards with no share to count","', self.source)
        entry = self.source[self.source.index('["Cards with no share to count","'):]
        entry = entry[:entry.index('"],\n')]
        self.assertIn("Fifteen of the 128", entry)
        self.assertIn("no campaign data yet", entry,
                      "the glossary has to name the other case too, or a reader cannot tell the two "
                      "kinds of blank apart")
        self.assertIn("no less recommended", entry)
