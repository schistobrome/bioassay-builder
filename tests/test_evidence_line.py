"""The per-protein evidence line under the protein's name (no network, never writes).

docs/app.js builds one line that says how much evidence the whole page rests on: how many public
screening campaigns the database holds for this protein and this direction, how many of those stated
enough for the app to identify the assay, and how many experimental conditions were reported for the
protein itself. Every caution printed on a card is computed from those numbers already; the line says
them once, before any card, so a reader can judge the page rather than take it.

Three things about it can go wrong quietly, which is what this file pins.

  The numbers are the protein's, not an entry's. A gene usage shard holds one row per assay entry,
  and every entry-level row for one scope and one effect carries the same `total` and the same
  `classifiable` -- they are properties of the protein and the direction. proteinEvidence() reads the
  largest, which is only the protein's own figure while that stays true. TestTheNumbersAreTheProteins
  checks it over every published gene shard, so a build that started writing per-entry totals fails
  here instead of putting a number on the page that means something else.

  Conditions are counted as parameters, not as campaigns. BRD4 has 28 gene-scoped condition rows
  across 9 parameters; counting rows would treat one campaign as several and overstate the bench
  detail threefold. TestWhatTheLineCounts fixes the unit.

  The three states have to stay apart. A shard that is absent from the index means the database holds
  no campaign for the protein. A shard that is in the index but whose fetch was rejected means nothing
  is known right now -- the loaderr banner says so, and the line must stay silent, because printing
  zero there reads as fact. TestTheThreeStatesStayDistinct checks the order of the two guards: the
  rejected case is tested first, so a protein whose shard failed can never fall through to the
  "no campaign in this database" wording.
"""
import collections
import json
import os
import re
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOCS = os.path.join(ROOT, "docs")
SCRIPT = os.path.join(DOCS, "app.js")


def read(path):
    with open(path, encoding="utf-8") as handle:
        return handle.read()


def load(path):
    with open(path, encoding="utf-8") as handle:
        return json.load(handle)


def database():
    return load(os.path.join(DOCS, "assay_db.json"))


def usage_rows(path):
    """A usage shard is the compact table (columns + rows); expandUsage() in the page reads it."""
    shard = load(path)
    columns = shard["columns"]
    return [dict(zip(columns, row)) for row in shard["rows"]]


def gene_usage_dir(db):
    index = db["usage_index"]
    return os.path.join(DOCS, index["dir"], index["folders"]["gene"])


def gene_condition_dir(db):
    index = db["condition_index"]
    return os.path.join(DOCS, index["dir"], index["folders"]["gene"])


def effect_view(effect, unspecified):
    """effView() in the page. Degradation has no campaign label of its own, so it pools every one."""
    if effect == "degradation":
        return "any"
    if effect == "inhibition":
        return "inhibition" if unspecified else "inhibition_labeled"
    return "activation_with_unspecified" if unspecified else "activation"


def evidence(db, gene, effect, unspecified):
    """proteinEvidence(), transcribed, for the case where a shard loaded.

    Spelled out rather than imported from anywhere, so that a change to the page's arithmetic shows
    up as a disagreement with this file instead of both moving together.
    """
    if gene not in set(db["usage_index"]["scopes"].get("gene", [])):
        return {"noShard": True}
    view = effect_view(effect, unspecified)
    total = classifiable = rows = 0
    for row in usage_rows(os.path.join(gene_usage_dir(db), gene + ".json")):
        if row["scope_type"] != "gene" or row["scope_id"] != gene:
            continue
        if row["readout"] or row["plate"] or (row["effect"] or "any") != view:
            continue
        rows += 1
        total = max(total, row["total"] or 0)
        classifiable = max(classifiable, row["classifiable"] or 0)
    parameters = set()
    if gene in set(db["condition_index"]["scopes"].get("gene", [])):
        path = os.path.join(gene_condition_dir(db), gene + ".json")
        for row in load(path)["rows"]:
            if row["scope"]["type"] == "gene" and row["scope"]["id"] == gene:
                parameters.add(row["parameter"])
    return {"rows": rows, "total": total, "classifiable": classifiable,
            "conditions": len(parameters)}


class TestTheNumbersAreTheProteins(unittest.TestCase):
    """Reading the largest entry-level row is reading the protein's own record -- while that holds."""

    @classmethod
    def setUpClass(cls):
        cls.db = database()
        cls.dir = gene_usage_dir(cls.db)
        cls.names = sorted(os.listdir(cls.dir))

    def test_there_are_gene_shards_to_check(self):
        """A guard: an empty directory would make every check below pass by finding nothing."""
        self.assertGreater(len(self.names), 1000,
                           "only %d gene usage shards found in %s" % (len(self.names), self.dir))

    def test_every_entry_level_row_for_one_scope_and_effect_carries_the_same_two_numbers(self):
        """The whole reason the page can print one number for the protein.

        4,794 shards read in about a second, so every one is checked rather than a sample: the point
        of the test is that there is no exception anywhere, and a sample cannot say that.
        """
        differing = []
        for name in self.names:
            groups = collections.defaultdict(lambda: (set(), set()))
            for row in usage_rows(os.path.join(self.dir, name)):
                if row["readout"] or row["plate"]:
                    continue
                totals, classifiables = groups[(row["scope_type"], row["scope_id"], row["effect"])]
                totals.add(row["total"])
                classifiables.add(row["classifiable"])
            for key, (totals, classifiables) in groups.items():
                if len(totals) > 1 or len(classifiables) > 1:
                    differing.append((name, key, sorted(totals), sorted(classifiables)))
        self.assertEqual([], differing[:5],
                         "%d scope+effect groups hold more than one total or classifiable, so they "
                         "are per-entry numbers and the evidence line cannot report them as the "
                         "protein's" % len(differing))

    def test_the_page_reads_the_largest_rather_than_the_first(self):
        """Max, not rows[0]: a future shard with a short row cannot quietly lower the figure."""
        source = read(SCRIPT)
        body = source[source.index("function proteinEvidence()"):source.index("function evidenceLine()")]
        self.assertIn("Math.max(total,", body)
        self.assertIn("Math.max(classifiable,", body)


class TestWhatTheLineCounts(unittest.TestCase):
    """The unit of each of the three numbers."""

    @classmethod
    def setUpClass(cls):
        cls.db = database()

    def test_conditions_are_distinct_parameters_and_not_rows(self):
        """One campaign states several parameters; counting rows would count it once per parameter."""
        path = os.path.join(gene_condition_dir(self.db), "BRD4.json")
        rows = [r for r in load(path)["rows"]
                if r["scope"]["type"] == "gene" and r["scope"]["id"] == "BRD4"]
        parameters = {r["parameter"] for r in rows}
        self.assertGreater(len(rows), len(parameters),
                           "BRD4 has one condition row per parameter, so this test no longer "
                           "distinguishes the two counts and needs a different protein")
        self.assertEqual(len(parameters), evidence(self.db, "BRD4", "inhibition", True)["conditions"])

    def test_class_scoped_conditions_are_left_out(self):
        """The line says "reported for BRD4 itself", so a class-wide row must not be counted.

        CBY holds the rows from every condition shard the lookup loaded, the protein's function
        classes included, which is why the filter is on the scope and not on the shard.
        """
        path = os.path.join(gene_condition_dir(self.db), "BRD4.json")
        every = load(path)["rows"]
        gene_only = [r for r in every if r["scope"]["type"] == "gene"]
        self.assertEqual(len(every), len(gene_only),
                         "the gene shard now carries class-scoped rows too")
        body = read(SCRIPT)
        body = body[body.index("function proteinEvidence()"):body.index("function evidenceLine()")]
        self.assertIn('u.scope.type==="gene"&&u.scope.id===S.prot', body)

    def test_the_numbers_match_the_shards_for_a_protein_with_plenty_of_them(self):
        """BRD4 and EGFR, in both inhibition views, against the published files."""
        self.assertEqual({"rows": 7, "total": 586, "classifiable": 575, "conditions": 9},
                         evidence(self.db, "BRD4", "inhibition", True))
        self.assertEqual({"rows": 7, "total": 429, "classifiable": 423, "conditions": 9},
                         evidence(self.db, "BRD4", "inhibition", False))
        self.assertEqual(2087, evidence(self.db, "EGFR", "inhibition", True)["total"])
        self.assertEqual(1937, evidence(self.db, "EGFR", "inhibition", True)["classifiable"])

    def test_degradation_pools_every_direction(self):
        """Nothing is labeled degradation, so the line counts the whole record rather than a slice."""
        pooled = evidence(self.db, "BRD4", "degradation", True)
        self.assertEqual(pooled, evidence(self.db, "BRD4", "degradation", False))
        self.assertGreaterEqual(pooled["total"],
                                evidence(self.db, "BRD4", "inhibition", True)["total"])

    def test_classifiable_is_never_the_larger_number(self):
        """A protein whose classifiable exceeded its total would make the line read backwards."""
        db = self.db
        for gene in ("BRD4", "EGFR", "HDAC1", "GLP1R", "AAAS"):
            for effect in ("inhibition", "activation", "degradation"):
                for unspecified in (True, False):
                    got = evidence(db, gene, effect, unspecified)
                    self.assertLessEqual(got["classifiable"], got["total"],
                                         "%s %s unspec=%s: %s" % (gene, effect, unspecified, got))

    def test_the_pipelines_word_for_the_second_number_is_not_printed(self):
        """"classifiable" is how the shards spell it; a reader is told what it means instead."""
        source = read(SCRIPT)
        line = source[source.index("function evidenceLine()"):]
        line = line[:line.index("\n}")]
        self.assertNotIn("classifiable campaign", line)
        self.assertIn("with an assay the app could identify", line)


class TestTheThreeStatesStayDistinct(unittest.TestCase):
    """Absent shard, rejected fetch, and numbers are three different things to say."""

    @classmethod
    def setUpClass(cls):
        source = read(SCRIPT)
        cls.source = source
        cls.body = source[source.index("function proteinEvidence()"):
                          source.index("function evidenceLine()")]
        line = source[source.index("function evidenceLine()"):]
        cls.line = line[:line.index("\n}")]

    def test_a_rejected_fetch_is_tested_before_anything_else(self):
        """Order matters: a protein whose shard failed is still in the index, so the hasScope test
        below would say "no campaign in this database" about data that exists."""
        failed = self.body.index("S.usageMissing.includes(S.prot)")
        absent = self.body.index('hasScope("gene",S.prot)')
        self.assertLess(failed, absent)

    def test_a_rejected_fetch_prints_no_line_at_all(self):
        """The loaderr banner already says what happened; a zero here would read as a fact."""
        self.assertIn('if(e.failed) return "";', self.line)

    def test_an_absent_shard_says_the_database_holds_no_campaign(self):
        self.assertIn("No public screening campaign for ${g} is in this database", self.line)

    def test_a_shard_with_no_row_for_this_direction_says_so_without_naming_degradation(self):
        """Degradation reads the pooled view, where a zero means no campaign at all -- and no record
        says "degradation", so naming it would be wrong twice."""
        self.assertIn('effView()==="any"', self.line)
        self.assertIn("is labeled ${esc(S.effect)}", self.line)

    def test_the_small_sample_clause_uses_the_same_threshold_as_the_cards(self):
        """MINC, not a number written out again: the cards fall back at exactly this count."""
        self.assertIn("e.classifiable<MINC", self.line)
        self.assertIn("Fewer than ${MINC}", self.line)

    def test_the_protein_name_is_escaped_everywhere_it_appears(self):
        """It comes from a lookup box and from the URL fragment."""
        self.assertIn("g=esc(S.prot)", self.line)
        self.assertNotIn("${S.prot}", self.line)


class TestItIsOnThePage(unittest.TestCase):
    """Present in app.js is not the same as rendered."""

    @classmethod
    def setUpClass(cls):
        cls.source = read(SCRIPT)

    def test_the_line_is_rendered_in_the_summary(self):
        summary = self.source[self.source.index('$("summary").innerHTML'):]
        summary = summary[:summary.index("const chosen=")]
        self.assertIn("${evidenceLine()}", summary)

    def test_it_sits_under_the_construct_line(self):
        """Under the protein's name and its construct, above the function classes: it describes the
        whole page, so it must not read as a property of one class."""
        summary = self.source[self.source.index('$("summary").innerHTML'):]
        summary = summary[:summary.index("const chosen=")]
        self.assertLess(summary.index("Construct ${S.start}"), summary.index("${evidenceLine()}"))
        self.assertLess(summary.index("${evidenceLine()}"), summary.index('<div class="cls">'))

    def test_the_glossary_explains_it(self):
        """Every other notice on the page has an entry in What the words mean; so does this one."""
        self.assertIn('["Behind this page","', self.source)
        entry = self.source[self.source.index('["Behind this page","'):]
        entry = entry[:entry.index('"],\n')]
        self.assertIn("public screening campaign", entry)
        self.assertIn('"+MINC+"', entry)
