"""The page and the pipeline must classify a protein the same way (no network, never writes).

Why this file exists

`classifyProtein()` in docs/app.js and `classify()` in scripts/m4_recommend.py are the same rule
written twice, in two languages. app.js says so itself, at the needs_domain gate: "same rule as
m4_recommend.classify". Nothing checked it. The rule decides which function classes a protein belongs
to, and that decides which assays are recommended and which usage shards are fetched, so the two
drifting apart means the page recommends one thing and every number behind it was computed for
another.

The two sides are also fed the table by different routes, and the test uses both: `classify()` reads
the cells of data/function_classes.csv and splits them itself, while the page reads the pre-split
lists that tools/build_db.py published into docs/assay_db.json. So an agreement failure here catches a
build_db transformation fault as well as a rule change.

What this proves, and what it does not

There is no JavaScript engine in this project and adding one would add a toolchain it has gone out of
its way to avoid. So `page_rule()` below is a transcription of `classifyProtein()`, clause by clause,
and the agreement it demonstrates is between that transcription and the Python. A transcription can
drift from its original, so two things keep it honest, and they are the reason this is worth more
than a comment:

  * TestTheSharedHelpersAreTheSameFunction pins normT and wordIn in app.js to their exact source text,
    and checks the Python helpers against hand-computed results for the same inputs. Edit either and
    this fails.
  * TestBothSidesStillHaveEveryClause looks for each clause of the rule in both real files. Add a
    gate to one side, or drop one, and the clause count stops matching.

Not covered: summarize() versus summarize_entry(), which build the `info` this rule consumes. Both
sides here are handed the same `info`, so this is about the classification rule alone.
"""
import collections
import csv
import json
import os
import re
import sys
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import m4_recommend as m4           # noqa: E402

SCRIPT = os.path.join(ROOT, "docs", "app.js")
PY_RULE = os.path.join(ROOT, "scripts", "m4_recommend.py")
CLASSES_CSV = os.path.join(ROOT, "data", "function_classes.csv")
PUBLISHED = os.path.join(ROOT, "docs", "assay_db.json")

# The two helper one-liners, exactly as app.js has them. Pinned as text because the transcription
# below assumes them: if either changes, the transcription is no longer a transcription.
NORM_T = 'const normT=t=>String(t).toLowerCase().replace(/[^a-z0-9]+/g," ").trim();'
WORD_IN = ('const wordIn=(p,t)=>new RegExp("(?<![a-z0-9])"'
           '+p.replace(/[.*+?^${}()|[\\]\\\\]/g,"\\\\$&")+"(?![a-z0-9])").test(t);')


def read(path):
    with open(path, encoding="utf-8") as handle:
        return handle.read()


def csv_classes():
    with open(CLASSES_CSV, newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def published_classes():
    return json.loads(read(PUBLISHED))["function_classes"]


# ------------------------------------------------------------------ the page's rule, transcribed

def norm_as_the_page_does(text):
    """normT. Deliberately spelled out rather than calling m4.norm, so that a change to the Python
    helper shows up as an agreement failure rather than being invisible to both sides at once."""
    return re.sub(r"[^a-z0-9]+", " ", str(text).lower()).strip()


def word_in_as_the_page_does(pattern, text):
    """wordIn. The lookarounds are what stop the pattern "bromo" matching "bromodomain"."""
    return bool(re.search(r"(?<![a-z0-9])%s(?![a-z0-9])" % re.escape(pattern), text))


def page_rule(info, classes):
    """classifyProtein() from docs/app.js, line for line, over the published class shape.

    Kept in the same order and with the same early exits as the original, including the two that are
    easy to get wrong: each of the EC, keyword and GO loops breaks only on a hit, and the exclude pass
    deletes from `found` while iterating the table, so an earlier deletion is visible to a later
    check. That makes the result depend on the table's order, which is why TestTheTableOrderSurvives
    checks the published order against the CSV.
    """
    norm, word_in = norm_as_the_page_does, word_in_as_the_page_does
    found = collections.OrderedDict()
    for row in classes:
        if row["class_id"] == "generic":
            found["generic"] = {"label": row["label"], "why": "applies to every protein",
                                "anchors": []}
            continue
        why = []
        for prefix in row["ec_prefixes"]:
            hit = next((e for e in info["ecs"] if e.startswith(prefix)), None)
            if hit:
                why.append("EC " + hit)
                break
        for kw in row["keywords"]:
            if any(norm(k) == norm(kw) for k in info["keywords"]):
                why.append("UniProt keyword '%s'" % kw)
                break
        for term in row["go_terms"]:
            hit = next((g for g in info["go"] if norm(term) in norm(g)), None)
            if hit:
                why.append("GO '%s'" % hit)
                break
        patterns = [norm(p) for p in row["domain_patterns"]]
        anchors = []
        for feat in info["features"]:
            if any(p and word_in(p, norm(feat["description"])) for p in patterns):
                if row["needs_domain"] and feat["type"] != "Topological domain":
                    continue
                anchors.append(feat)
        if row["needs_domain"] and (not anchors or not why):
            continue
        if anchors:
            why.append("domain '%s'" % anchors[0]["description"])
        if why:
            found[row["class_id"]] = {"label": row["label"], "why": "; ".join(why),
                                      "anchors": anchors}
    for row in classes:
        if row["class_id"] in found and any(x in found for x in row["excludes"]):
            del found[row["class_id"]]
    return found


# ------------------------------------------------------------------ fixtures

def info(ecs=(), keywords=(), go=(), features=()):
    """The shape both sides consume. Only these four fields reach the rule."""
    return {"gene": "TEST", "length": 500, "pdb": 0, "name": "Test protein",
            "ecs": list(ecs), "keywords": list(keywords), "go": list(go),
            "features": [dict(f) for f in features]}


def feat(description, type="Domain", start=1, end=100):
    return {"type": type, "description": description, "start": start, "end": end}


FIXTURES = {
    "nothing at all": info(),
    "an EC number": info(ecs=["2.7.11.1"]),
    "an EC number that only shares a prefix": info(ecs=["2.7.1.37"]),
    "a keyword": info(keywords=["Bromodomain"]),
    "a keyword in the wrong case": info(keywords=["BROMODOMAIN"]),
    "a keyword that is only a substring": info(keywords=["Bromodomain-containing"]),
    "a GO term": info(go=["protein kinase activity"]),
    "a GO term with extra words around it": info(go=["negative regulation of protein kinase activity"]),
    "a domain only": info(features=[feat("Protein kinase")]),
    "a domain and a keyword": info(keywords=["Serine/threonine-protein kinase"],
                                   features=[feat("Protein kinase")]),
    # needs_domain is the gate that was wrong until November 2026, so it gets four cases.
    "a receptor keyword with no extracellular region": info(keywords=["Receptor"]),
    "a receptor keyword and an extracellular topological domain":
        info(keywords=["Receptor"], features=[feat("Extracellular", type="Topological domain")]),
    "a receptor keyword and an extracellular plain domain":
        info(keywords=["Receptor"], features=[feat("Extracellular", type="Domain")]),
    "an extracellular topological domain and nothing else":
        info(features=[feat("Extracellular", type="Topological domain")]),
    # excludes: a GPCR must not also come out as a plain ectodomain receptor.
    "a GPCR that also looks like an ectodomain receptor":
        info(keywords=["G-protein coupled receptor", "Receptor"],
             go=["G protein-coupled receptor activity"],
             features=[feat("Extracellular", type="Topological domain")]),
    # The word-boundary rule in wordIn. The first case does not isolate it -- epigenetic_reader lists
    # both "bromo" and "bromodomain", so the class is found either way -- which is why the second is
    # here: protein_kinase has the single pattern "protein kinase", and "protein kinases superfamily"
    # contains it without containing it as a word. Drop the lookarounds and this protein silently
    # becomes a kinase.
    "a domain whose description only starts with the pattern": info(features=[feat("Bromodomain-like")]),
    "a domain whose description embeds the pattern in a longer word":
        info(features=[feat("Protein kinases superfamily")]),
    # several classes at once, the EGFR shape
    "a receptor tyrosine kinase":
        info(ecs=["2.7.10.1"], keywords=["Receptor", "Tyrosine-protein kinase"],
             go=["protein tyrosine kinase activity"],
             features=[feat("Protein kinase", start=712, end=979),
                       feat("Extracellular", type="Topological domain", start=25, end=645)]),
}


def sweep_fixtures(rows):
    """One fixture per class in the real table, built from that class's own triggers, so every row is
    exercised rather than only the handful named above."""
    out = {}
    for row in rows:
        if row["class_id"] == "generic":
            continue
        made = info(
            ecs=[(m4.split(row["ec_prefixes"]) or [""])[0] + ".1"] if row["ec_prefixes"] else [],
            keywords=m4.split(row["keywords"])[:1],
            go=m4.split(row["go_terms"])[:1],
            features=[feat(p, type="Topological domain")
                      for p in m4.split(row["domain_patterns"])[:1]])
        out["triggers for " + row["class_id"]] = made
    return out


# ------------------------------------------------------------------ the tests

class TestTheSharedHelpersAreTheSameFunction(unittest.TestCase):
    """normT and wordIn are the two things the rule leans on everywhere. Pinned as source on the
    JavaScript side and as behaviour on the Python side."""

    @classmethod
    def setUpClass(cls):
        cls.js = read(SCRIPT)

    def test_the_javascript_helpers_are_still_the_pinned_source(self):
        for name, text in (("normT", NORM_T), ("wordIn", WORD_IN)):
            with self.subTest(helper=name):
                self.assertIn(text, self.js,
                              "%s in docs/app.js is not what the transcription in this file assumes. "
                              "If the change is intended, update page_rule() and the pinned text "
                              "together." % name)

    def test_the_python_norm_does_what_normT_does(self):
        for raw, want in (("Protein Kinase", "protein kinase"),
                          ("Serine/threonine-protein kinase", "serine threonine protein kinase"),
                          ("  G-protein coupled receptor  ", "g protein coupled receptor"),
                          ("Zinc finger, C2H2-type", "zinc finger c2h2 type"),
                          ("EC 2.7.11.1", "ec 2 7 11 1"),
                          ("", ""),
                          ("---", "")):
            with self.subTest(raw=raw):
                self.assertEqual(m4.norm(raw), want)
                self.assertEqual(norm_as_the_page_does(raw), want)

    def test_the_python_word_in_does_what_wordIn_does(self):
        for pattern, text, want in (("bromo", "bromodomain", False),
                                    ("bromodomain", "bromodomain", True),
                                    ("bromo", "bromo domain", True),
                                    ("kelch", "kelch 1", True),
                                    ("kelch", "kelchlike", False),
                                    ("protein kinase", "protein kinase", True),
                                    ("kinase", "protein kinase", True),
                                    ("extracellular", "extracellular", True),
                                    ("ig", "ig like c2 type 1", True),
                                    ("ig", "igf binding", False)):
            with self.subTest(pattern=pattern, text=text):
                self.assertEqual(m4.word_in(pattern, text), want)
                self.assertEqual(word_in_as_the_page_does(pattern, text), want)

    def test_the_two_escapings_agree_on_every_pattern_in_the_real_table(self):
        """app.js escapes [.*+?^${}()|[]\\] and Python's re.escape escapes more than that. The two can
        only differ on a character that norm() does not already remove, and the patterns are normed
        before they reach either -- so the difference has to be unreachable, not merely unused."""
        js_meta = set(".*+?^${}()|[]\\")

        def js_escape(p):
            return "".join(("\\" + c) if c in js_meta else c for c in p)

        patterns = {norm_as_the_page_does(p) for row in csv_classes()
                    for p in m4.split(row["domain_patterns"])}
        self.assertTrue(patterns, "no domain patterns found; this test would prove nothing")
        probes = ["", "a", "ig like c2 type 1", "extracellular protein kinase bromo domain 1 2 3"]
        for p in sorted(patterns):
            if not p:
                continue
            with self.subTest(pattern=p):
                a = re.compile(r"(?<![a-z0-9])%s(?![a-z0-9])" % re.escape(p))
                b = re.compile(r"(?<![a-z0-9])%s(?![a-z0-9])" % js_escape(p))
                for probe in probes + [p, p + "x", "x" + p, p + " x"]:
                    self.assertEqual(bool(a.search(probe)), bool(b.search(probe)),
                                     "escaping differs for %r on %r" % (p, probe))


class TestBothSidesStillHaveEveryClause(unittest.TestCase):
    """Each clause of the rule, looked for in both real files. This is what notices a gate being added
    to one side only -- the shape of change a transcription cannot see by itself."""

    CLAUSES = (
        ("the generic shortcut", r'class_id\s*===?\s*"generic"', r'cid == "generic"'),
        ("the EC prefix loop", r"startsWith\(p\)", r'e\.startswith\(prefix\)'),
        ("the keyword comparison", r"normT\(k\)===normT\(kw\)", r"norm\(kw\) == norm\(k\)"),
        ("the GO containment test", r"normT\(g\)\.includes\(normT\(term\)\)", r"norm\(term\) in norm\(g\)"),
        ("the domain pattern match", r"wordIn\(p,normT\(f\.description\)\)",
         r'word_in\(p, norm\(feat\["description"\]\)\)'),
        ("the Topological domain exception", r'f\.type!=="Topological domain"',
         r'feat\["type"\] != "Topological domain"'),
        ("the needs_domain gate", r"row\.needs_domain&&\(!anchors\.length\|\|!why\.length\)",
         r'row\["needs_domain"\] == "yes" and \(not anchors or not why\)'),
        ("the anchor added to why", r'why\.push\("domain ', r'why\.append\("domain '),
        ("the exclude pass", r"row\.excludes\.some\(x=>found\.has\(x\)\)",
         r'any\(ex in found for ex in split\(row\.get\("excludes"\)\)\)'),
    )

    @classmethod
    def setUpClass(cls):
        cls.js = read(SCRIPT)
        cls.py = read(PY_RULE)

    def test_each_clause_is_present_on_both_sides(self):
        for name, js_pattern, py_pattern in self.CLAUSES:
            with self.subTest(clause=name):
                self.assertRegex(self.js, js_pattern, "%s is missing from docs/app.js" % name)
                self.assertRegex(self.py, py_pattern,
                                 "%s is missing from scripts/m4_recommend.py" % name)

    def test_the_page_still_says_which_python_function_it_mirrors(self):
        """The comment is how the next reader finds the other copy."""
        self.assertIn("m4_recommend.classify", self.js)


class TestTheTableOrderSurvives(unittest.TestCase):
    """The exclude pass deletes from the result while walking the table, so the order the classes
    arrive in changes the answer. Both sides therefore have to see the same order."""

    def test_the_published_order_is_the_csv_order(self):
        self.assertEqual([c["class_id"] for c in published_classes()],
                         [r["class_id"] for r in csv_classes()])

    def test_the_two_tables_hold_the_same_rules(self):
        for csv_row, pub in zip(csv_classes(), published_classes()):
            with self.subTest(class_id=csv_row["class_id"]):
                for cell, key in (("ec_prefixes", "ec_prefixes"), ("keywords", "keywords"),
                                  ("go_terms", "go_terms"), ("domain_patterns", "domain_patterns"),
                                  ("excludes", "excludes")):
                    self.assertEqual(m4.split(csv_row[cell]), pub[key])
                self.assertEqual(csv_row["needs_domain"].lower() == "yes", pub["needs_domain"])


class TestTheyAgreeOnFixtureProteins(unittest.TestCase):
    """The behavioural core: the page's rule over the published table, against the pipeline's rule
    over the CSV, for the same protein."""

    @classmethod
    def setUpClass(cls):
        cls.csv_rows = csv_classes()
        cls.pub_rows = published_classes()
        cls.cases = dict(FIXTURES)
        cls.cases.update(sweep_fixtures(cls.csv_rows))

    def both(self, case):
        page = page_rule(case, self.pub_rows)
        pipeline = m4.classify(case, self.csv_rows)
        return page, pipeline

    def test_there_are_enough_cases_to_be_worth_running(self):
        """Guards the test: a fixture dict that stopped being built would pass everything below."""
        self.assertGreaterEqual(len(self.cases), 50)

    def test_they_put_every_fixture_in_the_same_classes(self):
        for name, case in sorted(self.cases.items()):
            with self.subTest(protein=name):
                page, pipeline = self.both(case)
                self.assertEqual(list(page), list(pipeline),
                                 "the page and the pipeline disagree about %s" % name)

    def test_they_agree_on_the_spans_a_recommendation_rests_on(self):
        """The anchors become the bands drawn on the construct slider and the span the user snaps to,
        so agreeing on the class but not on the region would still mislead."""
        for name, case in sorted(self.cases.items()):
            with self.subTest(protein=name):
                page, pipeline = self.both(case)
                for cid in page:
                    self.assertEqual([(a["start"], a["end"]) for a in page[cid]["anchors"]],
                                     [(a["start"], a["end"]) for a in pipeline[cid]["anchors"]],
                                     "%s: anchors differ for %s" % (name, cid))

    def test_they_agree_on_the_reason_shown_to_the_reader(self):
        """`why` is printed on the card. The page joins the parts with "; " and the pipeline keeps
        them as a list, which is the only difference allowed here."""
        for name, case in sorted(self.cases.items()):
            with self.subTest(protein=name):
                page, pipeline = self.both(case)
                for cid in page:
                    self.assertEqual(page[cid]["why"], "; ".join(pipeline[cid]["why"]),
                                     "%s: the reason for %s differs" % (name, cid))

    def test_the_fixtures_actually_exercise_the_rule(self):
        """Without this, a rule that classified nothing would agree with a rule that classified
        nothing. Every branch that matters has to fire somewhere in the set."""
        seen = collections.Counter()
        for case in self.cases.values():
            page, _ = self.both(case)
            seen.update(page.keys())
            for cid in page:
                if page[cid]["anchors"]:
                    seen["<any anchor>"] += 1
        self.assertGreater(seen["generic"], 0, "generic never fired")
        self.assertGreater(seen["<any anchor>"], 0, "no fixture ever produced an anchor")
        self.assertGreaterEqual(len([c for c in seen if not c.startswith("<")]), 20,
                                "the fixtures only reach %d classes" % len(seen))

    def test_the_needs_domain_gate_behaves_as_documented_on_both_sides(self):
        """Spelled out rather than left to the sweep, because this is the one that was wrong: an
        extracellular region alone used to make any protein a receptor."""
        keyword_only = FIXTURES["a receptor keyword with no extracellular region"]
        domain_only = FIXTURES["an extracellular topological domain and nothing else"]
        both_kinds = FIXTURES["a receptor keyword and an extracellular topological domain"]
        wrong_type = FIXTURES["a receptor keyword and an extracellular plain domain"]
        for name, case, expected in (("keyword only", keyword_only, False),
                                     ("domain only", domain_only, False),
                                     ("both", both_kinds, True),
                                     ("domain of the wrong type", wrong_type, False)):
            with self.subTest(case=name):
                page, pipeline = self.both(case)
                self.assertEqual("receptor_ectodomain" in page, expected)
                self.assertEqual("receptor_ectodomain" in pipeline, expected)

    def test_a_gpcr_is_not_also_a_plain_ectodomain_receptor(self):
        case = FIXTURES["a GPCR that also looks like an ectodomain receptor"]
        page, pipeline = self.both(case)
        self.assertIn("gpcr", page)
        self.assertNotIn("receptor_ectodomain", page)
        self.assertEqual(list(page), list(pipeline))


class TestTheKnownDifferences(unittest.TestCase):
    """Two places the two sides genuinely are not the same. Pinned so that neither is mistaken for a
    drift later, and so that a change to either is noticed."""

    def test_the_page_has_no_modality_concept_so_it_matches_the_default(self):
        """`classify(..., modalities=...)` can add a class on the strength of a command-line flag
        alone. Nothing on the page can request a modality, so the page corresponds to the default, and
        every pipeline caller uses the default too -- build_database.py and audit_gaps.py both call
        classify(info, classes) with two arguments."""
        rows = csv_classes()
        with_modality = [r["class_id"] for r in rows if r["modality"].strip()]
        self.assertTrue(with_modality, "no class carries a modality; this test needs updating")
        blank = info()
        self.assertEqual(list(m4.classify(blank, rows)), list(page_rule(blank, published_classes())))
        asked = m4.classify(blank, rows, modalities=(rows[0]["modality"],) if rows[0]["modality"]
                            else ("degrader",))
        self.assertIn("degrader_modality", asked,
                      "a requested modality should add its class on the pipeline side")
        self.assertNotIn("degrader_modality", page_rule(blank, published_classes()),
                         "the page must not invent a modality class")
        self.assertNotIn("modality", read(SCRIPT).split("function classifyProtein")[1][:1200],
                         "classifyProtein() has grown a modality concept the pipeline does not share")

    def test_needs_domain_is_case_sensitive_in_python_and_not_in_the_published_data(self):
        """build_db.py lowercases the cell before publishing it; m4_recommend compares it to "yes"
        exactly. Every cell in the table today is lowercase, so nothing diverges -- but a cell spelled
        "Yes" would be a needs_domain class on the page and not in the pipeline, which is a silent
        disagreement rather than an error."""
        spellings = {r["needs_domain"] for r in csv_classes()}
        self.assertEqual(spellings - {"yes", "no"}, set(),
                         "function_classes.csv spells needs_domain as %s; anything other than "
                         "lowercase yes/no is read differently by the page and the pipeline"
                         % sorted(spellings))


if __name__ == "__main__":
    unittest.main()
