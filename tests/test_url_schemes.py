"""Every URL the build publishes is an http:// or https:// URL. No network, nothing touches data/.

docs/index.html escapes each href it writes, and esc() is applied at every one, but escaping a
`javascript:` URL produces a working `javascript:` link: esc() stops the attribute being broken out
of, it does not stop a scheme being honoured. The build is where that is settled, because the build
is where third-party input stops being trusted -- data/probes.csv is generated wholesale from the
Chemical Probes Portal export and is not reviewed row by row.

Three things are pinned here, and no single function can check any of them for itself.

  The rule. WEB_URL decides what may be published. A test that only fed it good values would pass
  against `re.compile(".")`, so the dangerous forms are named one by one: the script schemes, the
  protocol-relative `//host` that would inherit the page's scheme, and a value that begins like a URL
  but carries a space, which is how the Portal's 28 broken references were found.

  The reach. A new URL-bearing column is easy to add and easy to forget to check. Rather than listing
  the columns that exist today, this walks everything the build actually published -- assay_db.json
  and every shard under docs/ -- and asserts that no key whose name says URL holds anything but a
  web URL. A column added next year is covered without anybody remembering this file.

  Which tables stop the build. A bad URL in a hand-curated table is a typo somebody should fix, so it
  is an error; in a generated or crawled input nobody reviews row by row it is a warning and the
  value is dropped. Getting that backwards either blocks every rebuild over one odd third-party row,
  or publishes a bad link from a table a person edits.
"""
import json
import os
import re
import sys
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOCS = os.path.join(ROOT, "docs")
sys.path.insert(0, os.path.join(ROOT, "tools"))
import build_db  # noqa: E402

# Values no build may publish as a link. Each is a real way this goes wrong rather than a variation
# on one theme: a script scheme that runs, a scheme that carries its own payload, one that reads a
# local file, a protocol-relative host, a relative path, and text that merely starts like a URL.
REFUSED = [
    "javascript:alert(1)",
    "JavaScript:alert(1)",
    "  javascript:alert(1)",
    "jAvAsCrIpT:void(0)",
    "data:text/html,<script>alert(1)</script>",
    "vbscript:msgbox(1)",
    "file:///c:/windows/win.ini",
    "about:blank",
    "mailto:someone@example.org",
    "//evil.test/looks-fine",
    "/usage/gene/EGFR.json",
    "../index.html",
    "www.chemicalprobes.org/x",
    "chemicalprobes.org",
    "https://pubmed.ncbi.nlm.nih.gov/Peer Reviewed at SGC",
    "https://dx.doi.org/ 10.1039/d0ob00506a",
    "https:/doi.org/10.1/x",
    "https//doi.org/10.1/x",
    "https://",
]

ACCEPTED = [
    "https://www.chemicalprobes.org/mu1700",
    "http://dx.doi.org/10.1038/nature05415",
    "https://doi.org/10.1039/d0ob00506a",
    "https://europepmc.org/articles/PMC1234567",
    "https://www.uniprot.org/uniprotkb/P00533/entry",
    "HTTPS://EXAMPLE.ORG/X",
    "https://example.org/a?b=c&d=e#f",
    "https://example.org/a(b)c",
]

# Keys in the published JSON whose value is a link. Matched on the name so a column added later is
# covered without this list being updated.
def is_url_key(key):
    k = key.lower()
    return k == "url" or k.endswith("_url")


def published_urls():
    """(file, json path, value) for every URL-ish key in everything the build publishes."""
    found = []

    def walk(obj, path, where):
        if isinstance(obj, dict):
            for k, v in obj.items():
                if is_url_key(k) and isinstance(v, str) and v:
                    found.append((where, path + "/" + k, v))
                walk(v, path + "/" + k, where)
        elif isinstance(obj, list):
            for i, v in enumerate(obj):
                walk(v, path + "/%d" % i, where)

    files = [os.path.join(DOCS, "assay_db.json")]
    for sub in ("usage", "conditions", "probes"):
        for d, _, names in os.walk(os.path.join(DOCS, sub)):
            files += [os.path.join(d, n) for n in names if n.endswith(".json")]
    for path in files:
        if not os.path.exists(path):
            continue
        with open(path, encoding="utf-8") as fh:
            walk(json.load(fh), "", os.path.relpath(path, ROOT).replace("\\", "/"))
    return found


class TestTheRule(unittest.TestCase):

    def test_it_refuses_everything_that_is_not_a_web_url(self):
        for value in REFUSED:
            with self.subTest(value=value):
                self.assertIsNone(build_db.WEB_URL.match(value),
                                  "%r would be published as a link" % value)

    def test_it_accepts_the_forms_the_data_actually_uses(self):
        for value in ACCEPTED:
            with self.subTest(value=value):
                self.assertIsNotNone(build_db.WEB_URL.match(value),
                                     "%r is a real URL in the data and must not be refused" % value)

    def test_a_cell_with_a_trailing_newline_is_reported_rather_than_published(self):
        r"""\Z rather than $, which matches before a final newline as well as at the end. The
        difference is narrow -- with `$` the only extra value accepted is a URL with a newline stuck
        on the end, since \S+ cannot cross one, so nothing dangerous gets through either way -- but a
        CSV cell does pick one up, and the href it would land in is better reported than published
        with whitespace inside it. docs/ already refuses a published carriage return for the same
        reason (tests/test_published_file.py)."""
        self.assertIsNone(build_db.WEB_URL.match("https://example.org/x\n"))
        self.assertIsNone(build_db.WEB_URL.match("https://example.org/x\njavascript:alert(1)"))


class TestWhatTheBuildPublished(unittest.TestCase):
    """Reads the committed docs/ tree. test_published_file.py already pins that the tree is what
    data/ builds, so checking the files here covers the data too."""

    @classmethod
    def setUpClass(cls):
        cls.urls = published_urls()

    def test_the_published_tree_actually_contains_urls_to_check(self):
        """Guards the test itself: if the walk or the key test ever stops finding anything, the next
        assertion would pass over an empty list and prove nothing."""
        self.assertGreater(len(self.urls), 500,
                           "found only %d URLs in docs/; the walk is probably broken" % len(self.urls))

    def test_every_published_url_is_http_or_https(self):
        bad = [(f, p, v) for f, p, v in self.urls if not build_db.WEB_URL.match(v)]
        self.assertEqual(bad, [], "docs/ publishes %d value(s) that are not web URLs: %s"
                         % (len(bad), "; ".join("%s %s = %r" % b for b in bad[:6])))

    def test_the_attribution_links_the_page_renders_are_all_there(self):
        """The probe section credits the Portal with three links, which a licence asks for. A blank
        one passes the scheme check by being blank, so it is named here instead."""
        with open(os.path.join(DOCS, "assay_db.json"), encoding="utf-8") as fh:
            sources = json.load(fh)["config"]["attribution"]
        self.assertTrue(sources, "config.attribution is empty, so republished data loses its credit")
        for src in sources:
            for key in ("url", "licence_url", "citation_url"):
                with self.subTest(source=src.get("name"), key=key):
                    self.assertTrue(build_db.WEB_URL.match(src.get(key) or ""),
                                    "%s has no usable %s" % (src.get("name"), key))


class TestWhichTablesStopTheBuild(unittest.TestCase):

    def setUp(self):
        build_db.ERRORS[:] = []
        build_db.WARNINGS[:] = []
        self.addCleanup(lambda: (build_db.ERRORS.clear(), build_db.WARNINGS.clear()))

    def test_a_curated_table_stops_the_build(self):
        ok = build_db.check_url("javascript:alert(1)", "kits.csv K1", "url")
        self.assertFalse(ok)
        self.assertEqual(build_db.WARNINGS, [])
        self.assertEqual(len(build_db.ERRORS), 1)
        self.assertIn("kits.csv K1", build_db.ERRORS[0])
        self.assertIn("url", build_db.ERRORS[0])

    def test_a_generated_input_only_warns_so_one_odd_row_does_not_block_a_rebuild(self):
        ok = build_db.check_url("javascript:alert(1)", "crawl/paper_links.csv PMC1", "url",
                                build_db.warn)
        self.assertFalse(ok)
        self.assertEqual(build_db.ERRORS, [])
        self.assertEqual(len(build_db.WARNINGS), 1)

    def test_blank_is_allowed_because_an_absent_link_is_published_as_null(self):
        for value in ("", "   ", None):
            with self.subTest(value=value):
                self.assertTrue(build_db.check_url(value, "kits.csv K1", "url"))
        self.assertEqual(build_db.ERRORS, [])
        self.assertEqual(build_db.WARNINGS, [])

    def test_a_good_url_is_silent(self):
        self.assertTrue(build_db.check_url("https://example.org/x", "kits.csv K1", "url"))
        self.assertEqual(build_db.ERRORS, [])
        self.assertEqual(build_db.WARNINGS, [])

    def test_the_reported_value_is_cut_so_one_long_cell_cannot_flood_the_log(self):
        build_db.check_url("ftp://example.org/" + "a" * 5000, "kits.csv K1", "url")
        self.assertLess(len(build_db.ERRORS[0]), 400)


class TestEveryTableThatPublishesALinkIsChecked(unittest.TestCase):
    """A source-text check, in the same spirit as tests/test_share_links.py.

    The published-tree walk above is the real guarantee, because it catches a bad value however it
    got in. What it cannot do is catch a missing check: with the data clean, deleting a call site
    changes nothing until somebody later adds the value it would have caught, by which time the
    deletion is long out of sight. This names the call sites, so the build that removes one fails.
    """

    @classmethod
    def setUpClass(cls):
        with open(os.path.join(ROOT, "tools", "build_db.py"), encoding="utf-8") as fh:
            cls.src = fh.read()
        # Every call is written on one line with the table named in it, which is what lets this test
        # find them. Keep it that way if a new one is added.
        cls.calls = re.findall(r"check_url\([^\n]*", cls.src)

    def test_each_table_that_publishes_a_url_has_a_call_naming_it(self):
        for table in ("assays.csv", "kits.csv", "citations.csv", "config.json", "paper_links.csv"):
            with self.subTest(table=table):
                self.assertTrue(any(table in c for c in self.calls),
                                "%s publishes a URL and no check_url call names it. Calls found:\n%s"
                                % (table, "\n".join(self.calls)))

    def test_a_source_that_is_neither_a_doi_nor_a_pmcid_stops_the_build(self):
        """srcLink() in docs/index.html uses such a value as the href verbatim, so a warning here
        would still publish it. Pinned because this one was a warning until the scheme check went
        in."""
        self.assertRegex(
            self.src,
            r"if not re\.match\(r\"\(10[^\n]*\) and not WEB_URL\.match\(d\):\s*\n\s*err\(",
            "a bad sources_doi value must be an error, not a warning")

    def test_the_probe_columns_are_gated_on_the_same_rule(self):
        """data/probes.csv is third-party, so probes() reports and drops rather than stopping the
        build -- but it has to use the same definition of a URL, not a looser one of its own."""
        self.assertNotIn('re.match(r"^https?://', self.src,
                         "a hand-rolled URL pattern is back; every check uses WEB_URL")
        self.assertGreaterEqual(len(re.findall(r"WEB_URL\.match", self.src)), 4,
                                "fewer WEB_URL checks than there are places that publish a link")


if __name__ == "__main__":
    unittest.main()
