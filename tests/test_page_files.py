"""The page is three files, and the order they load in is load-bearing (no network, never writes).

docs/index.html carried its own CSS and its own JavaScript until 2026-12-18, in 1,426 lines. It was
split into index.html (markup), app.css and app.js. Nothing about the behaviour changed: the three
pieces are the same bytes, cut on the <style> and <script> boundaries.

What that leaves worth pinning is the wiring, because every way it can go wrong is quiet.

  The order. app.js is the last thing in the body, with no defer, no async and no type=module,
  because that is exactly where the inline script sat. A plain external script there runs after the
  markup above it is parsed, so the elements it looks up by id already exist. Move it to the head and
  every $("...") returns null on load. Give it type=module and it becomes deferred and strict, which
  is a different language for a 1,100-line file that was never written for it.

  The drift back. Nothing stops a later edit dropping a <style> block or an inline <script> into the
  markup, and such an edit would work, so nobody would notice until the file is one again.

  The tests that read the page. Four test files and tools/audit_gaps.py read the JavaScript as text
  to check it against the Python. Each asserts that it found what it was looking for, so a function
  moving between files fails loudly rather than passing an assertNotIn by vanishing -- but only if
  they are pointed at a file that exists, which is what the last class here checks.
"""
import os
import re
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOCS = os.path.join(ROOT, "docs")
MARKUP = os.path.join(DOCS, "index.html")
CSS = os.path.join(DOCS, "app.css")
SCRIPT = os.path.join(DOCS, "app.js")


def read(path):
    with open(path, encoding="utf-8") as handle:
        return handle.read()


class TestTheThreeFilesExist(unittest.TestCase):

    def test_each_one_is_there_and_is_not_empty(self):
        for path in (MARKUP, CSS, SCRIPT):
            with self.subTest(file=os.path.basename(path)):
                self.assertTrue(os.path.exists(path), "%s is missing" % path)
                self.assertGreater(os.path.getsize(path), 1000,
                                   "%s is suspiciously small" % os.path.basename(path))

    def test_the_css_is_css_and_the_script_is_javascript(self):
        """Guards against the two being written to the wrong names, which would still 'exist'."""
        css = read(CSS)
        self.assertIn(":root{", css)
        self.assertNotIn("<style", css)
        self.assertNotIn("<script", css)
        js = read(SCRIPT)
        self.assertTrue(js.lstrip().startswith("(async()=>{"),
                        "app.js should open with the page's IIFE, not markup")
        self.assertNotIn("<script", js)
        self.assertNotIn("<!doctype", js.lower())


class TestTheLoadOrder(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.src = read(MARKUP)

    def test_the_stylesheet_is_linked_in_the_head(self):
        head = self.src[:self.src.index("</head>")]
        self.assertIn('<link rel="stylesheet" href="app.css">', head,
                      "app.css must be linked in the head, so the first paint is already styled")

    def test_the_script_is_the_last_thing_in_the_body(self):
        tag = re.search(r'<script src="app\.js"></script>', self.src)
        self.assertIsNotNone(tag, "app.js is not linked, or is linked with extra attributes")
        after = self.src[tag.end():]
        self.assertEqual(re.sub(r"\s+", "", after).lower(), "</body></html>",
                         "something follows the script tag: it must be the last thing in the body")

    def test_the_script_has_no_defer_async_or_module(self):
        """Each of these changes when or how the file runs. The inline script it replaced had none of
        them, and app.js was not written for module scope."""
        for attr in ("defer", "async", 'type="module"', "type='module'"):
            with self.subTest(attr=attr):
                self.assertNotIn(attr, re.search(r"<script[^>]*>", self.src).group(0))

    def test_the_markup_carries_no_css_or_javascript_of_its_own(self):
        self.assertNotIn("<style", self.src, "CSS is drifting back into the markup; it goes in app.css")
        inline = [m for m in re.findall(r"<script(?![^>]*\bsrc=)[^>]*>(.*?)</script>", self.src, re.S)
                  if m.strip()]
        self.assertEqual(inline, [], "an inline script is back in the markup; it goes in app.js")

    def test_the_markup_is_markup_and_stayed_small(self):
        """The point of the split. 1,426 lines was the problem; a few hundred is navigable."""
        self.assertLess(len(self.src.splitlines()), 400)


class TestWhatReadsThePageIsPointedAtTheRightFile(unittest.TestCase):
    """Five files read the page's JavaScript as text to check it against the Python that has to agree
    with it. If one still names index.html it will read the markup, find nothing, and either fail with
    a confusing message or -- worse, for the assertNotIn checks -- pass for the wrong reason."""

    READERS = ("tests/test_effect_views.py", "tests/test_gene_lookup.py",
               "tests/test_screening_stats.py", "tests/test_share_links.py",
               "tools/audit_gaps.py")

    def test_none_of_them_opens_index_html_alone_for_the_javascript(self):
        for rel in self.READERS:
            with self.subTest(file=rel):
                src = read(os.path.join(ROOT, rel.replace("/", os.sep)))
                opens = re.findall(r'os\.path\.join\(ROOT,\s*"docs",\s*"([^"]+)"\)', src)
                self.assertTrue(opens, "%s no longer names a file under docs/" % rel)
                self.assertIn("app.js", opens,
                              "%s reads the page's JavaScript and must name app.js; it names %s"
                              % (rel, opens))

    def test_the_one_that_needs_the_markup_too_reads_both(self):
        """test_share_links.py checks that what writeHash() writes matches the effect, plate and sort
        controls -- and those are markup. It is the only reader that needs the pair."""
        src = read(os.path.join(ROOT, "tests", "test_share_links.py"))
        self.assertIn('"index.html"', src)
        self.assertIn('"app.js"', src)


if __name__ == "__main__":
    unittest.main()
