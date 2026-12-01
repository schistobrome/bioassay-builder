"""The committed docs/assay_db.json must be the file data/ actually builds.

docs/ is what GitHub Pages serves, so docs/assay_db.json is the database visitors get. Nothing used
to check it: CI built to /tmp and threw the result away, so editing a CSV and forgetting to rebuild
left CI green and the site stale. These tests, and the matching step in
.github/workflows/pages.yml, close that.

The only field that legitimately changes between two builds of the same data is meta.built_on, so
build_db.py takes --built-on and these tests rebuild with the committed file's own date. If one of
them fails, the fix is almost always:

    py tools\\build_db.py

and commit docs/assay_db.json.
"""
import json
import os
import re
import subprocess
import sys
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PUBLISHED = os.path.join(ROOT, "docs", "assay_db.json")
BUILDER = os.path.join(ROOT, "tools", "build_db.py")


def build(out, built_on):
    """Run the real builder to `out`. Returns (returncode, stdout+stderr)."""
    proc = subprocess.run([sys.executable, BUILDER, "--built-on", built_on, "--out", out],
                          cwd=ROOT, capture_output=True, text=True)
    return proc.returncode, (proc.stdout or "") + (proc.stderr or "")


class TestThePublishedDatabase(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        with open(PUBLISHED, encoding="utf-8") as handle:
            cls.live = json.load(handle)
        cls.stamp = cls.live["meta"]["built_on"]
        cls.dir = tempfile.mkdtemp()
        cls.first = os.path.join(cls.dir, "first.json")
        cls.second = os.path.join(cls.dir, "second.json")
        cls.code, cls.log = build(cls.first, cls.stamp)
        cls.code2, cls.log2 = build(cls.second, cls.stamp)

    @classmethod
    def tearDownClass(cls):
        import shutil
        shutil.rmtree(cls.dir, ignore_errors=True)

    def fresh(self, path):
        with open(path, encoding="utf-8") as handle:
            return json.load(handle)

    def test_the_builder_succeeds_on_the_committed_tables(self):
        self.assertEqual(self.code, 0, "build_db.py failed on data/:\n" + self.log)

    def test_built_on_is_overridable(self):
        # Without this the comparison below could never work: every rebuild on a later day would
        # differ from the committed file by its own date stamp alone.
        out = os.path.join(self.dir, "dated.json")
        code, log = build(out, "2000-01-01")
        self.assertEqual(code, 0, log)
        self.assertEqual(self.fresh(out)["meta"]["built_on"], "2000-01-01")

    def test_the_build_is_reproducible(self):
        # Two runs over the same tables must agree, or comparing against the committed file would
        # report a difference that means nothing.
        self.assertEqual(self.code2, 0, self.log2)
        self.assertEqual(self.fresh(self.first), self.fresh(self.second),
                         "two builds of the same data disagree, so this file cannot be checked")

    def test_the_committed_file_matches_what_data_builds(self):
        fresh = self.fresh(self.first)
        if fresh == self.live:
            return
        differing = sorted(k for k in set(fresh) | set(self.live) if fresh.get(k) != self.live.get(k))
        self.fail("docs/assay_db.json is not what data/ builds; these sections differ: %s.\n"
                  "Run `py tools\\build_db.py` and commit docs/assay_db.json." % ", ".join(differing))

    def test_the_build_reports_no_warnings(self):
        # A warning is deliberately not an error in build_db.py, so it would otherwise pass
        # unnoticed. Read the count off the summary line rather than searching for the word, which
        # that line itself contains ("0 warning(s)").
        found = re.search(r"(\d+) warning\(s\)", self.log)
        self.assertIsNotNone(found, "the build printed no summary line:\n" + self.log)
        self.assertEqual(found.group(1), "0", "the build warns about the committed tables:\n" + self.log)

    def test_the_schema_version_is_recorded(self):
        self.assertTrue(self.live["meta"].get("schema_version"), "meta.schema_version is missing")

    def test_no_published_string_carries_a_carriage_return(self):
        """The reason the first version of this check passed here and failed in CI.

        A quoted CSV field can span lines, and three citation titles do. Git stores LF and gives a
        Windows checkout CRLF, so those cells parsed as "a\\r\\nb" on Windows and "a\\nb" on Linux:
        the assays and citations sections differed by machine, and the comparison above could never
        pass on both. build_db.cell() now normalises line endings, and a CR anywhere in the
        published file means something has started reading a CSV without it.
        """
        found = []

        def walk(node, path):
            if isinstance(node, str):
                if "\r" in node:
                    found.append(path)
            elif isinstance(node, dict):
                for key, value in node.items():
                    walk(value, "%s.%s" % (path, key))
            elif isinstance(node, list):
                for i, value in enumerate(node):
                    walk(value, "%s[%d]" % (path, i))

        walk(self.live, "")
        self.assertEqual(found, [], "carriage returns make the build depend on the checkout: %s"
                         % ", ".join(found[:5]))


class TestTheSameTablesReadTheSameOnEitherPlatform(unittest.TestCase):
    """Reading a table must not depend on how git checked it out.

    This is the layer that broke: git stores LF, hands a Windows checkout CRLF, and a quoted field
    that spans lines therefore parses differently on the two. Rather than a full build, compare the
    parsed rows from each CSV as committed with the same file converted to LF.
    """

    def test_every_data_csv_parses_identically_from_lf_and_crlf(self):
        sys.path.insert(0, os.path.join(ROOT, "tools"))
        import build_db  # noqa: PLC0415

        data = os.path.join(ROOT, "data")
        names = sorted(n for n in os.listdir(data) if n.endswith(".csv"))
        self.assertTrue(names, "no CSVs found in data/")
        spanning = 0
        tmp = tempfile.mkdtemp()
        self.addCleanup(__import__("shutil").rmtree, tmp, ignore_errors=True)
        for name in names:
            with self.subTest(table=name):
                raw = open(os.path.join(data, name), "rb").read()
                lf = os.path.join(tmp, name)
                with open(lf, "wb") as handle:
                    handle.write(raw.replace(b"\r\n", b"\n"))
                crlf = os.path.join(tmp, "crlf_" + name)
                with open(crlf, "wb") as handle:
                    handle.write(raw.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n"))
                as_lf = build_db.read(name, path=lf)
                as_crlf = build_db.read(name, path=crlf)
                self.assertEqual(as_lf, as_crlf, "%s parses differently from LF and CRLF" % name)
                self.assertEqual(as_lf, build_db.read(name), "%s parses differently as committed" % name)
                spanning += sum(1 for row in as_lf for v in row.values() if "\n" in (v or ""))
        # If this ever reaches 0 the test still passes but has stopped proving anything, so say so.
        self.assertGreater(spanning, 0,
                           "no field spans lines any more; this test no longer exercises the case "
                           "it was written for")


if __name__ == "__main__":
    unittest.main()
