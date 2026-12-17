"""What docs/ publishes must be what data/ actually builds.

docs/ is what GitHub Pages serves, so docs/assay_db.json and the usage shards beside it are the
database visitors get. Nothing used to check them: CI built to /tmp and threw the result away, so
editing a CSV and forgetting to rebuild left CI green and the site stale. These tests close that,
and CI runs them.

Two things published, both checked here:

  * docs/assay_db.json       - the page's first fetch
  * docs/usage/{gene,class}/ - one file per scope, fetched after a lookup

The only field that legitimately changes between two builds of the same data is meta.built_on, so
build_db.py takes --built-on and these tests rebuild with the committed file's own date. If one of
them fails, the fix is almost always:

    py tools\\build_db.py

and commit docs/assay_db.json together with docs/usage/.
"""
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOCS = os.path.join(ROOT, "docs")
PUBLISHED = os.path.join(DOCS, "assay_db.json")
BUILDER = os.path.join(ROOT, "tools", "build_db.py")


def build(folder, built_on):
    """Build into its own folder. The shards are written next to the json, so two builds must not
    share a folder or the second would overwrite the first's shards. Returns (code, log, json path).
    """
    os.makedirs(folder, exist_ok=True)
    out = os.path.join(folder, "assay_db.json")
    proc = subprocess.run([sys.executable, BUILDER, "--built-on", built_on, "--out", out],
                          cwd=ROOT, capture_output=True, text=True)
    return proc.returncode, (proc.stdout or "") + (proc.stderr or ""), out


_TREES = {}


def shard_tree(folder, sub="usage"):
    """{relative path: raw bytes} for every shard under `folder`/`sub`, read once per folder.

    Raw bytes rather than parsed JSON: there are about 4,800 of these files, parsing them all
    several times dominated the run, and byte equality is the stronger claim anyway since the
    builder writes them deterministically.

    `sub` is "usage", "conditions" or "probes": conditions and probes moved out of assay_db.json in
    December 2026 for the same reason usage did, and a stale file under any of the three publishes a
    stale site just as surely as a stale assay_db.json.
    """
    if (folder, sub) in _TREES:
        return _TREES[(folder, sub)]
    base, out = os.path.join(folder, sub), {}
    for here, _dirs, files in os.walk(base):
        for name in sorted(files):
            if name.endswith(".json"):
                path = os.path.join(here, name)
                out[os.path.relpath(path, base).replace("\\", "/")] = open(path, "rb").read()
    _TREES[(folder, sub)] = out
    return out


class TestThePublishedDatabase(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        with open(PUBLISHED, encoding="utf-8") as handle:
            cls.live = json.load(handle)
        cls.liveShards = shard_tree(DOCS)
        cls.stamp = cls.live["meta"]["built_on"]
        cls.dir = tempfile.mkdtemp()
        # Two builds, no more: each writes about 4,800 shards. The second uses a different date, so
        # it covers --built-on as well as reproducibility (everything but meta.built_on must match).
        cls.code, cls.log, cls.first = build(os.path.join(cls.dir, "a"), cls.stamp)
        cls.code2, cls.log2, cls.second = build(os.path.join(cls.dir, "b"), "2000-01-01")

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.dir, ignore_errors=True)

    def fresh(self, path):
        with open(path, encoding="utf-8") as handle:
            return json.load(handle)

    def test_the_builder_succeeds_on_the_committed_tables(self):
        self.assertEqual(self.code, 0, "build_db.py failed on data/:\n" + self.log)

    def test_built_on_is_overridable(self):
        # Without this the comparisons below could never work: every rebuild on a later day would
        # differ from the committed file by its own date stamp alone.
        self.assertEqual(self.code2, 0, self.log2)
        self.assertEqual(self.fresh(self.second)["meta"]["built_on"], "2000-01-01")

    def test_the_build_is_reproducible(self):
        # Two runs over the same tables must agree, or comparing against the committed file would
        # report a difference that means nothing. The date is the one field allowed to differ.
        a, b = self.fresh(self.first), self.fresh(self.second)
        a["meta"] = dict(a["meta"], built_on=None)
        b["meta"] = dict(b["meta"], built_on=None)
        self.assertEqual(a, b, "two builds of the same data disagree, so this file cannot be checked")
        # The shards are not compared across the two builds: reading about 4,800 files twice more
        # cost 23 seconds and proved nothing new. If shard writing were not deterministic, the
        # committed-versus-fresh comparison below would flake, and
        # test_usage_shards.test_rebuilding_leaves_the_same_files pins it on synthetic data.

    def test_the_committed_file_matches_what_data_builds(self):
        fresh = self.fresh(self.first)
        if fresh == self.live:
            return
        differing = sorted(k for k in set(fresh) | set(self.live) if fresh.get(k) != self.live.get(k))
        self.fail("docs/assay_db.json is not what data/ builds; these sections differ: %s.\n"
                  "Run `py tools\\build_db.py` and commit docs/assay_db.json." % ", ".join(differing))

    def test_the_committed_usage_shards_match_what_data_builds(self):
        """The shards are published too, so a stale one is a stale site just as much as a stale
        assay_db.json - and it is easier to miss, because there are thousands of them."""
        fresh = shard_tree(os.path.dirname(self.first))
        self.assertTrue(fresh, "the build wrote no usage shards")
        missing = sorted(set(fresh) - set(self.liveShards))
        extra = sorted(set(self.liveShards) - set(fresh))
        changed = sorted(k for k in set(fresh) & set(self.liveShards)
                         if fresh[k] != self.liveShards[k])
        if changed:      # byte difference is enough to fail, but report it as content
            changed = [k for k in changed
                       if json.loads(fresh[k].decode("utf-8"))
                       != json.loads(self.liveShards[k].decode("utf-8"))] or changed
        if not (missing or extra or changed):
            return
        self.fail("docs/usage/ is not what data/ builds: %d not committed (%s), %d committed but no "
                  "longer built (%s), %d different (%s).\nRun `py tools\\build_db.py` and commit "
                  "docs/usage/."
                  % (len(missing), ", ".join(missing[:4]) or "-",
                     len(extra), ", ".join(extra[:4]) or "-",
                     len(changed), ", ".join(changed[:4]) or "-"))

    def _compare_tree(self, sub, what):
        fresh = shard_tree(os.path.dirname(self.first), sub)
        live = shard_tree(DOCS, sub)
        self.assertTrue(fresh, "the build wrote no %s shards" % what)
        missing = sorted(set(fresh) - set(live))
        extra = sorted(set(live) - set(fresh))
        changed = sorted(k for k in set(fresh) & set(live) if fresh[k] != live[k])
        if not (missing or extra or changed):
            return
        self.fail("docs/%s/ is not what data/ builds: %d not committed (%s), %d committed but no "
                  "longer built (%s), %d different (%s).\nRun `py tools\\build_db.py` and commit "
                  "docs/%s/."
                  % (sub, len(missing), ", ".join(missing[:4]) or "-",
                     len(extra), ", ".join(extra[:4]) or "-",
                     len(changed), ", ".join(changed[:4]) or "-", sub))

    def test_the_committed_condition_shards_match_what_data_builds(self):
        self._compare_tree("conditions", "condition")

    def test_the_committed_probe_shards_match_what_data_builds(self):
        self._compare_tree("probes", "probe")

    def test_every_condition_scope_in_the_index_has_a_shard_and_the_other_way_round(self):
        index = self.live["condition_index"]
        named = {"%s/%s.json" % (index["folders"][kind], scope)
                 for kind, scopes in index["scopes"].items() for scope in scopes}
        live = shard_tree(DOCS, index["dir"])
        self.assertEqual(named - set(live), set(),
                         "condition_index names scopes that have no shard file")
        self.assertEqual(set(live) - named, set(),
                         "condition shards exist that the index does not name")

    def test_every_probe_gene_in_the_index_has_a_shard_and_the_other_way_round(self):
        index = self.live["probe_index"]
        named = {gene + ".json" for gene in index["genes"]}
        live = shard_tree(DOCS, index["dir"])
        self.assertEqual(named - set(live), set(),
                         "probe_index names genes that have no shard file")
        self.assertEqual(set(live) - named, set(),
                         "probe shards exist that the index does not name")

    def test_the_two_big_sections_are_no_longer_in_the_first_fetch(self):
        """They were 1,577 KB of the 2,076 KB first fetch and are read only after a lookup. Shipping
        them again inside assay_db.json would undo the change without failing anything else."""
        for gone in ("condition_stats", "probes"):
            self.assertNotIn(gone, self.live,
                             "assay_db.json carries %r again; it belongs in its own shards" % gone)

    def test_every_scope_in_the_index_has_a_shard_and_the_other_way_round(self):
        """The page reads the index to decide whether a shard exists, so the two must agree exactly:
        a name in the index with no file is a failed fetch, and a file with no name in the index is
        data no lookup can reach."""
        index = self.live["usage_index"]
        named = {"%s/%s.json" % (index["folders"][kind], scope)
                 for kind, scopes in index["scopes"].items() for scope in scopes}
        self.assertEqual(named - set(self.liveShards), set(),
                         "the index names scopes that have no shard file")
        self.assertEqual(set(self.liveShards) - named, set(),
                         "shard files exist that the index does not name, so nothing can fetch them")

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
        # A CR inside a JSON string is written as the two characters \r, so scan the shards' bytes
        # and only parse one if it looks like a hit (a literal backslash followed by r would match
        # too). Parsing all 4,800 every run just to find nothing is not worth the time.
        for name, raw in self.liveShards.items():
            if b"\\r" in raw:
                walk(json.loads(raw.decode("utf-8")), "usage/" + name)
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
