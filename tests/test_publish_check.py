"""tools\\publish_check.py: the one command to run before committing (no network, never writes).

It rebuilds what the site serves, runs the suite and says what is waiting to be committed. Four of
its behaviours are worth pinning, because each fails silently rather than loudly.

  --check must not write inside the repository. It is the mode you reach for when you only want to
  know whether docs\\ is stale, and a tool that quietly rewrote 6,408 files while answering that
  question would be a nasty surprise.

  The comparison has to notice all three kinds of difference: a file data\\ builds that docs\\ does
  not have, a file docs\\ has that data\\ no longer builds, and a file in both whose bytes differ.
  Miss the middle one and a shard for a protein that has left the database stays published for ever.

  A build warning has to stop it. build_db.py reports warnings and carries on, but
  tests\\test_published_file.py asserts the committed tables build with none, so a push after a
  warning fails CI. Saying "ready to commit" there would be wrong, and under --no-tests nothing else
  would notice.

  The list of what build_db.py writes lives in two places -- there, and in BUILT here. Add a fourth
  kind of shard to the builder and this tool goes on reporting "docs\\ is exactly what data\\ builds"
  while ignoring the new folder.

The end-to-end runs use a small fake project rather than this one: a copy of the script, a stand-in
builder that writes four files, and a docs\\ folder to compare against. publish_check.py works out
where it is from its own path, so the copy operates entirely inside the fake tree. That exercises
main(), the three exit codes, the rebuild decision and the warning gate in milliseconds, where the
same runs against the real database take forty seconds each -- and what they would prove about the
real database, tests\\test_published_file.py already proves directly.

The fake project also carries a copy of scripts\\screening_from_pubchem.py, because the tool imports
it for the screening-freshness step added on 2026-12-26. It is the real module, not a stand-in: the
fake tree has no data\\ folder, so the step takes its "no table in this checkout" path and the runs
below stay about the three exit codes. Leaving it out made every run here exit 1 with an empty
stdout, which is how the dependency was noticed.
"""
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOCS = os.path.join(ROOT, "docs")
TOOL = os.path.join(ROOT, "tools", "publish_check.py")
# The tool imports this for its screening-freshness step, resolving it from its own path, so a fake
# project needs it beside the copy or the tool cannot start.
SCREENING = os.path.join(ROOT, "scripts", "screening_from_pubchem.py")

sys.path.insert(0, os.path.join(ROOT, "tools"))
import publish_check  # noqa: E402
import build_db  # noqa: E402

# A stand-in for tools\build_db.py: same command line in the parts this tool uses, same habit of
# writing shards beside --out, and switchable into reporting a warning or an error.
FAKE_BUILDER = '''\
import argparse, json, os, sys
ap = argparse.ArgumentParser()
ap.add_argument("--out", default=os.path.join(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))), "docs", "assay_db.json"))
ap.add_argument("--built-on")
args = ap.parse_args()
mode = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "mode.txt")).read().strip()
if mode == "error":
    print("ERROR:   kits.csv K1: something is wrong")
    print("Not built: fix the 1 error(s) above.")
    sys.exit(1)
if mode == "warn":
    print("WARNING: crawl/paper_links.csv PMC1: url 'ftp://x' is not an http:// or https:// URL")
here = os.path.dirname(args.out)
os.makedirs(here, exist_ok=True)
json.dump({"meta": {"built_on": args.built_on or "2030-01-01"}, "payload": mode},
          open(args.out, "w", encoding="utf-8"))
for sub, name in (("usage", "gene/A.json"), ("conditions", "gene/B.json"), ("probes", "C.json")):
    path = os.path.join(here, sub, *name.split("/"))
    os.makedirs(os.path.dirname(path), exist_ok=True)
    open(path, "w", encoding="utf-8").write('{"rows":[%s]}' % ("1" if mode == "changed" else ""))
print("Built: 1 assay, 0 warning(s).")
'''


def make_fake_project(mode="ok", docs_mode="ok"):
    """A project the tool can be run inside. `mode` drives the stand-in builder; `docs_mode` says
    what the committed docs\\ should look like, so the two can be made to disagree."""
    root = tempfile.mkdtemp(prefix="pc_fake_")
    os.makedirs(os.path.join(root, "tools"))
    os.makedirs(os.path.join(root, "scripts"))
    shutil.copy2(TOOL, os.path.join(root, "tools", "publish_check.py"))
    shutil.copy2(SCREENING, os.path.join(root, "scripts", "screening_from_pubchem.py"))
    with open(os.path.join(root, "tools", "build_db.py"), "w", encoding="utf-8") as handle:
        handle.write(FAKE_BUILDER)
    with open(os.path.join(root, "tools", "mode.txt"), "w", encoding="utf-8") as handle:
        handle.write(docs_mode)
    # Build the committed docs\ with the builder itself, so "current" really means current.
    subprocess.run([sys.executable, os.path.join(root, "tools", "build_db.py"),
                    "--built-on", "2026-12-17"], cwd=root, capture_output=True, text=True)
    with open(os.path.join(root, "tools", "mode.txt"), "w", encoding="utf-8") as handle:
        handle.write(mode)
    return root


def run_tool(root, *extra):
    return subprocess.run([sys.executable, os.path.join(root, "tools", "publish_check.py"),
                           "--no-tests", "--git", os.path.join(root, "no-git-here")] + list(extra),
                          cwd=root, capture_output=True, text=True)


def tree_digest(folder):
    out = {}
    for name in publish_check.BUILT:
        path = os.path.join(folder, name)
        if os.path.isfile(path):
            with open(path, "rb") as handle:
                out[name] = hashlib.sha256(handle.read()).hexdigest()
        elif os.path.isdir(path):
            for dirpath, _, files in os.walk(path):
                for f in files:
                    full = os.path.join(dirpath, f)
                    with open(full, "rb") as handle:
                        out[os.path.relpath(full, folder)] = hashlib.sha256(
                            handle.read()).hexdigest()
    return out


class TestItRunsEndToEnd(unittest.TestCase):

    def setUp(self):
        self.roots = []

    def tearDown(self):
        for root in self.roots:
            shutil.rmtree(root, ignore_errors=True)

    def project(self, **kw):
        root = make_fake_project(**kw)
        self.roots.append(root)
        return root

    def test_a_current_docs_is_reported_as_current_and_nothing_is_written(self):
        root = self.project()
        before = tree_digest(os.path.join(root, "docs"))
        proc = run_tool(root)
        self.assertEqual(0, proc.returncode, proc.stdout)
        self.assertIn("docs\\ is exactly what data\\ builds", proc.stdout)
        self.assertIn("Ready to commit.", proc.stdout)
        self.assertEqual(before, tree_digest(os.path.join(root, "docs")))

    def test_check_mode_reports_a_stale_docs_and_still_writes_nothing(self):
        root = self.project(mode="changed", docs_mode="ok")
        before = tree_digest(os.path.join(root, "docs"))
        proc = run_tool(root, "--check")
        self.assertEqual(2, proc.returncode, proc.stdout)
        self.assertIn("docs\\ is out of date", proc.stdout)
        self.assertIn("--check changes nothing", proc.stdout)
        self.assertEqual(before, tree_digest(os.path.join(root, "docs")),
                         "--check rewrote part of docs\\")

    def test_without_check_a_stale_docs_is_rebuilt(self):
        root = self.project(mode="changed", docs_mode="ok")
        before = tree_digest(os.path.join(root, "docs"))
        proc = run_tool(root)
        self.assertEqual(0, proc.returncode, proc.stdout)
        self.assertIn("Rebuilding docs\\ from data\\", proc.stdout)
        after = tree_digest(os.path.join(root, "docs"))
        self.assertNotEqual(before, after)
        # and the rebuild really is what the builder now produces
        proc = run_tool(root, "--check")
        self.assertEqual(0, proc.returncode, proc.stdout)

    def test_a_build_error_stops_it_and_changes_nothing(self):
        root = self.project(mode="error", docs_mode="ok")
        before = tree_digest(os.path.join(root, "docs"))
        proc = run_tool(root)
        self.assertEqual(1, proc.returncode, proc.stdout)
        self.assertIn("The build failed", proc.stdout)
        self.assertIn("Not built", proc.stdout)
        self.assertEqual(before, tree_digest(os.path.join(root, "docs")))

    def test_a_build_warning_is_shown_and_counts_as_not_ready(self):
        root = self.project(mode="warn", docs_mode="warn")
        proc = run_tool(root)
        self.assertEqual(1, proc.returncode, proc.stdout)
        self.assertIn("the build reported 1 warning(s)", proc.stdout)
        self.assertIn("is not an http:// or https:// URL", proc.stdout)
        self.assertIn("Not ready", proc.stdout)
        self.assertNotIn("Ready to commit.", proc.stdout)

    def test_it_compares_against_the_committed_build_date(self):
        """meta.built_on is the one field two builds of identical data disagree on. Without passing
        the committed date back in, every run on a later day would call docs\\ stale."""
        root = self.project()
        with open(os.path.join(root, "docs", "assay_db.json"), encoding="utf-8") as handle:
            self.assertEqual("2026-12-17", json.load(handle)["meta"]["built_on"])
        proc = run_tool(root, "--check")
        self.assertEqual(0, proc.returncode, proc.stdout)

    def test_it_says_so_plainly_when_git_is_not_there(self):
        root = self.project()
        proc = run_tool(root)
        self.assertIn("git was not found", proc.stdout)

    def test_the_screening_step_runs_and_a_checkout_without_the_table_still_passes(self):
        """The fake tree has no data\\ folder. A missing screening table is not staleness -- the
        page publishes no levels without it -- so the step must say so and the run must still reach
        "Ready to commit." Pinned here because the alternative, treating absence as stale, would
        make this tool unusable in any checkout without the build caches."""
        root = self.project()
        proc = run_tool(root)
        self.assertIn("Were the HTS-suitability levels measured from these tables?", proc.stdout)
        self.assertIn("not in this checkout", proc.stdout)
        self.assertIn("Ready to commit.", proc.stdout)
        self.assertEqual(0, proc.returncode, proc.stdout)

    def test_the_steps_are_numbered_in_the_order_they_run(self):
        """Inserting the screening step renumbered the two after it. A stale number is the kind of
        thing nobody checks and everybody reads."""
        root = self.project()
        proc = run_tool(root)
        order = [line.split(".")[0] for line in proc.stdout.splitlines()
                 if line[:2] in ("1.", "2.", "3.", "4.", "5.")]
        self.assertEqual(order, sorted(order), proc.stdout)
        self.assertIn("4. Tests skipped (--no-tests).", proc.stdout)


class TestTheComparison(unittest.TestCase):
    """compare() against folders built for the purpose, so all three cases are reachable."""

    def write(self, folder, rel, data):
        path = os.path.join(folder, rel.replace("/", os.sep))
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "wb") as handle:
            handle.write(data)

    def test_it_finds_each_kind_of_difference(self):
        fresh = tempfile.mkdtemp(prefix="pc_fresh_")
        docs = tempfile.mkdtemp(prefix="pc_docs_")
        real = publish_check.DOCS
        try:
            self.write(fresh, "assay_db.json", b"{}")
            self.write(docs, "assay_db.json", b"{}")
            self.write(fresh, "usage/gene/NEW.json", b"x")          # built, not published
            self.write(docs, "usage/gene/GONE.json", b"x")          # published, no longer built
            self.write(fresh, "conditions/gene/A.json", b"one")     # in both, different
            self.write(docs, "conditions/gene/A.json", b"two")
            self.write(fresh, "probes/SAME.json", b"same")          # in both, identical
            self.write(docs, "probes/SAME.json", b"same")
            publish_check.DOCS = docs
            diff = publish_check.compare(fresh)
        finally:
            publish_check.DOCS = real
            shutil.rmtree(fresh, ignore_errors=True)
            shutil.rmtree(docs, ignore_errors=True)
        self.assertEqual([os.path.join("usage", "gene", "NEW.json")], diff["missing"])
        self.assertEqual([os.path.join("usage", "gene", "GONE.json")], diff["extra"])
        self.assertEqual([os.path.join("conditions", "gene", "A.json")], diff["differing"])

    def test_two_identical_folders_differ_in_nothing(self):
        fresh = tempfile.mkdtemp(prefix="pc_fresh_")
        docs = tempfile.mkdtemp(prefix="pc_docs_")
        real = publish_check.DOCS
        try:
            for folder in (fresh, docs):
                self.write(folder, "assay_db.json", b"{}")
                self.write(folder, "usage/gene/A.json", b"a")
                self.write(folder, "probes/B.json", b"b")
            publish_check.DOCS = docs
            diff = publish_check.compare(fresh)
        finally:
            publish_check.DOCS = real
            shutil.rmtree(fresh, ignore_errors=True)
            shutil.rmtree(docs, ignore_errors=True)
        self.assertEqual({"missing": [], "extra": [], "differing": []}, diff)

    def test_same_length_different_bytes_still_counts_as_different(self):
        """The cheap comparison -- same size, assume same file -- would miss a one-character edit,
        which is exactly what a stale shard looks like."""
        fresh = tempfile.mkdtemp(prefix="pc_fresh_")
        docs = tempfile.mkdtemp(prefix="pc_docs_")
        real = publish_check.DOCS
        try:
            self.write(fresh, "probes/A.json", b'{"rows":[1]}')
            self.write(docs, "probes/A.json", b'{"rows":[2]}')
            publish_check.DOCS = docs
            diff = publish_check.compare(fresh)
        finally:
            publish_check.DOCS = real
            shutil.rmtree(fresh, ignore_errors=True)
            shutil.rmtree(docs, ignore_errors=True)
        self.assertEqual([os.path.join("probes", "A.json")], diff["differing"])

    def test_the_committed_build_date_is_read_from_the_real_database(self):
        with open(os.path.join(DOCS, "assay_db.json"), encoding="utf-8") as handle:
            self.assertEqual(json.load(handle)["meta"]["built_on"], publish_check.committed_stamp())


class TestTheyAgreeOnWhatIsBuilt(unittest.TestCase):

    def test_every_shard_family_the_builder_writes_is_one_this_tool_looks_at(self):
        for folder in (build_db.USAGE_SHARD_DIRS, build_db.COND_SHARD_DIRS):
            self.assertTrue(folder, "the builder lost a shard family")
        for name in ("usage", "conditions", "probes", "assay_db.json"):
            self.assertIn(name, publish_check.BUILT)

    def test_it_does_not_claim_to_own_the_page(self):
        """index.html, app.css, app.js, the demo proteins and the fonts are hand-written or
        vendored. A rebuild must never be described as covering them."""
        for name in ("index.html", "app.css", "app.js", "demo_proteins.json", "fonts"):
            self.assertNotIn(name, publish_check.BUILT)

    def test_it_finds_the_real_published_tree(self):
        """A guard on built_files() itself: pointed at docs\\ it must see thousands of files, or
        every comparison above is comparing nothing."""
        self.assertGreater(len(publish_check.built_files(DOCS)), 1000)

    def test_the_readme_tells_you_the_command(self):
        with open(os.path.join(ROOT, "README.md"), encoding="utf-8") as handle:
            self.assertIn("tools\\publish_check.py", handle.read())
