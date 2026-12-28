"""One command to run before you commit: rebuild what the site serves, test it, say what to commit.

The site is served from the docs/ folder, so docs\\assay_db.json and the shards beside it are what
visitors actually get. They are built from data\\ by tools\\build_db.py, and nothing runs that for
you. Edit a CSV, forget step 6, and the committed data says one thing while the published database
says another -- CI catches it, but only after the push, and the fix is another commit.

What this does, in order:

  1. Builds data\\ into a temporary folder and compares it with what docs\\ holds. The comparison is
     byte for byte, over assay_db.json and every shard under usage\\, conditions\\ and probes\\.
  2. Checks that data\\screening_stats.csv was measured from the tables as they now stand. It is
     the one table in data\\ that no build regenerates -- it is written by hand by
     scripts\\screening_from_pubchem.py from a build cache that is not committed -- so rebuilding
     docs\\ cannot notice that it has gone stale, and until 2026-12-26 nothing did. See
     tests\\test_screening_freshness.py for the case that prompted it.
  3. If docs\\ already matches, writes nothing. A rebuild stamps meta.built_on with today's date, so
     rebuilding unchanged data would change one field and leave a diff to explain. If they differ,
     rebuilds docs\\ properly, with today's date, because the data really did change.
  4. Runs the test suite.
  5. Reports what in the working tree is waiting to be committed, split into the data tables, the
     published database and everything else -- because the first two have to go in the same commit.

    py tools\\publish_check.py              rebuild if needed, test, report
    py tools\\publish_check.py --check      change nothing; say whether docs\\ is stale (exit 2 if it is)
    py tools\\publish_check.py --no-tests   skip the suite, which is the slow part
    py tools\\publish_check.py --git PATH   where git is, if it is not on PATH

Exit codes: 0 everything is in order, 1 the build warned, the tests failed or the screening levels
are stale, 2 --check found docs\\ stale. A warning counts as a failure here because
tests\\test_published_file.py asserts the committed tables build with none; build_db.py itself only
reports them and carries on.

It is not quick, and that is worth knowing before you think it has hung: about 40 seconds for the
comparison and about two minutes with the tests. Building takes 8 seconds; reading the 6,408 files
back takes 29 on a Windows machine with on-access virus scanning and under a second once they have
been scanned, which is most of the wait. There is no way round it -- the only way to know docs\\ is
what data\\ builds is to build it and read it.

It never commits anything and never touches data\\. In --check mode it does not write inside the
repository at all.
"""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOCS = os.path.join(ROOT, "docs")
BUILDER = os.path.join(ROOT, "tools", "build_db.py")
sys.path.insert(0, os.path.join(ROOT, "scripts"))
# What build_db.py writes, and nothing else: docs\ also holds the page itself (index.html, app.css,
# app.js), the demo proteins and the fonts, none of which come from data\.
BUILT = ("assay_db.json", "usage", "conditions", "probes")

import screening_from_pubchem as sfp   # noqa: E402  (needs the sys.path line above)


def say(text=""):
    print(text, flush=True)


def run(argv, **kw):
    """A child process, with its output left on the terminal where the user can read it."""
    return subprocess.run(argv, cwd=ROOT, **kw)


def built_files(folder):
    """Every file build_db.py would have written under `folder`, as paths relative to it."""
    found = set()
    for name in BUILT:
        path = os.path.join(folder, name)
        if os.path.isfile(path):
            found.add(name)
        elif os.path.isdir(path):
            for dirpath, _, files in os.walk(path):
                for f in files:
                    found.add(os.path.relpath(os.path.join(dirpath, f), folder))
    return found


def committed_stamp():
    """The build date already in docs\\assay_db.json, or None if there is no such file.

    The comparison build is given this date on purpose. meta.built_on is the one field that differs
    between two builds of identical data, so without it every run after midnight would report the
    published database as stale when nothing had changed.
    """
    path = os.path.join(DOCS, "assay_db.json")
    if not os.path.exists(path):
        return None
    try:
        with open(path, encoding="utf-8") as handle:
            return json.load(handle)["meta"]["built_on"]
    except (ValueError, KeyError):
        return None


def digests(folder):
    """Every built file under `folder`, as relative path -> sha256 of its bytes.

    One whole read per file, each tree in turn. The obvious alternative, filecmp.cmp(shallow=False)
    over the pairs, reads the two files in alternating 8 KB chunks and was measured at 33 seconds
    against 2 for this on the real 6,408-file tree: the interleaving defeats read-ahead and the
    per-file cost dominates. tests\\test_published_file.py reads the trees the same way.
    """
    out = {}
    for rel in built_files(folder):
        with open(os.path.join(folder, rel), "rb") as handle:
            out[rel] = hashlib.sha256(handle.read()).hexdigest()
    return out


def compare(fresh):
    """What differs between a fresh build and what docs\\ holds."""
    new, old = digests(fresh), digests(DOCS)
    return {"missing": sorted(set(new) - set(old)),   # data\ builds it, docs\ does not have it
            "extra": sorted(set(old) - set(new)),     # docs\ has it, data\ no longer builds it
            "differing": sorted(rel for rel in set(new) & set(old) if new[rel] != old[rel])}


def describe(diff, limit=12):
    total = len(diff["missing"]) + len(diff["extra"]) + len(diff["differing"])
    if not total:
        return
    for label, rels in (("not in docs\\ yet", diff["missing"]),
                        ("in docs\\ but no longer built", diff["extra"]),
                        ("different", diff["differing"])):
        if not rels:
            continue
        say("   %-30s %d" % (label, len(rels)))
        for rel in rels[:limit]:
            say("      %s" % rel.replace(os.sep, "/"))
        if len(rels) > limit:
            say("      ... and %d more" % (len(rels) - limit))


def screening_is_fresh():
    """Was data\\screening_stats.csv measured from the tables as they now stand?

    Returns (ok, message). Reads data\\ and writes nothing. About a second, nearly all of it
    streaming usage_stats.csv for the readout weights the levels are built on.

    This table is the exception to everything else here. docs\\ is checked by rebuilding it, because
    build_db.py can rebuild it from data\\ in eight seconds. screening_stats.csv cannot be rebuilt
    that way: it is measured from build_cache\\, which is not committed, so the only thing a
    checkout can compare is the digest the file records of what it read. If that no longer matches,
    the published HTS-suitability levels were computed from older tables and the script has to be
    run by hand.
    """
    if not os.path.exists(sfp.table_path()):
        # Optional by design: build_db.py publishes no levels without it and the page says "not
        # enough screening data" per entry, so a checkout without it has nothing to be stale.
        return True, ("data\\screening_stats.csv is not in this checkout, so there are no measured "
                      "levels to go stale.")
    recorded = sfp.recorded_digest()
    if recorded is None:
        return False, ("data\\screening_stats.csv records no inputs_digest, so there is no way to "
                       "tell which tables produced it.")
    current = sfp.digest_from_data()
    if recorded == current:
        return True, "yes. The levels were measured from these tables (inputs %s)." % recorded
    return False, ("no. The levels were measured from tables that have since changed "
                   "(the file says %s, data\\ now hashes to %s)." % (recorded, current))


def find_git(given):
    if given:
        return given if os.path.exists(given) else None
    return shutil.which("git")


def report_working_tree(git):
    """What is waiting to be committed, grouped so the thing that matters stands out.

    data\\ and docs\\ have to go in the same commit: the tests rebuild docs\\ from data\\ and compare,
    so committing one without the other fails CI on the very next push.
    """
    say()
    say("Waiting to be committed")
    if not git:
        say("   git was not found, so there is nothing to report here.")
        say("   Pass --git with the path to git.exe to see it.")
        return
    proc = run([git, "status", "--porcelain", "--untracked-files=all"],
               capture_output=True, text=True)
    if proc.returncode != 0:
        say("   git status failed: %s" % (proc.stderr or "").strip()[:200])
        return
    groups = {"data tables (data\\)": [], "published database (docs\\)": [], "everything else": []}
    for line in proc.stdout.splitlines():
        path = line[3:].strip().strip('"')
        if path.startswith("data/"):
            groups["data tables (data\\)"].append(line)
        elif path.startswith("docs/"):
            groups["published database (docs\\)"].append(line)
        else:
            groups["everything else"].append(line)
    if not any(groups.values()):
        say("   nothing: the working tree is clean.")
        return
    for label, lines in groups.items():
        if not lines:
            continue
        say("   %s: %d" % (label, len(lines)))
        for line in lines[:8]:
            say("      %s" % line)
        if len(lines) > 8:
            say("      ... and %d more" % (len(lines) - 8))
    if groups["data tables (data\\)"] and not groups["published database (docs\\)"]:
        say()
        say("   data\\ has changes and docs\\ does not. If the edit should change what the site")
        say("   serves, the rebuild above would have said so; if it said nothing changed, the edit")
        say("   is in a column the site does not publish.")
    if groups["data tables (data\\)"] and groups["published database (docs\\)"]:
        say()
        say("   Commit both together. The tests rebuild docs\\ from data\\ and compare them, so one")
        say("   without the other fails on the next push.")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true",
                    help="change nothing; report whether docs\\ is what data\\ builds (exit 2 if not)")
    ap.add_argument("--no-tests", action="store_true", help="skip the test suite")
    ap.add_argument("--git", help="path to git.exe, if it is not on PATH")
    args = ap.parse_args()

    say("1. Is docs\\ what data\\ builds?")
    stamp = committed_stamp()
    temp = tempfile.mkdtemp(prefix="publish_check_")
    try:
        argv = [sys.executable, BUILDER, "--out", os.path.join(temp, "assay_db.json")]
        if stamp:
            argv[2:2] = ["--built-on", stamp]
        proc = run(argv, capture_output=True, text=True)
        if proc.returncode != 0:
            say()
            say(proc.stdout.strip()[-4000:])
            say(proc.stderr.strip()[-2000:])
            say()
            say("   The build failed, so nothing was changed. Fix the rows it listed and run again.")
            return 1
        # A warning does not stop build_db.py -- it publishes and reports what it could not use. It
        # does stop this, because tests\test_published_file.py asserts the committed tables build
        # with zero warnings. Saying "ready to commit" after a warning would be wrong, and with
        # --no-tests nothing else here would notice.
        warnings = [l for l in proc.stdout.splitlines() if l.lower().startswith("warning")]
        diff = compare(temp)
        stale = bool(diff["missing"] or diff["extra"] or diff["differing"])
        if warnings:
            say("   the build reported %d warning(s):" % len(warnings))
            for line in warnings[:8]:
                say("      %s" % line.strip()[:160])
            if len(warnings) > 8:
                say("      ... and %d more" % (len(warnings) - 8))
            say("   The committed tables have to build with none of these: the suite asserts it, so")
            say("   a push with a warning fails CI. Fix the rows named above.")
        if not stale:
            say("   yes. docs\\ is exactly what data\\ builds; nothing was rewritten.")
        else:
            say("   no. docs\\ is out of date:")
            describe(diff)
    finally:
        shutil.rmtree(temp, ignore_errors=True)

    # Before the rebuild, not after: rebuilding docs\ from a stale screening table republishes the
    # stale levels, and the rebuild cannot tell, because it has nothing to compare them against.
    say()
    say("2. Were the HTS-suitability levels measured from these tables?")
    fresh, how = screening_is_fresh()
    say("   %s" % how)
    if not fresh:
        say("   data\\screening_stats.csv is the one table no build regenerates. Re-run it with:")
        say("      py scripts\\screening_from_pubchem.py")
        say("   That needs build_cache\\, so it only works in a checkout that has the caches.")

    if stale and args.check:
        say()
        say("   --check changes nothing. Run without it to rebuild, or: py tools\\build_db.py")
        return 2

    if stale:
        say()
        say("3. Rebuilding docs\\ from data\\")
        proc = run([sys.executable, BUILDER], capture_output=True, text=True)
        if proc.returncode != 0:
            say(proc.stdout.strip()[-4000:])
            say("   The rebuild failed. docs\\ may be half written; run py tools\\build_db.py and "
                "read what it says.")
            return 1
        for line in proc.stdout.strip().splitlines()[-6:]:
            say("   %s" % line)
    else:
        say()
        say("3. Nothing to rebuild.")

    if args.no_tests:
        say()
        say("4. Tests skipped (--no-tests).")
        failed = False
    else:
        say()
        say("4. Tests")
        proc = run([sys.executable, "-m", "pytest", "tests", "-q"], capture_output=True, text=True)
        tail = [l for l in proc.stdout.splitlines() if l.strip()][-1:] or ["(no output)"]
        failed = proc.returncode != 0
        if failed:
            say(proc.stdout[-6000:])
            if "No module named pytest" in (proc.stdout + proc.stderr):
                say("   pytest is not installed: py -m pip install -r requirements.txt")
        else:
            say("   %s" % tail[0].strip())

    report_working_tree(find_git(args.git))

    say()
    if failed or warnings or not fresh:
        # Stale screening levels count here even though the suite would also catch them, because
        # --no-tests skips the suite and this is the mode someone uses when they are in a hurry,
        # which is exactly when a stale table gets committed.
        reason = ("the tests failed" if failed
                  else "the build reported warnings" if warnings
                  else "the HTS-suitability levels are out of date")
        say("Not ready: %s. Nothing here commits anything; fix and run again." % reason)
        return 1
    say("Ready to commit.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
