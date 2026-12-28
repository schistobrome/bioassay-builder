#!/usr/bin/env python3
"""Measure how well each playbook entry scales to screening, from public screening deposits.

    py scripts\\screening_from_pubchem.py
    py scripts\\screening_from_pubchem.py --out build_output\\screening_stats.csv --report

Writes data/screening_stats.csv, one row per entry, which tools/build_db.py publishes as the
"HTS suitability" meter. Until 2026-12-02 that meter was a curator's five-level guess with no
rubric written down anywhere; this replaces it with a count of public assay records that actually
ran the entry's assay as a primary screen.

WHY THE MEASUREMENT IS AT THE LEVEL OF ONE ASSAY RECORD
-------------------------------------------------------
Two earlier designs were measured and thrown away, both for the same reason, and both failures are
worth keeping on the record because they look reasonable until you check the output.

1. Per campaign. A campaign is one paper, patent or deposit, and it holds several assays. The plate
   format and the screening-network flag belong to the campaign, so a paper whose primary screen is
   HTRF in 1536-well plates and whose follow-up is an ITC titration credits 1536-well and
   "screening network" to the ITC as well. That pass reported "Crystallography / cryo-EM: 95% dense
   plates", which is how the error was caught.
2. Per campaign, divided by all campaigns. Only 4.8% of campaigns (11,643 of 244,297) can be tied
   to a PubChem deposit at all; the rest are ChEMBL documents with no deposit. Dividing screening
   deposits by every campaign therefore measures how much of a target class ChEMBL happens to hold,
   not whether an assay scales. Median share came out at 0.008.

One PubChem AID is one assay record. It carries its own activity_outcome_method, its own name and
its own description, so the evidence cannot leak between the assays of one paper. That is the unit
used here.

WHY A COUNT AND NOT A SHARE
---------------------------
A share penalises a technology that is also used for follow-up. Measured per technology, TR-FRET
came out at 27% screening against 58% for thermal shift (DSF), because DSF appears in few deposits
of any kind while TR-FRET appears in hundreds of confirmatory ones. In absolute terms TR-FRET has
112 screening records to DSF's 26. "Can be run at screening scale" is a capability, so the evidence
for it is the count of times it has been, not the fraction of its uses that were screens. The share
is still recorded in the output, as context for a reader and as a check on the count.

A count cannot be inflated by mere popularity, because the count is of primary screens only:
radiometric assays appear in 465 records and 5 screens, radioligand binding in 430 and 8, so the
two most heavily used non-screenable readouts correctly sit at the bottom.

WHAT COUNTS AS A SCREENING RECORD
---------------------------------
Any one of three properties of the record itself:
  * PubChem's own activity_outcome_method says `screening` (a primary screen, not a confirmation);
  * its name says uHTS or qHTS, which name a primary screen specifically (a bare "HTS" also appears
    in the follow-up deposits of screening projects, so it is not enough on its own);
  * its own text puts it in a 1536-well plate.

WHY THE LEVEL IS A PROPERTY OF THE READOUT
------------------------------------------
Whether an assay can be screened is decided by how it is detected, not by which protein it is
pointed at: a fluorescence-polarization assay miniaturises the same way for a kinase and for a
protease. So the count is kept per technology label, where the sample is largest and no function
gate thins it out.

Measuring per entry instead was tried first. Matching records to an entry by function as well as
technology drops 64 of 113 entries below the evidence floor, and the counts that do survive are
systematically smaller than the technology counts they are drawn from, so the two cannot share one
set of thresholds.

AN ENTRY IS WEIGHTED BY THE READOUTS ITS CAMPAIGNS ACTUALLY USED
----------------------------------------------------------------
Taking the entry's best readout was tried and is wrong, even though "can be screened" sounds like a
claim about the best available option. Nearly every entry lists one readout with a fluorogenic or
TR-FRET variant, so the maximum put 63 of 101 entries at very_high and told the reader nothing.
Worse, it was false in specific cases: GPCR6 is radioligand binding on membranes and inherited
TR-FRET's score because its readout text mentions a fluorescent alternative.

So each of an entry's readouts is weighted by how often campaigns for that entry actually used it,
taken from the readout rows of data/usage_stats.csv (function-class scope, the inhibition view,
which is the broadest). The level then describes the assay as it is run, not as it could in
principle be run. An entry whose readouts carry no campaign weight at all falls back to an unweighted
mean over its readouts, and the output says so in `notes`.

An entry's readouts are mapped to technology labels through data/readout_labels.csv -- the same
keyword mapping the page uses for readout shares and instrument gating, so an entry cannot be
credited here with a readout it is not credited with there.

EVERY ROW RECORDS WHICH TABLES PRODUCED IT
------------------------------------------
Nothing re-runs this file. It is run by hand, and its three inputs in data/ are edited by other
work that has no reason to think about it: a review chunk edits an entry's `readouts`, a pipeline
run rewrites `usage_stats.csv`, a pattern in `readout_labels.csv` is narrowed. The output then
describes tables that have moved on, and because the numbers still look reasonable nobody notices.

That is not hypothetical. On 2026-12-26 a one-word fix to a `readout_labels.csv` pattern was
committed together with the first regeneration since 2026-12-11, and the regeneration carried
fifteen days of unrelated drift with it: twenty-nine entries changed and E6's published level moved
moderate -> low. E6 had been one run of this script away from `low` since 2026-12-14. Nothing said
so.

So every row carries `inputs_digest`: a short hash of exactly what this file read out of data/ and
nothing else. tests/test_screening_freshness.py recomputes it and fails when it no longer matches,
and tools/publish_check.py reports it before a commit. The digest covers the inputs *as consumed*,
not the files -- an entry's technology labels rather than its row, the weight pairs rather than the
49 MB table -- so an edit that cannot change this output does not raise a false alarm, and the
guard stays worth believing. The build caches under build_cache/ are not covered: they are not
committed, so no checkout can compare them.

KNOWN LIMITS, which belong in the glossary and not only here
------------------------------------------------------------
* The evidence base is PubChem's screening deposits, which are mostly the NIH MLSCN and MLPCN era.
  A readout that became standard later is under-counted: mobility shift (Caliper) has 126 records
  and 1 screening record, which understates a platform that is now routine. Absence of evidence
  here is weaker than presence.
* An entry whose readouts name no technology this file can match gets no row, not a zero.
* Only human-target records are in the cache, because that is what m1 fetched.
"""
import argparse
import collections
import csv
import glob
import hashlib
import json
import os
import re
import sys
from datetime import date

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")
CACHE = os.path.join(ROOT, "build_cache")
RAW = os.path.join(CACHE, "m1_data", "pubchem_raw")
M2 = os.path.join(CACHE, "m2_data")

# PubChem PC-Assay enums. Checked against the deposits' own names rather than taken on trust:
# project_category 1-4 are the NIH MLSCN / MLPCN screening networks, whose records are named
# "uHTS identification of ..." and "qHTS Assay for Inhibitors of ...".
OUTCOME_SCREENING = 1          # 1 screening, 2 confirmatory, 3 summary, 0 other
SCREEN_CATEGORIES = {1, 2, 3, 4}
UHTS = re.compile(r"\buHTS\b|\bqHTS\b|ultra[- ]high[- ]throughput", re.I)
PLATE = re.compile(r"\b(1536|384|96)[- ]well", re.I)

# At least this many matching records before a level is published at all. Below it the page says
# there is not enough screening data, exactly as it does for a protein with no campaigns, rather
# than falling back to a number nobody can check.
MIN_RECORDS = 20

COLUMNS = ["stat_id", "entry_id", "level", "score", "basis_readout", "n_readouts", "n_records",
           "n_screening", "screening_share", "n_primary", "n_uhts", "n_plate_1536",
           "readout_labels", "source", "retrieved_on", "method_version", "inputs_digest", "notes"]

# How much of the digest to keep. Sixteen hex characters is 64 bits: this is a staleness stamp
# compared against a value computed from the same tables a moment earlier, not a guard against
# anyone forging one, and the whole hash repeated on 117 rows is 7 KB of a 48 KB file.
DIGEST_CHARS = 16

# Readout weights come from this view of the usage rows: the function-class scope (one row per
# class rather than per gene, so a well-studied protein does not dominate) and the inhibition view
# (the broadest, since it includes the campaigns whose text names no direction).
WEIGHT_SCOPE, WEIGHT_EFFECT = "function_class", "inhibition"

NOTE = ("counted on individual public assay records, not campaigns: one PubChem AID is one assay "
        "record, so a confirmatory assay cannot borrow its paper's screen")


def split(cell):
    return [x.strip() for x in re.split(r"[;|]", cell or "") if x.strip()]


def read_rows(path):
    with open(path, newline="", encoding="utf-8-sig") as h:
        return list(csv.DictReader(h))


def levels_from_config():
    """Thresholds live in data/config.json beside the prevalence levels, so the cutoffs are visible
    and adjustable instead of buried in this file. Highest first."""
    with open(os.path.join(DATA, "config.json"), encoding="utf-8") as h:
        cfg = json.load(h)
    got = (cfg.get("screening") or {}).get("levels")
    if not got:
        raise SystemExit("data/config.json has no screening.levels block; add it before running")
    return [(name, int(n)) for name, n in got], (cfg.get("screening") or {}).get("min_records",
                                                                                MIN_RECORDS)


def level_of(n_screening, levels):
    for name, floor in levels:
        if n_screening >= floor:
            return name
    return levels[-1][0]


# ---------------------------------------------------------------- the records
def load_records():
    """Every cached PubChem assay record, with the three screening properties of the record itself."""
    out = {}
    for p in glob.glob(os.path.join(RAW, "*.json")):
        try:
            with open(p, encoding="utf-8") as h:
                doc = json.load(h)
        except (OSError, ValueError):
            continue
        for c in doc.get("PC_AssayContainer") or []:
            descr = (c.get("assay") or {}).get("descr") or {}
            aid = (descr.get("aid") or {}).get("id")
            if aid is None:
                continue
            name = descr.get("name") or ""
            text = " ".join(descr.get("description") or [])
            fmts = set(PLATE.findall(name + " " + text))
            out[str(aid)] = {
                "primary": descr.get("activity_outcome_method") == OUTCOME_SCREENING,
                "network": descr.get("project_category") in SCREEN_CATEGORIES,
                "uhts": bool(UHTS.search(name)),
                "p1536": "1536" in fmts,
            }
    return out


def label_records(records):
    """Attach the m2 labels to each record: functions, technologies and cell-free/cell-based.

    One AID can be labeled under several genes. It is the same deposit each time, so the labels are
    unioned and the record is still counted once."""
    lab = collections.defaultdict(lambda: {"f": set(), "t": set(), "x": set()})
    for p in sorted(glob.glob(os.path.join(M2, "*_labeled.csv"))):
        try:
            rows = read_rows(p)
        except (OSError, ValueError):
            continue
        for r in rows:
            aid = (r.get("pubchem_aid") or "").strip()
            if not aid or aid not in records:
                continue
            e = lab[aid]
            e["f"].update(split(r.get("function_labels")))
            e["t"].update(split(r.get("technology_labels")))
            if r.get("context"):
                e["x"].add(r["context"].strip())
    return lab


# ---------------------------------------------------------------- the entries
def readout_weights(path):
    """How often campaigns for each entry used each readout, from the published usage rows.

    Streamed rather than loaded: the file is about 30 MB and 113,000 rows."""
    w = collections.defaultdict(int)
    if not os.path.exists(path):
        return w
    with open(path, newline="", encoding="utf-8-sig") as h:
        for r in csv.DictReader(h):
            if r.get("scope_type") != WEIGHT_SCOPE or r.get("effect") != WEIGHT_EFFECT:
                continue
            rd = (r.get("readout") or "").strip()
            if not rd or rd.startswith("plate:"):
                continue
            try:
                w[(r["entry_id"], rd)] += int(r.get("n_campaigns_using") or 0)
            except ValueError:
                continue
    return w


def load_patterns(path=None):
    """The label -> pattern mapping, compiled. A bad pattern is reported and skipped, not fatal."""
    out = []
    for r in read_rows(path or os.path.join(DATA, "readout_labels.csv")):
        try:
            out.append((r["label"], re.compile(r["pattern"], re.I)))
        except re.error as exc:
            print("readout_labels.csv: skipping %s, bad pattern (%s)" % (r["label"], exc))
    return out


def entry_readout_labels(assays, patterns):
    """An entry's readouts, mapped to the technology labels the campaign data uses.

    Same keyword mapping as the page's readout shares and instrument gating, so an entry cannot be
    credited here with a readout it is not credited with there.

    One item at a time, split on [;|] exactly as the page does (`split` in docs/index.html), and NOT
    against the whole field. An anchored pattern means something different against the two: when
    IC3's readouts gained 'Manual whole-cell patch clamp' beside the automated one, the narrowed
    `Automated patch clamp` pattern `^(?!.*\\b(manual|conventional)\\b).*patch[- ]clamp` stopped
    matching the joined field, because the word 'manual' now appeared somewhere in it. IC3 lost its
    automated label here while keeping it on the page, and was scored very_low on the 20 records of
    a readout it had just acquired."""
    out = {}
    for a in assays:
        items = [t.strip() for t in re.split(r"[;|]", a.get("readouts") or "") if t.strip()]
        got = {lab for lab, rx in patterns if any(rx.search(t) for t in items)}
        out[a["entry_id"]] = got
    return out


# ------------------------------------------------------------ what produced the file
def input_digest(reads, weights, levels, min_records):
    """A short hash of everything in data/ that can change what this file writes.

    The three things hashed are what the run consumed, not the files it read:

      * each entry's technology labels, which is assays.csv's `readouts` seen through
        readout_labels.csv's patterns. Both tables reach the output only through this, so hashing it
        covers both -- and an edit to either that leaves every entry's labels alone, such as
        anchoring a pattern that was already matching the same items, correctly does not move the
        digest. Entries with no label are left out: they get no row, so they cannot change one.
      * the (entry, readout) weight pairs from usage_stats.csv, which is the 1,051 pairs this file
        reads rather than the 113,000 rows it streams past.
      * the level thresholds and the record floor from config.json, which decide where a score lands.

    Not hashed: build_cache/m1_data and m2_data, which supply the record counts. They are not
    committed, so no checkout -- and no CI run -- can compare them against anything.

    Order is fixed by sorting, so two runs over the same tables agree.
    """
    h = hashlib.sha256()
    for entry in sorted(k for k, v in reads.items() if v):
        h.update(("%s\t%s\n" % (entry, "; ".join(sorted(reads[entry])))).encode("utf-8"))
    h.update(b"-- weights --\n")
    for (entry, readout), n in sorted(weights.items()):
        h.update(("%s\t%s\t%d\n" % (entry, readout, n)).encode("utf-8"))
    h.update(("-- levels --\n%s\n%d\n"
              % (json.dumps(levels, sort_keys=True), min_records)).encode("utf-8"))
    return h.hexdigest()[:DIGEST_CHARS]


def digest_from_data():
    """Recompute the digest from the committed tables, exactly as a run of this file would.

    About 0.8 seconds, nearly all of it streaming usage_stats.csv. Used by
    tests/test_screening_freshness.py and tools/publish_check.py; a run writes the same value from
    the inputs it already has in hand rather than reading them twice.
    """
    levels, min_records = levels_from_config()
    reads = entry_readout_labels(read_rows(os.path.join(DATA, "assays.csv")), load_patterns())
    weights = readout_weights(os.path.join(DATA, "usage_stats.csv"))
    return input_digest(reads, weights, levels, min_records)


def table_path():
    return os.path.join(DATA, "screening_stats.csv")


def recorded_digest(path=None):
    """The digest the committed table records, or None if it records none or disagrees with itself.

    One value for the whole file: every row comes from one run, so more than one distinct value
    means the file was assembled from two, which is itself a reason to regenerate it.

    A missing file raises, rather than reading as None: the table is optional to tools/build_db.py,
    which publishes no levels without it, and a caller has to tell "no table here" apart from "a
    table that does not say what produced it". tools/publish_check.py checks os.path.exists first.
    """
    rows = read_rows(path or table_path())
    got = {(r.get("inputs_digest") or "").strip() for r in rows} - {""}
    return got.pop() if len(got) == 1 else None


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default=os.path.join(DATA, "screening_stats.csv"))
    ap.add_argument("--report", action="store_true", help="print the per-entry table")
    ap.add_argument("--retrieved-on", default=date.today().isoformat())
    args = ap.parse_args(argv)

    levels, min_records = levels_from_config()
    assays = read_rows(os.path.join(DATA, "assays.csv"))
    patterns = load_patterns()

    records = load_records()
    print("cached PubChem assay records: %d" % len(records))
    labels = label_records(records)
    print("records carrying m2 labels    : %d" % len(labels))

    # ---- count per technology label, over every labeled record
    per_tech = collections.defaultdict(collections.Counter)
    for aid, lab in labels.items():
        r = records[aid]
        screening = bool(r["primary"] or r["uhts"] or r["p1536"])
        for t in lab["t"]:
            k = per_tech[t]
            k["records"] += 1
            k["primary"] += r["primary"]
            k["uhts"] += r["uhts"]
            k["p1536"] += r["p1536"]
            k["screening"] += screening
    print("technology labels with any record: %d, with at least %d: %d"
          % (len(per_tech), min_records,
             sum(1 for k in per_tech.values() if k["records"] >= min_records)))

    weights = readout_weights(os.path.join(DATA, "usage_stats.csv"))
    print("readout weights from usage_stats.csv: %d (entry, readout) pairs" % len(weights))

    reads = entry_readout_labels(assays, patterns)
    no_tech = [a["entry_id"] for a in assays if not reads[a["entry_id"]]]

    rows, thin = [], []
    version = "scr-" + args.retrieved_on.replace("-", "")
    # Which tables this run read, so a later checkout can tell whether they have moved since. Built
    # from the inputs already in hand above, not by reading them again.
    digest = input_digest(reads, weights, levels, min_records)
    print("inputs digest: %s" % digest)
    for a in assays:
        want_t = reads[a["entry_id"]]
        if not want_t:
            continue
        # The entry's best-evidenced readout: most screening records, among readouts that clear the
        # floor. Ties go to the larger sample, then to the name, so the pick is deterministic.
        ok = [(t, per_tech[t]) for t in sorted(want_t) if per_tech[t]["records"] >= min_records]
        if not ok:
            thin.append(a["entry_id"])
            continue
        wts = {t: weights.get((a["entry_id"], t), 0) for t, _ in ok}
        note = NOTE
        if not sum(wts.values()):
            # No campaign for this entry states any of its readouts, so there is nothing to weight
            # by; every readout counts equally and the note says so.
            wts = {t: 1 for t in wts}
            note = NOTE + "; no campaign states a readout for this entry, so its readouts are " \
                          "weighted equally rather than by use"
        wsum = sum(wts.values())
        score = sum(wts[t] * k["screening"] for t, k in ok) / wsum
        tot = collections.Counter()
        for t, k in ok:
            if wts[t]:
                for key in ("records", "screening", "primary", "uhts", "p1536"):
                    tot[key] += k[key]
        dominant = max(ok, key=lambda tk: (wts[tk[0]], tk[1]["screening"], tk[0]))[0]
        rows.append(dict(zip(COLUMNS, [
            "%s-screening" % a["entry_id"], a["entry_id"], level_of(score, levels), round(score, 1),
            dominant, sum(1 for t in wts if wts[t]), tot["records"], tot["screening"],
            round(tot["screening"] / tot["records"], 4) if tot["records"] else "",
            tot["primary"], tot["uhts"], tot["p1536"], "; ".join(sorted(want_t)),
            "screening_from_pubchem.py (PubChem BioAssay records, labeled by m2)",
            args.retrieved_on, version, digest, note])))

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=COLUMNS)
        w.writeheader()
        for r in sorted(rows, key=lambda r: r["entry_id"]):
            w.writerow(r)
    print("wrote %s: %d of %d entries have a measured level" % (args.out, len(rows), len(assays)))
    if no_tech:
        print("  %d entry/entries name no readout this file can map, so they get no row: %s"
              % (len(no_tech), ", ".join(sorted(no_tech))))
    if thin:
        print("  %d entry/entries name only readouts with fewer than %d records: %s"
              % (len(thin), min_records, ", ".join(sorted(thin))))
    byl = collections.Counter(r["level"] for r in rows)
    print("  levels: %s" % ", ".join("%s=%d" % (n, byl.get(n, 0)) for n, _ in levels))
    if args.report:
        print()
        print("%-40s %7s %9s %6s %7s %6s %6s  %s"
              % ("technology", "records", "screening", "share", "primary", "uHTS", "1536", "level"))
        for t, k in sorted(per_tech.items(), key=lambda kv: -kv[1]["screening"]):
            if k["records"] < min_records:
                continue
            print("%-40s %7d %9d %5.0f%% %7d %6d %6d  %s"
                  % (t[:40], k["records"], k["screening"], 100 * k["screening"] / k["records"],
                     k["primary"], k["uhts"], k["p1536"], level_of(k["screening"], levels)))
        print()
        print("%-7s %-11s %7s %-34s %4s %9s %8s"
              % ("entry", "level", "score", "mostly measured by", "rds", "screening", "records"))
        for r in sorted(rows, key=lambda r: -r["score"]):
            print("%-7s %-11s %7.1f %-34s %4d %9d %8d"
                  % (r["entry_id"], r["level"], r["score"], r["basis_readout"][:34],
                     r["n_readouts"], r["n_screening"], r["n_records"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
