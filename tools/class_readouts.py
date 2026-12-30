#!/usr/bin/env python3
"""Measure which methods campaigns used that the playbook does not describe, and write
data/class_readouts.csv.

The playbook holds 128 assay types. Public campaigns for the same proteins used a good many methods
that none of those entries lists, and until now the site said nothing about it: an entry that is not
there is indistinguishable, to a reader, from a method nobody uses. build_output/readout_suggestions.csv
has counted them on every run since the pipeline was written, and nothing published it, because it is
built from build_cache/ and a clone cannot regenerate it.

This tool writes the evidence into data/, where tools/build_db.py can publish it.

WHAT IS MEASURED, AND WHY IT IS NOT A VERDICT

Nothing here asks whether the playbook covers a technology. That question is answered at publish time
instead, by matching data/readout_labels.csv patterns against the readouts of the entries the page is
actually showing. Two reasons:

  The answer depends on the reader. A visitor looking at GAK sees the protein_kinase entries AND the
  protein_phosphatase ones, so a method either of them names is on screen; a visitor looking at SGK1,
  a kinase and nothing else, sees fewer. A table that decided coverage per class could not say that.

  A verdict goes stale and a count does not. Add a readout to an entry in data/assays.csv and the
  method stops being a gap that moment -- with the verdict stored here, the file would have to be
  re-measured from caches a clone does not have, and until somebody did, the site would advertise a
  gap that had been filled. Storing campaign counts alone means a playbook edit takes effect on the
  next build and this file never needs touching.

So every row is a plain count: for one function class and one technology, how many campaigns used it.

THE COUNT THE PAGE QUOTES IS n_campaigns_sole_label

A campaign usually names more than one method -- "scintillation proximity" in a sentence yields
Radiometric, Scintillation proximity assay and Radioligand binding together. If the playbook lists any
one of them, the campaign is already on the page, and counting it as missing would overstate the gap.
Measured over the 76 largest class/technology pairs, that overstatement is most of the number: only
about a fifth of those campaigns were invisible (review chunk 30, and the split now written into
build_output/readout_suggestions.csv).

n_campaigns_sole_label counts only the campaigns whose *single* technology label was this one. Those
can never ride on another entry's readout, whatever the playbook says, so the figure cannot be
overstated by coverage the page decides later -- which is exactly the property a published number needs
when the thing it depends on is settled somewhere else.

n_campaigns is kept beside it because the two together say something the page does not have to show:
how often the method is used at all, against how often it is the whole story.

THE STAMP

Stamped with the retrieved_on and method_version the usage rows carry, read off data/usage_stats.csv.
tools/build_db.py refuses to publish the block when the stamp disagrees with the rows, so a relabel
that nobody re-measured cannot ship its predecessor's numbers. The same discipline as
tools/label_paths.py, for the same reason.

Classes are recomputed from data/function_classes.csv exactly as aggregate() does -- from each
protein's cached UniProt entry, falling back to the stored classes when there is none -- so an edit to
the class rules reaches this table and data/usage_stats.csv the same way.

Run it from the repo folder, after an aggregate:

    python tools/class_readouts.py             # write data/class_readouts.csv
    python tools/class_readouts.py --check     # print the counts, write nothing; exit 2 if stale

Needs build_cache/summary/, which is not committed: a clone cannot regenerate the file and does not
need to. data/class_readouts.csv is committed and changes only when the campaign data does.
"""
import argparse
import collections
import csv
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import build_database as bd                                              # noqa: E402

OUT = os.path.join(bd.DATA, "class_readouts.csv")
USAGE = os.path.join(bd.DATA, "usage_stats.csv")
LABELS = os.path.join(bd.DATA, "readout_labels.csv")
CLASSES = os.path.join(bd.DATA, "function_classes.csv")
COLUMNS = ["class_id", "technology", "n_campaigns", "n_campaigns_sole_label", "n_proteins",
           "n_campaigns_in_class", "source", "retrieved_on", "method_version", "notes"]
SOURCE = "tools/class_readouts.py (counted from build_cache/summary, written by scripts/build_database.py)"
NOTE = ("campaigns of this class whose technology labels name this method; sole_label counts the ones "
        "that named no other method, so no playbook readout can already be showing them")
# Below this many sole-label campaigns a row is noise: one or two campaigns on one protein says
# nothing about a class. 10 keeps 382 rows over 37 classes; 5 would keep 525 and 25 would keep 242.
MIN_SOLE = 10


def stamp():
    """(retrieved_on, method_version) read off data/usage_stats.csv -- the labels being described.

    Several values of either mean the table holds rows from more than one label build; they are
    joined rather than reduced to the first, so build_db.py compares a set against a set.
    """
    csv.field_size_limit(10 ** 7)
    dates, versions = set(), set()
    with open(USAGE, newline="", encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle):
            if (row.get("retrieved_on") or "").strip():
                dates.add(row["retrieved_on"].strip())
            if (row.get("method_version") or "").strip():
                versions.add(row["method_version"].strip())
    return "|".join(sorted(dates)), "|".join(sorted(versions))


def known_technologies(path=None):
    """The technologies data/readout_labels.csv can recognise in a curated readouts field.

    A technology with no row is left out of the table entirely. The page decides coverage by matching
    these patterns, so without one it could not tell whether an entry already names the method, and a
    row it cannot judge would be published as a gap on no evidence. tools/build_db.py already warns
    about such a term; this is the same rule, applied before anything is written.
    """
    return {r["label"] for r in bd.read_csv(path or LABELS) if (r.get("pattern") or "").strip()}


def protein_classes(summary, classes_rows):
    """The classes aggregate() would give this protein: recomputed from its cached UniProt entry when
    there is one, the stored list otherwise. Mirrors the block in aggregate(), so the two cannot give
    a protein different classes."""
    if classes_rows:
        entry = bd.read_json(os.path.join(bd.m1.DATA, "uniprot_%s.json" % summary["acc"]))
        if entry:
            return [c for c in bd.m4.classify(bd.m4.summarize_entry(entry), classes_rows)
                    if c != "generic"]
    return [c for c in (summary.get("classes") or []) if c != "generic"]


def campaigns_of(summary, use_bdb=True):
    """The protein's campaigns as aggregate() counts them: BindingDB joined, copies of one study
    collapsed to a single key. Imported from build_database rather than reimplemented."""
    extra = {}
    if use_bdb:
        path = os.path.join(bd.SUMMARY_BDB, bd.safe(summary["acc"]) + ".json")
        if os.path.exists(path):
            extra = bd.read_json(path) or {}
    aliases = extra.get("aliases") or {}
    own = [dict(c, c=bd.canonical_campaign(c["c"], aliases)) for c in summary["campaigns"]]
    other = [dict(c, c=bd.canonical_campaign(c["c"])) for c in extra.get("campaigns") or []]
    return bd.merge_campaign_lists(own, other)


def measure(summary_dir=None, classes_rows=None, known=None, use_bdb=True):
    """Per (class, technology): campaigns, sole-label campaigns, proteins, and the class's size."""
    summary_dir = summary_dir or bd.SUMMARY
    known = known_technologies() if known is None else known
    if classes_rows is None:
        classes_rows = bd.m4.read_table(CLASSES) if os.path.exists(CLASSES) else []
    camps = collections.defaultdict(set)
    sole = collections.defaultdict(set)
    prots = collections.defaultdict(set)
    size = collections.defaultdict(set)
    n_read = 0
    for name in sorted(os.listdir(summary_dir)):
        if not name.endswith(".json"):
            continue
        summary = bd.read_json(os.path.join(summary_dir, name))
        if not summary:
            continue
        n_read += 1
        classes = protein_classes(summary, classes_rows)
        if not classes:
            continue
        merged = campaigns_of(summary, use_bdb)
        for cls in classes:
            size[cls].update(c["c"] for c in merged)
            for c in merged:
                for tech in c["t"]:
                    if tech not in known:
                        continue
                    camps[(cls, tech)].add(c["c"])
                    prots[(cls, tech)].add(summary["acc"])
                    if len(c["t"]) == 1:
                        sole[(cls, tech)].add(c["c"])
    return {"campaigns": camps, "sole": sole, "proteins": prots, "class_size": size,
            "proteins_read": n_read}


def rows_for(counts, retrieved_on, method_version, min_sole=MIN_SOLE):
    rows = []
    for key in counts["campaigns"]:
        if len(counts["sole"][key]) < min_sole:
            continue
        cls, tech = key
        rows.append(dict(zip(COLUMNS, [
            cls, tech, len(counts["campaigns"][key]), len(counts["sole"][key]),
            len(counts["proteins"][key]), len(counts["class_size"][cls]),
            SOURCE, retrieved_on, method_version, NOTE])))
    # Sorted so a diff of this file reads as a change in the numbers, not a change in the order.
    rows.sort(key=lambda r: (r["class_id"], -r["n_campaigns_sole_label"], r["technology"]))
    return rows


def show(rows, counts):
    print("%d row(s) over %d class(es) and %d technolog(ies), at %d+ sole-label campaigns."
          % (len(rows), len({r["class_id"] for r in rows}),
             len({r["technology"] for r in rows}), MIN_SOLE))
    print("(%d class/technology pairs were measured; the rest fall below the floor.)"
          % len(counts["campaigns"]))
    for r in sorted(rows, key=lambda r: -r["n_campaigns_sole_label"])[:10]:
        print("   %-22s %-40s %5s sole of %5s campaigns, %4s proteins"
              % (r["class_id"], r["technology"][:40], format(r["n_campaigns_sole_label"], ","),
                 format(r["n_campaigns"], ","), format(r["n_proteins"], ",")))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true",
                    help="print the counts and write nothing; exit 2 if data/class_readouts.csv "
                         "disagrees with them")
    ap.add_argument("--min-sole", type=int, default=MIN_SOLE,
                    help="smallest number of sole-label campaigns a row must have (default %d)"
                         % MIN_SOLE)
    args = ap.parse_args(argv)

    if not os.path.isdir(bd.SUMMARY):
        print("No summary cache at %s, so there is nothing to measure." % bd.SUMMARY)
        print("It is written by scripts/build_database.py and is not committed.")
        return 1
    retrieved_on, method_version = stamp()
    counts = measure()
    print("Read %s protein summaries." % format(counts["proteins_read"], ","))
    rows = rows_for(counts, retrieved_on, method_version, args.min_sole)
    show(rows, counts)

    if args.check:
        current = bd.read_csv(OUT) if os.path.exists(OUT) else []
        same = [{k: str(v) for k, v in r.items()} for r in rows] == \
               [{k: (r.get(k) or "") for k in COLUMNS} for r in current]
        print("data/class_readouts.csv is %s." % ("current" if same else "OUT OF DATE"))
        return 0 if same else 2
    bd.write_csv(OUT, rows, COLUMNS)
    print("Wrote %s (%d rows), stamped %s." % (OUT, len(rows), method_version))
    return 0


if __name__ == "__main__":
    sys.exit(main())
