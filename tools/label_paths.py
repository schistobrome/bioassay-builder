#!/usr/bin/env python3
"""Measure how the campaign labels behind the occurrence numbers were produced, and write
data/label_paths.csv.

Every percentage on the website is a share of campaigns whose function a label names. A label can
reach a campaign by four different routes, and they are not equally strong:

    rule                  a synonym matched the assay's own text
    semantic              the meaning model decided, with a score above the threshold
    implied by domain     nothing in the assay text matched; the label comes from the domains
                          UniProt annotates on the protein
    implied by EC number  nothing matched; the label comes from the protein's EC number

The last two say what the protein is, not what the assay measured. They are applied only to
cell-free records that state a direction and name no binding (see m2_label.label_records), but
within that population they are inference, and a reader judging an occurrence share deserves to
know how much of it rests on inference rather than on an assay description.

Until now that was recorded nowhere a reader could reach it. scripts/m2_label.py writes the route
for each record into the function_method and technology_method columns of
build_cache/m2_data/*_labeled.csv, the aggregation into data/usage_stats.csv counts campaigns and
drops it, and meta.method_versions in the published file pins the version of the labeling rules
without saying which rules fired. This tool closes that gap: it reads the label cache, counts
campaigns per route, and writes the counts into data/ where tools/build_db.py can publish them.

Run it from the repo folder after a relabel:

    python tools/label_paths.py              # write data/label_paths.csv
    python tools/label_paths.py --check      # print the counts, write nothing; exit 2 if stale

The counting unit is the campaign, not the record, because the campaign is what the published
numbers count: one independent study, counted once even when ChEMBL, PubChem and BindingDB all hold
a copy. Campaigns are formed with build_database's own pubchem_originals() and record_campaign(),
imported rather than copied, so this tool cannot drift from the aggregation it describes.

The file is stamped with the method_version the labels carry, read off data/usage_stats.csv rather
than from this tool or from m2_label.RULES_VERSION. tools/build_db.py refuses to publish the block
when that stamp disagrees with the rows, so a relabel that nobody re-measured cannot ship its
predecessor's provenance. The same discipline as meta.method_versions, for the same reason.

Needs build_cache/m2_data, which is not committed: a clone cannot regenerate the file, and does not
need to. data/label_paths.csv is committed and changes only when the labels do.
"""
import argparse, collections, csv, glob, os, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import build_database as bd                                              # noqa: E402

OUT = os.path.join(bd.DATA, "label_paths.csv")
USAGE = os.path.join(bd.DATA, "usage_stats.csv")
COLUMNS = ["axis", "path", "n_campaigns", "n_campaigns_only", "n_labels", "n_campaigns_labeled",
           "n_campaigns_inferred_only", "n_campaigns_total", "source", "retrieved_on",
           "method_version", "notes"]
SOURCE = "tools/label_paths.py (counted from build_cache/m2_data, written by scripts/m2_label.py)"

# The routes each axis can take, in the order the page explains them: strongest evidence first. Both
# axes are published because both are read -- function labels produce the occurrence shares,
# technology labels the readout shares. A route is listed even when it produced nothing, because a
# zero is the point: it says the route was open and no label came through it.
PATHS = {
    "function": ["rule", "semantic", "implied by domain", "implied by EC number"],
    "technology": ["rule", "semantic", "abstract"],
}
# The routes that never read the assay's own description. Counted together as well as separately:
# a campaign can be labeled by both of them at once, and adding up the two routes' `only` columns
# would then miss it. No campaign in the current cache mixes them, but a figure the page quotes
# should not depend on that staying true.
INFERRED = {"implied by domain", "implied by EC number"}
NOTES = {
    "rule": "a synonym in scripts/term_table.csv matched the assay's own text",
    "semantic": "the meaning model scored a match above the threshold; needs sentence-transformers "
                "and numpy, which requirements.txt leaves optional",
    "abstract": "no synonym matched the assay text and the paper's abstract named exactly one method",
    "implied by domain": "no synonym matched the assay text; the label comes from the domains UniProt "
                         "annotates on the protein, so it says what the protein is",
    "implied by EC number": "no synonym matched the assay text; the label comes from the protein's EC "
                            "number, so it says what the protein is",
}


def route(method):
    """The route a *_method cell records. 'semantic 0.73' carries its score; the score is the
    threshold's business, not provenance, so every semantic hit counts as one route."""
    method = (method or "").strip()
    if method.startswith("semantic"):
        return "semantic"
    return method


def stamp():
    """(retrieved_on, method_version) read off data/usage_stats.csv -- the labels being described.

    Several values of either would mean the table holds rows from more than one label build; they
    are joined rather than reduced to the first, so build_db.py compares a set against a set and a
    mixed table cannot pass as a clean one.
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


def measure(labels_dir=None):
    """Campaign counts per axis and route, over every labeled protein in the cache.

    Returned per axis: `total` campaigns, `labeled` campaigns carrying at least one label on that
    axis, `inferred_only` campaigns whose every label came from a route in INFERRED, and for each
    route `campaigns` (at least one of the campaign's labels came this way), `only` (all of them
    did) and `labels` (label occurrences).

    `only` is the number that answers a reader's question. A campaign whose labels are part text
    match and part inference is not evidence of the same kind as one that is wholly inferred, and
    counting both under one heading would overstate either the inference or the text.
    """
    labels_dir = labels_dir or bd.LABELS
    csv.field_size_limit(10 ** 7)
    axes = ("function", "technology")
    out = {a: {"total": 0, "labeled": 0, "inferred_only": 0,
               "paths": {p: {"campaigns": 0, "only": 0, "labels": 0} for p in PATHS[a]}}
           for a in axes}
    unknown = collections.Counter()
    files = sorted(glob.glob(os.path.join(labels_dir, "*_labeled.csv")))
    for path in files:
        records = bd.read_csv(path)
        if not records:
            continue
        originals = bd.pubchem_originals(records)
        grouped = collections.defaultdict(list)
        for record in records:
            grouped[bd.record_campaign(record, originals)].append(record)
        for axis in axes:
            out[axis]["total"] += len(grouped)
            for rows in grouped.values():
                routes = collections.Counter()
                for record in rows:
                    names = [x for x in (record.get(axis + "_labels") or "").split("|") if x.strip()]
                    if not names:
                        continue
                    taken = route(record.get(axis + "_method"))
                    if taken not in out[axis]["paths"]:
                        unknown[(axis, taken)] += 1          # a new route in m2_label.py, unpublished
                        continue
                    routes[taken] += len(names)
                if not routes:
                    continue
                out[axis]["labeled"] += 1
                if set(routes) <= INFERRED:
                    out[axis]["inferred_only"] += 1
                for taken, n in routes.items():
                    out[axis]["paths"][taken]["campaigns"] += 1
                    out[axis]["paths"][taken]["labels"] += n
                    if len(routes) == 1:
                        out[axis]["paths"][taken]["only"] += 1
    return out, len(files), unknown


def rows_for(counts, retrieved_on, method_version):
    rows = []
    for axis in ("function", "technology"):
        for name in PATHS[axis]:
            got = counts[axis]["paths"][name]
            rows.append(dict(zip(COLUMNS, [
                axis, name, got["campaigns"], got["only"], got["labels"],
                counts[axis]["labeled"], counts[axis]["inferred_only"], counts[axis]["total"],
                SOURCE, retrieved_on, method_version, NOTES[name]])))
    return rows


def show(counts):
    for axis in ("function", "technology"):
        c = counts[axis]
        print("%s labels: %s of %s campaigns carry one, %s of those from inference alone" % (
            axis, format(c["labeled"], ","), format(c["total"], ","),
            format(c["inferred_only"], ",")))
        for name in PATHS[axis]:
            got = c["paths"][name]
            share = (100.0 * got["only"] / c["labeled"]) if c["labeled"] else 0.0
            print("   %-22s %9s campaigns %9s only (%4.1f%%) %9s labels" % (
                name, format(got["campaigns"], ","), format(got["only"], ","), share,
                format(got["labels"], ",")))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true",
                    help="print the counts and write nothing; exit 2 if data/label_paths.csv "
                         "disagrees with them")
    args = ap.parse_args()

    if not os.path.isdir(bd.LABELS):
        print("No label cache at %s, so there is nothing to measure." % bd.LABELS)
        print("It is written by scripts/build_database.py and is not committed.")
        return 1
    retrieved_on, method_version = stamp()
    counts, files, unknown = measure()
    print("Read %s labeled protein files." % format(files, ","))
    show(counts)
    for (axis, name), n in unknown.most_common():
        print("WARNING: %s labels on %s campaign(s) took route '%s', which this tool does not "
              "publish. Add it to PATHS and NOTES." % (axis, format(n, ","), name))
    rows = rows_for(counts, retrieved_on, method_version)

    if args.check:
        current = bd.read_csv(OUT)
        same = [{k: str(v) for k, v in r.items()} for r in rows] == \
               [{k: (r.get(k) or "") for k in COLUMNS} for r in current]
        print("data/label_paths.csv is %s." % ("current" if same else "OUT OF DATE"))
        return 0 if same else 2
    bd.write_csv(OUT, rows, COLUMNS)
    print("Wrote %s (%d rows), stamped %s." % (OUT, len(rows), method_version))
    return 0


if __name__ == "__main__":
    sys.exit(main())
