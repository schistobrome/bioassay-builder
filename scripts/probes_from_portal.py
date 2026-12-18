#!/usr/bin/env python3
"""Turn the Chemical Probes Portal export into data/probes.csv, one row per probe-target pair.

    py scripts\\probes_from_portal.py
    py scripts\\probes_from_portal.py --source <path to the export> --out data\\probes.csv
    py scripts\\probes_from_portal.py --report-only          # say what would be written, write nothing

Why this exists. Every assay row's `reagents` field ends with a generic "control inhibitor" or
"reference inhibitor". The Portal names a specific, expert-rated compound for a specific protein,
so the app can say which compound to use instead of that the user needs one.

This is a generated table like data/usage_stats.csv, not a curated one: it is rewritten wholesale
from the export and is not reviewed row by row. Nothing here reaches data/assays.csv.

The export lives in data/public/, which is gitignored, so it is present only on the machine that
downloaded it. Without it this script writes nothing and leaves any existing data/probes.csv alone,
which keeps the build working for a clone that has no copy.

Source: the Chemical Probes Portal (www.chemicalprobes.org), Institute of Cancer Research. The site
footer licenses the resource under CC BY-SA 4.0 and the FAQ states the whole database may be
downloaded. Attribution travels with the data in the `source` column and in data/config.json.

Standard library only. Read-only with respect to the export.
"""

import argparse
import collections
import csv
import glob
import json
import os
import re
import sys
from datetime import date, datetime

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXPORT_DIR = os.path.join(ROOT, "data", "public", "chemical_probes_portal")
UNIPROT_CACHE = os.path.join(ROOT, "build_cache", "m1_data")
OUT = os.path.join(ROOT, "data", "probes.csv")
SOURCE = "Chemical Probes Portal (www.chemicalprobes.org), CC BY-SA 4.0"

COLUMNS = [
    "probe_id", "probe_name", "gene", "accession", "target_name", "target_class", "target_subclass",
    "mechanism", "effect", "rating_cell", "rating_organism", "n_ratings", "unsuitable",
    "control_compound", "potency", "potency_assay", "potency_cells", "potency_assay_cells",
    "potency_measure", "organism", "dose", "pains", "toxicophore", "chembl_id", "inchikey",
    "cansar_id", "reference_url", "url", "published_on", "retrieved_on", "source",
]

# The Portal's own `Mechanism of action` vocabulary, mapped onto the three effect choices the app
# already offers in step 3. Modulator and Other name a real mechanism but not a direction, so they
# get no effect and are shown whatever the user picked rather than filed under the wrong one.
EFFECT = {
    "inhibitor": "inhibition",
    "covalent inhibitor": "inhibition",
    "antagonist": "inhibition",
    "agonist": "activation",
    "activator": "activation",
    "degrader (protac)": "degradation",
    "molecular glue": "degradation",
    "molecular glues": "degradation",
    "modulator": "",
    "other": "",
}

split = lambda s: [x.strip() for x in (s or "").split(",") if x.strip()]


def probe_id(url, name):
    """A stable id. The export has no id column; the Portal's own URL ends in a unique slug
    (`/tdi-10229`, `/unsuitables/jib-04`), which is both unique and resolvable by hand."""
    slug = (url or "").rstrip("/").rsplit("/", 1)[-1].strip().lower()
    return slug or re.sub(r"[^a-z0-9]+", "-", (name or "").lower()).strip("-")


def rating(value):
    """0.0 means unrated, not bad: 417 rows are 0.0 in cells and 686 in organism, and every one of
    them has `Number of Ratings` = 0. Returning a zero here would show an expert-reviewed probe at
    the bottom of the scale, so an unrated probe gets a blank and the app labels it unrated."""
    text = (value or "").strip()
    if not text:
        return ""
    try:
        number = float(text)
    except ValueError:
        return text
    if number <= 0:
        return ""
    return ("%g" % number)


def whole(value):
    text = (value or "").strip()
    try:
        return str(int(float(text)))
    except ValueError:
        return text


def measure(value):
    """`Potency in cells` holds the measure, not a number: IC50, EC50, DC50, sometimes spaced
    ("IC 50, EC 50"). Close the space so the labels match the rest of the database."""
    text = re.sub(r"\b(IC|EC|AC|DC|GI|KD|KI)\s+(50|90)\b", r"\1\2", (value or "").strip(), flags=re.I)
    return ", ".join(dict.fromkeys(split(text)))


def one_reference(text):
    """Normalise a single reference to a URL, or return "" if its form is not recognised.

    The cell is hand-entered and five rows carry a typo in the host: `www.doi/org/10...`,
    `www.di.org/10...`, `www.doi.org10.1038/...`, and one that drops the `10.` from the DOI
    (`www.doi.org/1158/1535-7163.MCT-09-0477`). Matching the DOI wherever it sits in the string
    absorbs the first three; the fourth needs the prefix put back.

    Starting with http is not enough on its own: 14 distinct cells hold a space inside the link, which
    makes them text that merely begins like a URL. `https://dx.doi.org/ 10.1039/d0ob00506a` has a
    space after the slash, and `https://pubmed.ncbi.nlm.nih.gov/Peer Reviewed at SGC` has prose where
    a PMID goes. Requiring the whole string to be a URL sends both down the rest of this function
    instead: the DOI search below recovers the first, and the second is reported as unrecognised,
    which is what it is. Two cells pair junk with a real DOI
    (`.../peer reviewed at SGC, https://dx.doi.org/10.6019/CHEMBL4630906`); because the junk used to
    pass through and the build publishes the first link only, the working reference was the one being
    hidden."""
    if re.match(r"https?://\S+\Z", text, flags=re.I):
        return text
    if re.match(r"^\d{6,9}$", text):
        return "https://pubmed.ncbi.nlm.nih.gov/%s/" % text
    doi = re.search(r"10\.\d{4,9}/\S+", text)
    if doi:
        return "https://doi.org/" + doi.group(0)
    truncated = re.search(r"\bdoi\b\S*?/(\d{4})/(\S+)", text, flags=re.I)
    if truncated:
        return "https://doi.org/10.%s/%s" % truncated.groups()
    return ""


def reference_url(value):
    """`Reference (PMID)` holds no PMIDs, and most filled cells hold several references rather than
    one: `www.doi.org/10.1021/acs.jmedchem.7b00796, https://pubmed.ncbi.nlm.nih.gov/28892380/`.
    Split the cell, normalise each part to a link, and return them in the project's `;` list form
    with the unrecognised parts reported separately.

    Split on a comma followed by space, not on every comma, because a DOI may contain a bare one."""
    text = (value or "").strip()
    if not text:
        return "", ""
    links, unparsed = [], []
    for part in [p.strip() for p in re.split(r",\s+", text) if p.strip()]:
        link = one_reference(part)
        (links if link else unparsed).append(link or part)
    return "; ".join(dict.fromkeys(links)), "; ".join(unparsed)


def effect_of(mechanism):
    """Take the first mechanism that names a direction. One row reads "Modulator, Molecular Glues",
    where the second half is the informative one."""
    for part in split(mechanism):
        mapped = EFFECT.get(part.lower())
        if mapped:
            return mapped
    return ""


def genes_for(accessions):
    """accession -> gene symbol, from the UniProt entries the pipeline already cached. Accessions
    with no cached entry keep a blank gene and are matched on accession instead."""
    found = {}
    for accession in sorted(accessions):
        path = os.path.join(UNIPROT_CACHE, "uniprot_%s.json" % accession)
        if not os.path.exists(path):
            continue
        try:
            with open(path, encoding="utf-8") as handle:
                entry = json.load(handle)
        except (ValueError, OSError):
            continue
        name = ((entry.get("genes") or [{}])[0].get("geneName") or {}).get("value", "")
        if name:
            found[accession] = name.strip().upper()
    return found


def newest_export(folder):
    files = sorted(glob.glob(os.path.join(folder, "ChemicalProbesPortal-*.csv")))
    return files[-1] if files else ""


def retrieved_from(path):
    """The export is named ChemicalProbesPortal-MM_DD_YYYY.csv. Fall back to the file's date."""
    match = re.search(r"(\d{2})_(\d{2})_(\d{4})", os.path.basename(path))
    if match:
        month, day, year = match.groups()
        try:
            return date(int(year), int(month), int(day)).isoformat()
        except ValueError:
            pass
    return datetime.fromtimestamp(os.path.getmtime(path)).date().isoformat()


def convert(path, keep_unsuitable=True):
    """Read the export and return (rows, notes). One row per probe-target pair."""
    notes = collections.Counter()
    with open(path, newline="", encoding="utf-8-sig") as handle:
        records = list(csv.DictReader(handle))
    if not records:
        return [], notes

    # Row 1 is a "Please cite the Chemical Probes Portal" banner with every other field empty.
    if "please cite" in (records[0].get("Probe name") or "").lower():
        records = records[1:]
        notes["citation banner skipped"] = 1

    accessions = set()
    for record in records:
        accessions.update(split(record.get("Uniprot ID")))
    gene_of = genes_for(accessions)
    notes["accessions"] = len(accessions)
    notes["accessions without a cached gene"] = len(accessions) - len(gene_of)

    retrieved = retrieved_from(path)
    rows = []
    for record in records:
        unsuitable = (record.get("Unsuitable") or "").strip().lower() == "yes"
        if unsuitable and not keep_unsuitable:
            notes["unsuitable rows dropped"] += 1
            continue
        ids = split(record.get("Uniprot ID"))
        # Target name, class and subclass are comma-separated lists that line up position by
        # position with the accessions (verified: equal lengths on all 1,027 targeted rows), so each
        # accession keeps its own target rather than the whole repeated list.
        names, classes, subclasses = (split(record.get(k)) for k in
                                      ("Target name", "Target class", "Target subclass"))
        aligned = len(names) == len(ids)
        if ids and not aligned:
            notes["rows where the target lists do not line up"] += 1
        link, unparsed = reference_url(record.get("Reference (PMID)"))
        if unparsed:
            notes["references in an unrecognised form"] += 1
        mechanism = ", ".join(split(record.get("Mechanism of action")))
        effect = effect_of(mechanism)
        if mechanism and not effect:
            notes["mechanisms with no effect direction"] += 1
        base = {
            "probe_id": probe_id(record.get("URL"), record.get("Probe name")),
            "probe_name": (record.get("Probe name") or "").strip(),
            "mechanism": mechanism,
            "effect": effect,
            "rating_cell": rating(record.get("Rating in cell")),
            "rating_organism": rating(record.get("Rating in organism")),
            "n_ratings": whole(record.get("Number of Ratings")),
            "unsuitable": "yes" if unsuitable else "",
            "control_compound": (record.get("Control compound") or "").strip(),
            "potency": (record.get("Potency value") or "").strip(),
            "potency_assay": (record.get("Potency assay") or "").strip(),
            "potency_cells": (record.get("Potency value in cells") or "").strip(),
            "potency_assay_cells": (record.get("Potency assay (cells)") or "").strip(),
            "potency_measure": measure(record.get("Potency in cells")),
            "organism": (record.get("Organism") or "").strip(),
            "dose": (record.get("Dose") or "").strip(),
            "pains": "yes" if (record.get("PAINS") or "").strip().lower() == "yes" else "",
            "toxicophore": "yes" if (record.get("Toxicophore") or "").strip().lower() == "yes" else "",
            "chembl_id": (record.get("ChEMBL ID") or "").strip(),
            "inchikey": (record.get("InChI key") or "").strip(),
            "cansar_id": (record.get("canSAR ID") or "").strip(),
            "reference_url": link,
            "url": (record.get("URL") or "").strip(),
            "published_on": (record.get("Published on") or "").strip(),
            "retrieved_on": retrieved,
            "source": SOURCE,
        }
        if not ids:
            # The 264 unsuitable compounds carry no target at all, so they cannot be shown per
            # protein. They are kept for a future compound lookup and marked unsuitable.
            rows.append(dict(base, gene="", accession="", target_name="", target_class="",
                             target_subclass=""))
            notes["rows with no target"] += 1
            continue
        for index, accession in enumerate(ids):
            at = lambda lst: lst[index] if aligned and index < len(lst) else ", ".join(dict.fromkeys(lst))
            rows.append(dict(base, gene=gene_of.get(accession, ""), accession=accession,
                             target_name=at(names), target_class=at(classes),
                             target_subclass=at(subclasses)))
    return rows, notes


def known_scopes():
    """What the app already has campaign data for, so the report can say how much of this lands on
    a protein a user can actually look up. usage_stats.csv has no gene column: a per-protein row is
    scope_type `gene` with the symbol -- or sometimes an accession -- in scope_id."""
    path = os.path.join(ROOT, "data", "usage_stats.csv")
    if not os.path.exists(path):
        return set()
    scopes = set()
    with open(path, newline="", encoding="utf-8-sig") as handle:
        for record in csv.DictReader(handle):
            if (record.get("scope_type") or "").strip() == "gene":
                value = (record.get("scope_id") or "").strip().upper()
                if value:
                    scopes.add(value)
    return scopes


def report(rows, notes):
    print("Rows written: %d (one per probe-target pair)" % len(rows))
    probes = {r["probe_id"] for r in rows}
    targeted = [r for r in rows if r["accession"]]
    print("Distinct compounds: %d | with a target: %d | suitable: %d | unsuitable: %d"
          % (len(probes), len({r["probe_id"] for r in targeted}),
             len({r["probe_id"] for r in rows if not r["unsuitable"]}),
             len({r["probe_id"] for r in rows if r["unsuitable"]})))
    genes = {r["gene"] for r in targeted if r["gene"]}
    have = known_scopes()
    if have:
        # A pair is reachable if the app knows it by symbol or by accession.
        reachable = {r["probe_id"] for r in targeted
                     if r["gene"].upper() in have or r["accession"].upper() in have}
        print("Genes resolved: %d | targets the app already has campaign data for: %d"
              % (len(genes), len({r["gene"] or r["accession"] for r in targeted
                                  if r["gene"].upper() in have or r["accession"].upper() in have})))
        print("Compounds that would reach a protein a user can look up: %d" % len(reachable))
    else:
        print("Genes resolved: %d" % len(genes))
    rated = [r for r in targeted if r["rating_cell"]]
    print("Pairs rated in cells: %d | unrated: %d | rated 3.5 or better: %d"
          % (len(rated), len(targeted) - len(rated),
             sum(1 for r in rated if float(r["rating_cell"]) >= 3.5)))
    print("Pairs naming a control compound: %d" % sum(1 for r in targeted if r["control_compound"]))
    by_effect = collections.Counter(r["effect"] or "(no direction)" for r in rows)
    print("Effect: " + " | ".join("%s %d" % kv for kv in by_effect.most_common()))
    if notes:
        print("Notes:")
        for key, value in sorted(notes.items()):
            print("  %-44s %s" % (key, value))


def main():
    parser = argparse.ArgumentParser(description="Convert the Chemical Probes Portal export into data/probes.csv.")
    parser.add_argument("--source", default="", help="path to the export (default: the newest in data/public/chemical_probes_portal)")
    parser.add_argument("--out", default=OUT)
    parser.add_argument("--report-only", action="store_true", help="say what would be written, write nothing")
    parser.add_argument("--drop-unsuitable", action="store_true", help="leave out the 264 compounds flagged unsuitable")
    args = parser.parse_args()

    path = args.source or newest_export(EXPORT_DIR)
    if not path or not os.path.exists(path):
        print("No Chemical Probes Portal export found in %s." % os.path.relpath(EXPORT_DIR, ROOT))
        print("Download it from www.chemicalprobes.org (browse probes -> Download, include historical")
        print("compounds for the full set) and save it there. data/public/ is gitignored, so each")
        print("machine needs its own copy. %s was left untouched." % os.path.relpath(args.out, ROOT))
        return 0

    print("Source: %s (retrieved %s)" % (os.path.relpath(path, ROOT), retrieved_from(path)))
    rows, notes = convert(path, keep_unsuitable=not args.drop_unsuitable)
    if not rows:
        print("The export held no probe rows; %s was left untouched." % os.path.relpath(args.out, ROOT))
        return 1
    report(rows, notes)
    if args.report_only:
        print("\n--report-only: nothing written.")
        return 0
    rows.sort(key=lambda r: (r["gene"] or "zzz", r["probe_name"].lower(), r["accession"]))
    with open(args.out, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    print("\nWrote %s" % os.path.relpath(args.out, ROOT))
    return 0


if __name__ == "__main__":
    sys.exit(main())
