#!/usr/bin/env python3
"""Check the data/ tables and build docs/assay_db.json for the website.

Run from the repo folder:
    python tools/build_db.py                 # check + build docs/assay_db.json
    python tools/build_db.py --include-examples   # also load examples/usage_stats.example.csv (demo only)
Standard library only. Problems are listed as ERROR (build stops) or WARNING (build continues).
"""
import argparse, csv, json, os, re, sys
from datetime import date

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
# The paper crawl's own logs. Read for provenance only -- see mined_papers().
CRAWL = os.path.join(ROOT, "crawl")
# A crawl record at this confidence is left out of every count in the pipeline (PAPER_INTEGRATION.md),
# so it is left out here too.
PAPER_MIN_CONFIDENCE = {"high", "medium"}
PAPER_TITLE_MAX = 200
# data/probes.csv, written by scripts/probes_from_portal.py from the Chemical Probes Portal export.
# Optional: a clone without it builds and the page simply shows no probes.
PROBES = os.path.join(DATA, "probes.csv")
# The effect directions the Portal's mechanisms map onto, which are the ones the page already offers.
# Blank is allowed: Modulator and Other name a mechanism without a direction.
PROBE_EFFECTS = {"", "inhibition", "activation", "degradation"}
# The Portal's `Potency assay` fields are free prose, up to 992 characters, and 701 pairs run past 80.
# Publishing them whole would add more text than the rest of the section; the link has the full text.
PROBE_TEXT_MAX = 180
PROBE_RATING_MAX = 4.0
# data/label_paths.csv, written by tools/label_paths.py: how the campaign labels behind the
# occurrence numbers were produced, counted per route. Optional for the same reason
# screening_stats.csv is -- it is measured from build_cache/m2_data, which is not committed, so a
# clone cannot regenerate it. When it is absent the page simply does not explain the routes.
LABEL_PATHS = os.path.join(DATA, "label_paths.csv")
# data/class_readouts.csv, written by tools/class_readouts.py: per function class and technology, how
# many campaigns used a method. Optional for the same reason as the two above -- it is measured from
# build_cache/summary, which is not committed. When it is absent the page shows no gap line.
CLASS_READOUTS = os.path.join(DATA, "class_readouts.csv")
# The routes each axis can take. This mirrors PATHS in tools/label_paths.py, declared again rather
# than imported because this file deliberately imports nothing from the pipeline (see the
# method_versions comment in main()). tests/test_label_paths.py pins the two lists together, so a
# route added to the writer and not here is caught by the suite rather than published as a silent
# omission.
LABEL_PATH_ROUTES = {"function": ["rule", "semantic", "implied by domain", "implied by EC number"],
                     "technology": ["rule", "semantic", "abstract"]}
# The routes that do not read the assay's own description. Published under their own total, because
# "a campaign whose function the app could identify" means something weaker when the label came
# from the protein's annotation than when it came from the assay text, and the page says so.
LABEL_PATHS_INFERRED = {"implied by domain", "implied by EC number"}
CATEGORIES ={"biochemical_hts", "cell_functional", "biophysical_binding", "orthogonal_confirmation", "mechanistic_counterscreen"}
ROLES = {"primary", "confirmation", "counterscreen"}
LEVELS = {"very_low", "low", "moderate", "high", "very_high"}
STAGES = {"primary_screen", "confirmation", "counterscreen", "any"}
# inhibition_labeled / activation_with_unspecified: the same directions with unspecified campaigns left out / added
USAGE_EFFECTS = {"any", "inhibition", "activation", "inhibition_labeled", "activation_with_unspecified"}
USAGE_COLUMNS = ["entry_id", "scope_type", "scope_id", "stage", "effect", "readout", "plate", "total", "classifiable",
                 "using", "lit_total", "lit_using", "score", "level", "low_confidence", "source"]
USAGE_SOURCE_COLUMNS = ["name", "query", "retrieved_on", "method_version", "notes"]
# The usage table is sharded one file per scope instead of being carried in assay_db.json: a visitor
# looks up one protein and reads its own rows plus those of the one to three function classes it
# matched, so shipping all 113,054 rows meant downloading, parsing and expanding about a thousand
# times more than any page view uses. Folder names under docs/usage/, keyed by scope_type.
USAGE_SHARD_DIRS = {"gene": "gene", "function_class": "class"}
# Scope ids become file names. Everything in the data is plain, but a new id with a slash, a colon or
# a leading dot must not be able to write outside the folder, so anything else is refused.
SAFE_SCOPE_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,63}\Z")
# What may be published as a link. docs/index.html escapes every href it writes, and esc() is applied
# at every one, but escaping a `javascript:` URL produces a working `javascript:` link: esc() stops
# the attribute being broken out of, not the scheme being honoured. So the scheme is settled here
# instead, which is where third-party input stops being trusted -- data/probes.csv is generated
# wholesale by scripts/probes_from_portal.py from the Chemical Probes Portal export and is not
# reviewed row by row.
# Relative and protocol-relative links are refused along with everything else. Every URL in the data
# points at another site, so a relative one is a mistake, and `//evil.test/x` would silently inherit
# the page's own scheme. Checked across every URL-bearing column in data/ and crawl/ before this went
# in: no value anywhere uses another scheme, so no mailto: or relative link is being turned away. If
# one is ever wanted, it needs a decision here, not a quiet exception.
# The \S+ also rejects a URL containing a space, which is how the 28 broken Portal references were
# found -- those have the right scheme and are still not links anyone can follow.
# Case-insensitive because a scheme is (RFC 3986) and a browser honours HTTPS://, so refusing one
# would be refusing a working link. Nothing in the data spells a scheme that way today; this matches
# what one_reference() in scripts/probes_from_portal.py already does. It widens nothing dangerous:
# JAVASCRIPT: does not begin with http or https however it is spelled.
WEB_URL = re.compile(r"https?://\S+\Z", re.I)
ASSAY_EFFECTS = {"", "both", "inhibition", "activation"}
SCOPES = {"cell-free", "cell-based"}
# Curated from the NIH Assay Guidance Manual (review chunk 07); the website holds the wording for each code.
QC_METRICS = {"", "hts", "hcs", "potency"}
INTERFERENCE = {"luciferase", "fluorescence", "absorbance", "proximity", "aggregation", "thiol_redox", "cytotoxicity",
                "imaging", "label_free"}
MAX_JSON_MB = 15          # docs/assay_db.json above this size gets a warning
# The labeller's vocabulary. Its technology terms are the readout labels usage_stats.csv can carry.
TERM_TABLE = os.path.join(ROOT, "scripts", "term_table.csv")
# Regex syntax Python accepts but browsers do not. readout_labels.csv patterns run in the page as
# new RegExp(pattern, "i"), so one of these would compile here and silently fail there.
PY_ONLY_REGEX = [(r"\(\?P", "(?P...) named groups (write (?<name>...))"),
                 (r"\(\?#", "(?#...) comments"),
                 (r"\(\?[aiLmsux]+[):]", "inline flags such as (?i) (the page already ignores case)"),
                 (r"\(\?>", "atomic groups (?>...)"),
                 (r"[*+?}][+]", "possessive quantifiers such as *+"),
                 (r"\\[AZ]", r"\A or \Z (use ^ and $)")]
ERRORS, WARNINGS = [], []


def err(msg): ERRORS.append(msg)
def warn(msg): WARNINGS.append(msg)


def check_url(value, where, what, how=err):
    """Check one value that would be published as a link. True if it is safe to publish.

    Blank is safe: most of these columns are optional and an empty one is published as null, which
    the page renders as no link at all rather than an empty one.

    `how` is err for the hand-curated tables -- assays.csv, kits.csv, citations.csv, config.json --
    because a bad URL there is a typo somebody should fix, and stopping the build is how it gets
    noticed. It is warn for the generated and crawled inputs, which nobody reviews row by row: those
    follow the rule the rest of this file follows and report what they cannot use rather than
    publishing it, so one odd row does not block a rebuild of everything else.
    """
    value = (value or "").strip()
    if not value or WEB_URL.match(value):
        return True
    how("%s: %s '%s' is not an http:// or https:// URL, so it is not published as a link"
        % (where, what, value[:120]))
    return False


def check_readout_labels(rows, usage_counts, term_tech):
    """Check data/readout_labels.csv against the data and the vocabulary.

    The page shows a readout's campaign share next to an assay's curated readouts by finding which
    labels the curated text names: each row here is a label and the words (a regex) that name it.
    Three things must agree, and before this table existed nothing made them:
      usage_counts  {label: n rows} -- readout labels usage_stats.csv actually carries
      term_tech     set of technology terms in scripts/term_table.csv, or None if it is absent
      rows          this table
    A label in the data with no row here cannot be matched at all: ERROR. A term in the vocabulary
    with no row here is harmless until the relabel puts it in the data, so it is a WARNING that
    says what to add before then.
    Returns (errors, warnings, [[label, pattern], ...] in file order)."""
    errors, warnings, out, seen = [], [], [], set()
    for i, r in enumerate(rows, start=2):
        label, pat = (r.get("label") or "").strip(), (r.get("pattern") or "").strip()
        where = "readout_labels.csv line %d" % i
        if not label:
            errors.append("%s: no label" % where); continue
        where = "readout_labels.csv '%s'" % label
        if label in seen:
            errors.append("%s: duplicate label" % where); continue
        seen.add(label)
        if not pat:
            errors.append("%s: no pattern, so no curated readout can ever match it" % where); continue
        try:
            re.compile(pat, re.I)
        except re.error as e:
            errors.append("%s: pattern does not compile (%s)" % (where, e)); continue
        bad = [why for rx, why in PY_ONLY_REGEX if re.search(rx, pat)]
        if bad:
            errors.append("%s: pattern uses %s, which works here but not in the browser"
                          % (where, "; ".join(bad))); continue
        out.append([label, pat])
    for label in sorted(set(usage_counts) - seen):
        errors.append("usage_stats.csv carries readout label '%s' (%d rows) but data/readout_labels.csv "
                      "has no row for it, so the website cannot match it to any assay's curated readouts. "
                      "Add: %s,<regex for the words assays.csv uses for it>,"
                      % (label, usage_counts[label], label))
    if term_tech is not None:
        for t in sorted(term_tech - seen):
            if t not in usage_counts:      # already an ERROR above when it is in the data
                warnings.append("scripts/term_table.csv has technology term '%s' but data/readout_labels.csv "
                                "has no row for it. Add one before the m2 relabel, or this build will fail "
                                "once the usage data carries that label." % t)
        for t in sorted(seen - term_tech):
            warnings.append("readout_labels.csv '%s' is not a technology term in scripts/term_table.csv, "
                            "so no campaign can carry it (renamed or removed there?)" % t)
    return errors, warnings, out


def cell(value):
    """One CSV cell, with line endings normalised to \\n.

    A quoted CSV field may span lines, and some do: three paper titles in citations.csv arrived from
    the citation fetch with newlines inside them. Git stores those as LF and hands a Windows
    checkout CRLF, so the same tables built on Windows and on Linux produced a different
    docs/assay_db.json - the published file depended on who built it. Normalising here keeps the
    build reproducible across machines, which is what CI compares.
    """
    return (value or "").replace("\r\n", "\n").replace("\r", "\n").strip()


def read(name, path=None):
    path = path or os.path.join(DATA, name)
    with open(path, newline="", encoding="utf-8-sig") as f:
        return [{k: cell(v) for k, v in r.items() if k} for r in csv.DictReader(f)]


def lst(cell):
    return [x.strip() for x in re.split(r"[;|]", cell or "") if x.strip()]


def num(cell, where):
    if cell == "":
        return None
    try:
        return int(float(cell))
    except ValueError:
        err("%s: '%s' is not a number" % (where, cell))
        return None


def level_for(score, levels):
    for key, floor in levels:
        if score >= floor:
            return key
    return levels[-1][0]


def priority(text):
    nums = [int(x) for x in re.findall(r"P\s*(\d)", text or "")]
    return {"best": min(nums) if nums else None, "text": text}


def mined_papers(entry_ids):
    """Per gene, the open-access papers the literature crawl read an assay record out of.

    This is provenance, not curation. Each row is a paper and a link to it, with the playbook
    entries whose function the paper's assays matched. Nothing here changes a recommendation, a
    rating, a usage share or a count: curated claims still arrive only through a review chunk the
    owner applies, and the page says as much where it shows these.

    Both inputs are crawl logs, which `scripts/paper_crawl.py log` rebuilds. The link comes from
    paper_links.csv rather than being rebuilt from the PMCID, so there is exactly one place that
    decides what a paper's URL is. A PMCID missing from that file is reported and dropped, because
    a paper we cannot link is of no use on the page.
    """
    ev_path = os.path.join(CRAWL, "evidence.csv")
    link_path = os.path.join(CRAWL, "paper_links.csv")
    if not os.path.exists(ev_path) or not os.path.exists(link_path):
        # A clone without the crawl logs still builds; the page simply shows no papers.
        return {}
    links = {r["pmcid"]: r for r in read("paper_links.csv", link_path) if r["pmcid"]}
    for pm, r in sorted(links.items()):
        if not (r.get("url") or "").strip():
            warn("crawl/paper_links.csv %s: no url" % pm)
        else:
            check_url(r["url"], "crawl/paper_links.csv %s" % pm, "url", warn)
    by_gene, unlinked, unknown = {}, set(), {}
    for r in read("evidence.csv", ev_path):
        gene, pm = (r.get("gene") or "").strip().upper(), (r.get("pmcid") or "").strip()
        if not gene or not pm or r.get("confidence") not in PAPER_MIN_CONFIDENCE:
            continue
        link = links.get(pm)
        if not link or not WEB_URL.match((link.get("url") or "").strip()):
            # Already reported against paper_links.csv above; here it only decides what is published.
            unlinked.add(pm)
            continue
        row = by_gene.setdefault(gene, {}).setdefault(pm, {
            "pmcid": pm, "url": link["url"], "doi": link.get("doi") or None,
            "title": (link.get("title") or "")[:PAPER_TITLE_MAX] or None,
            "journal": link.get("journal") or None, "year": link.get("year") or None,
            "records": 0, "entries": []})
        row["records"] += 1
        for e in lst(r.get("entries")):
            if e not in entry_ids:
                unknown.setdefault(e, set()).add(pm)
            elif e not in row["entries"]:
                row["entries"].append(e)
    if unlinked:
        warn("crawl/evidence.csv: %d paper(s) are not in crawl/paper_links.csv, so they are left "
             "out of the site: %s. Run `python scripts/paper_crawl.py log`."
             % (len(unlinked), ", ".join(sorted(unlinked)[:6])))
    for e, pms in sorted(unknown.items()):
        warn("crawl/evidence.csv: entry '%s' is not in assays.csv, so it is not shown against the "
             "%d paper(s) that matched it (%s)" % (e, len(pms), ", ".join(sorted(pms)[:3])))
    out = {}
    for gene, papers in by_gene.items():
        # Newest first: the most recent methods are the ones worth reading.
        out[gene] = sorted((dict(p, entries=sorted(p["entries"])) for p in papers.values()),
                           key=lambda p: (-int(p["year"] or 0), p["pmcid"]))
    return out


def screening_block(rows, entry_ids):
    """Per entry, the measured HTS-suitability level and the evidence behind it.

    One row per entry, keyed by entry_id so the page can look it up without a scan. Until
    2026-12-02 this meter was `assays.csv`'s `screening_suitability`, a five-level curator guess
    with no rubric written down anywhere. It is now a count of public assay records that ran the
    entry's readouts as a primary screen; scripts/screening_from_pubchem.py explains the method and
    the two designs that were measured and rejected before it.

    An entry with no row is not a zero: the page says there is not enough screening data, the same
    way it does for a protein with no campaigns. The curator column stays in assays.csv (the build
    still requires it to be a valid level) but no longer reaches the page.
    """
    out, seen = {}, set()
    for r in rows:
        e = (r.get("entry_id") or "").strip()
        where = "screening_stats.csv %s" % (e or "(blank entry_id)")
        if not e:
            err("%s: no entry_id" % where)
            continue
        if e in seen:
            err("%s: two rows for the same entry" % where)
            continue
        seen.add(e)
        if e not in entry_ids:
            err("%s: no such entry in assays.csv" % where)
            continue
        if r.get("level") not in LEVELS:
            err("%s: level must be one of %s, got '%s'" % (where, sorted(LEVELS), r.get("level")))
            continue
        nums = {}
        for col in ("n_records", "n_screening", "n_primary", "n_uhts", "n_plate_1536",
                    "n_readouts"):
            try:
                nums[col] = int(r[col])
            except (KeyError, TypeError, ValueError):
                err("%s: %s must be a whole number, got '%s'" % (where, col, r.get(col)))
                nums = None
                break
        if nums is None:
            continue
        if nums["n_screening"] > nums["n_records"]:
            err("%s: n_screening %d is more than n_records %d"
                % (where, nums["n_screening"], nums["n_records"]))
            continue
        out[e] = {"level": r["level"], "basis_readout": r.get("basis_readout") or None,
                  "readout_labels": lst(r.get("readout_labels", "")), **nums}
    missing = sorted(entry_ids - seen)
    if missing:
        # Expected, and not a warning, because there is nothing to fix in the data: an entry gets
        # no row when its readouts name no technology the label table can match, or when every
        # readout it names has too few public assay records to measure. Re-running the script will
        # not change that. The page says "not enough screening data" on those cards.
        print("Note: %d of %d entry/entries have no measured HTS suitability, so their cards say "
              "so: %s. Either their readouts match no label in data/readout_labels.csv, or every "
              "label they match has fewer records than config.screening.min_records."
              % (len(missing), len(entry_ids), ", ".join(missing)))
    return out


def label_paths_block(method_versions, retrieved_on):
    """How the campaign labels behind every occurrence number were produced, from data/label_paths.csv.

    The page states shares of "campaigns whose function the app could identify". Four routes can
    identify one, and two of them never read the assay: `implied by domain` and `implied by EC
    number` fire when no synonym matched the text and take the label from what UniProt says the
    protein is. That is inference, and a reader weighing a percentage is entitled to know how much
    of the denominator rests on it. Nothing in the published file said so until this block: the
    route is recorded per record in build_cache/m2_data, and the aggregation into
    data/usage_stats.csv counts campaigns and drops it.

    The stamp is checked, not trusted. A row's method_version must match what the usage rows carry,
    or the file is describing labels other than the ones being published -- which is what happens
    when somebody relabels and does not re-run tools/label_paths.py. That is an error rather than a
    warning: provenance for the wrong labels is worse than no provenance, because it reads as fact.

    retrieved_on is checked the same way and catches the case method_version cannot: a re-aggregation
    that keeps the rules version and changes the campaigns underneath. The version says which rules
    ran, the date says which run.
    """
    if not os.path.exists(LABEL_PATHS):
        return None
    rows = read("label_paths.csv")
    if not rows:
        err("label_paths.csv has no rows; run python tools/label_paths.py or delete the file")
        return None
    axes, totals, dates, versions = {}, set(), set(), set()
    seen = set()
    faults = len(ERRORS)        # this table's own errors, not the ones the other tables raised
    for r in rows:
        axis, path = (r.get("axis") or "").strip(), (r.get("path") or "").strip()
        where = "label_paths.csv %s/%s" % (axis or "(blank axis)", path or "(blank path)")
        if axis not in LABEL_PATH_ROUTES:
            err("%s: axis must be one of %s" % (where, sorted(LABEL_PATH_ROUTES)))
            continue
        if path not in LABEL_PATH_ROUTES[axis]:
            err("%s: not a route %s labels can take; the routes are %s"
                % (where, axis, LABEL_PATH_ROUTES[axis]))
            continue
        if (axis, path) in seen:
            err("%s: two rows for the same route" % where)
            continue
        seen.add((axis, path))
        got = {}
        for col in ("n_campaigns", "n_campaigns_only", "n_labels", "n_campaigns_labeled",
                    "n_campaigns_inferred_only", "n_campaigns_total"):
            value = num(r.get(col, ""), where)
            if value is None or value < 0:
                err("%s: %s must be a whole number that is not negative, got '%s'"
                    % (where, col, r.get(col)))
                got = None
                break
            got[col] = value
        if got is None:
            continue
        # Each count is a subset of the next one out: a campaign whose labels all came this way is
        # one that had a label from this route, which is one that carried a label at all, which is
        # one of the campaigns. A file that breaks that is miscounted, and publishing it would put
        # a share above 100% on the page.
        order = [("n_campaigns_only", "n_campaigns"), ("n_campaigns", "n_campaigns_labeled"),
                 ("n_campaigns_inferred_only", "n_campaigns_labeled"),
                 ("n_campaigns_labeled", "n_campaigns_total")]
        if any(got[a] > got[b] for a, b in order):
            err("%s: the counts do not nest (%s)" % (where, ", ".join(
                "%s %d" % (c, got[c]) for c in ("n_campaigns_only", "n_campaigns",
                                                "n_campaigns_inferred_only", "n_campaigns_labeled",
                                                "n_campaigns_total"))))
            continue
        if not (r.get("retrieved_on") or "").strip():
            err("%s: no retrieved_on" % where)
        dates.add((r.get("retrieved_on") or "").strip())
        versions.update(v for v in re.split(r"\|", r.get("method_version") or "") if v.strip())
        totals.add(got["n_campaigns_total"])
        axis_block = axes.setdefault(axis, {"labeled": got["n_campaigns_labeled"],
                                            "inferred_only": got["n_campaigns_inferred_only"],
                                            "routes": []})
        for key, col in (("labeled", "n_campaigns_labeled"),
                         ("inferred_only", "n_campaigns_inferred_only")):
            if axis_block[key] != got[col]:
                err("%s: %s disagrees with the other %s rows (%d and %d)"
                    % (where, col, axis, axis_block[key], got[col]))
        axis_block["routes"].append({"path": path, "campaigns": got["n_campaigns"],
                                     "only": got["n_campaigns_only"], "labels": got["n_labels"]})
    missing = sorted((a, p) for a in LABEL_PATH_ROUTES for p in LABEL_PATH_ROUTES[a]
                     if (a, p) not in seen)
    if missing:
        err("label_paths.csv does not count every route: %s is/are missing. Run python "
            "tools/label_paths.py, which always writes them all, zeros included."
            % ", ".join("%s/%s" % m for m in missing))
    if len(totals) > 1:
        err("label_paths.csv disagrees with itself about how many campaigns there are: %s"
            % ", ".join(str(t) for t in sorted(totals)))
    for what, got, want in (("labels stamped", versions, set(method_versions)),
                            ("campaigns retrieved", {d for d in dates if d}, set(retrieved_on))):
        if got and sorted(got) != sorted(want):
            err("label_paths.csv was measured from %s %s, but the usage rows carry %s. It "
                "describes other labels than the ones being published: re-run python "
                "tools/label_paths.py after the relabel."
                % (what, ", ".join(sorted(got)) or "nothing", ", ".join(sorted(want)) or "nothing"))
    if len(ERRORS) > faults:
        return None             # the build stops on those; do not publish a block built from them
    for axis in axes:
        axes[axis]["routes"].sort(key=lambda r: LABEL_PATH_ROUTES[axis].index(r["path"]))
        # inferred_only is counted by the writer, not added up from the routes here, because a
        # campaign labeled by both inferred routes at once belongs in it and appears in neither
        # route's `only`. Adding them up is still the floor it cannot fall below, so the two
        # disagreeing means one of them is wrong.
        floor = sum(r["only"] for r in axes[axis]["routes"] if r["path"] in LABEL_PATHS_INFERRED)
        if axes[axis]["inferred_only"] < floor:
            err("label_paths.csv %s: n_campaigns_inferred_only is %d, under the %d campaigns the "
                "routes themselves account for. Re-run python tools/label_paths.py."
                % (axis, axes[axis]["inferred_only"], floor))
    return {"method_versions": sorted(versions), "retrieved_on": sorted(dates)[0] if dates else None,
            "campaigns": sorted(totals)[0] if totals else None, "axes": axes}


def class_readouts_block(class_ids, label_names, method_versions, retrieved_on):
    """Methods campaigns used that the playbook may not describe, from data/class_readouts.csv.

    The file holds counts and no verdict: for one function class and one technology, how many
    campaigns used it, and how many of those named no other method. Whether the playbook covers it is
    decided in the page, by matching data/readout_labels.csv patterns against the readouts of the
    entries actually on screen for the protein the reader looked up. That is deliberate. Coverage
    depends on the reader -- a protein in two classes is shown both classes' entries -- and a stored
    verdict would go stale the moment a readout is added to assays.csv, in a file a clone cannot
    re-measure. Counts do not go stale that way.

    Which is why the technology must have a readout_labels.csv row: without a pattern the page cannot
    test coverage, so the row could only ever be published as a gap on no evidence. tools/class_readouts.py
    leaves those out; this refuses them, because the two tables can be edited apart.

    The stamp is checked the same way label_paths.csv's is, and for the same reason: a relabel that
    nobody re-measured would otherwise ship counts describing labels other than the ones published.
    """
    if not os.path.exists(CLASS_READOUTS):
        return None
    rows = read("class_readouts.csv")
    if not rows:
        err("class_readouts.csv has no rows; run python tools/class_readouts.py or delete the file")
        return None
    faults = len(ERRORS)
    out, seen, dates, versions = {}, set(), set(), set()
    for r in rows:
        cls, tech = (r.get("class_id") or "").strip(), (r.get("technology") or "").strip()
        where = "class_readouts.csv %s/%s" % (cls or "(blank class_id)", tech or "(blank technology)")
        if cls not in class_ids:
            err("%s: not a class in data/function_classes.csv" % where)
            continue
        if tech not in label_names:
            err("%s: no data/readout_labels.csv row for this technology, so the page cannot tell "
                "whether an assay already names it. Add a pattern for it, or re-run python "
                "tools/class_readouts.py, which leaves such technologies out." % where)
            continue
        if (cls, tech) in seen:
            err("%s: two rows for the same class and technology" % where)
            continue
        seen.add((cls, tech))
        got = {}
        for col in ("n_campaigns", "n_campaigns_sole_label", "n_proteins", "n_campaigns_in_class"):
            value = num(r.get(col, ""), where)
            if value is None or value < 0:
                err("%s: %s must be a whole number that is not negative, got '%s'"
                    % (where, col, r.get(col)))
                got = None
                break
            got[col] = value
        if got is None:
            continue
        # Each count is inside the next: campaigns that named this method alone are campaigns that
        # named it, which are campaigns of the class. A file that breaks that is miscounted, and the
        # page would show a gap bigger than the evidence behind it.
        for inner, outer in (("n_campaigns_sole_label", "n_campaigns"),
                             ("n_campaigns", "n_campaigns_in_class")):
            if got[inner] > got[outer]:
                err("%s: %s is %d, more than %s at %d"
                    % (where, inner, got[inner], outer, got[outer]))
                got = None
                break
        if got is None:
            continue
        if not got["n_proteins"] or not got["n_campaigns_sole_label"]:
            err("%s: a row with no proteins or no sole-label campaigns says nothing and would "
                "still be shown" % where)
            continue
        dates.add((r.get("retrieved_on") or "").strip())
        versions.update(v for v in re.split(r"\|", r.get("method_version") or "") if v.strip())
        out.setdefault(cls, []).append({"technology": tech, "campaigns": got["n_campaigns"],
                                        "sole": got["n_campaigns_sole_label"],
                                        "proteins": got["n_proteins"],
                                        "class_campaigns": got["n_campaigns_in_class"]})
    for what, got, want in (("labels stamped", versions, set(method_versions)),
                            ("campaigns retrieved", {d for d in dates if d}, set(retrieved_on))):
        if got and sorted(got) != sorted(want):
            err("class_readouts.csv was measured from %s %s, but the usage rows carry %s. It counts "
                "other labels than the ones being published: re-run python tools/class_readouts.py "
                "after the relabel."
                % (what, ", ".join(sorted(got)) or "nothing", ", ".join(sorted(want)) or "nothing"))
    if len(ERRORS) > faults:
        return None
    for cls in out:                        # most-used first: the page shows the first few
        out[cls].sort(key=lambda g: (-g["sole"], g["technology"]))
    return out


def tidy(text, limit=PROBE_TEXT_MAX):
    """Collapse the Portal's free text onto one line and cut it to a length a card can hold.
    35 potency_assay and 88 potency_assay_cells values contain a newline."""
    flat = re.sub(r"\s+", " ", (text or "").strip())
    return (flat[:limit].rstrip() + "…") if len(flat) > limit else flat


def probes():
    """Per gene, the expert-reviewed chemical probes the Chemical Probes Portal lists for it.

    This answers a question the playbook could not: every assay's `reagents` ends with a generic
    "control inhibitor", and this names a specific compound for the specific protein on screen.

    The ratings, mechanisms and potencies are the Portal's own expert assessments, not ours, and the
    page says so where it shows them. Nothing here changes an assay's rating, its usage shares or
    which assays are recommended; it sits beside them, like the crawl's papers.

    data/probes.csv is generated wholesale by scripts/probes_from_portal.py and is not reviewed row
    by row, so this trusts its shape but still reports anything it cannot use rather than publishing
    it. Rows with no gene -- the 264 compounds flagged unsuitable, which carry no target at all --
    cannot be shown per protein and are left out.
    """
    if not os.path.exists(PROBES):
        return {}
    by_gene, dropped, bad_refs = {}, 0, []
    for r in read("probes.csv", PROBES):
        # The page keys a protein as its gene symbol or, failing that, its accession
        # (`const key=(P.gene||acc).toUpperCase()`), so key probes the same way. 10 of the Portal's
        # 686 accessions have no cached UniProt entry to take a symbol from; keying those by
        # accession reaches them anyway instead of dropping them.
        gene = (r.get("gene") or "").strip().upper() or (r.get("accession") or "").strip().upper()
        if not gene:
            dropped += 1
            continue
        where = "probes.csv %s/%s" % (r.get("probe_id") or "?", gene)
        if not WEB_URL.match((r.get("url") or "").strip()):
            warn("%s: '%s' is not an http:// or https:// URL, so the compound could not be linked "
                 "and was left out" % (where, (r.get("url") or "")[:120]))
            continue
        effect = (r.get("effect") or "").strip().lower()
        if effect not in PROBE_EFFECTS:
            warn("%s: effect '%s' is not one of %s; shown under every direction instead"
                 % (where, effect, sorted(PROBE_EFFECTS - {""})))
            effect = ""
        ratings = {}
        for key in ("rating_cell", "rating_organism"):
            text = (r.get(key) or "").strip()
            if not text:
                ratings[key] = None
                continue
            try:
                value = float(text)
            except ValueError:
                warn("%s: %s '%s' is not a number; shown as unrated" % (where, key, text))
                ratings[key] = None
                continue
            if not 0 < value <= PROBE_RATING_MAX:
                warn("%s: %s is %g, outside the Portal's 0-%g scale; shown as unrated"
                     % (where, key, value, PROBE_RATING_MAX))
                ratings[key] = None
            else:
                ratings[key] = value
        # The Portal lists several references per compound; the page has room for one, so the first
        # is kept. Three of the 1,699 rows carry a URL with a `;jsessionid=...` tail, which lst()
        # splits off here as it does everywhere else -- the link still resolves without it.
        ref = (lst(r.get("reference_url", "")) or [None])[0]
        # Reported as one line after the loop, not 28 separate warnings: these are all the same two
        # faults in the Portal's own export, and a build that cries 28 times trains people to skip
        # the warnings that matter.
        if ref and not WEB_URL.match(ref):
            bad_refs.append("%s/%s" % (r.get("probe_id") or "?", gene))
            ref = None
        by_gene.setdefault(gene, []).append({
            "id": r.get("probe_id") or None, "name": r.get("probe_name") or None, "url": r["url"],
            "target": r.get("target_name") or None, "mechanism": r.get("mechanism") or None,
            "effect": effect or None,
            "rating_cell": ratings["rating_cell"], "rating_organism": ratings["rating_organism"],
            "n_ratings": num(r.get("n_ratings") or "", where),
            "potency": tidy(r.get("potency"), 80) or None,
            "potency_assay": tidy(r.get("potency_assay")) or None,
            "potency_cells": tidy(r.get("potency_cells"), 80) or None,
            "potency_measure": r.get("potency_measure") or None,
            # Normally the structurally matched inactive analogue, which is what a counterscreen
            # wants. 258 of 584 are a bare canSAR id rather than a name, so the page shows it as an
            # identifier when it looks like one.
            "control": r.get("control_compound") or None,
            "pains": r.get("pains") == "yes" or None,
            "toxicophore": r.get("toxicophore") == "yes" or None,
            "chembl_id": r.get("chembl_id") or None,
            "reference_url": ref,
        })
    if dropped:
        # Expected: the Portal's 264 unsuitable compounds carry no target at all. Stated so the
        # number is never a surprise, but not a warning, because there is nothing to fix.
        print("Note: %d probe row(s) name no target, so they cannot be shown per protein. These are "
              "the Portal's compounds flagged unsuitable, which carry no target." % dropped)
    if bad_refs:
        warn("probes.csv: %d reference_url value(s) are not usable links, so those compounds are "
             "published without a reference: %s. The Portal writes prose where a PMID goes "
             "('.../Peer Reviewed at SGC') or leaves a space after the slash ('https://dx.doi.org/ "
             "10.1039/...'). Fixing them belongs in scripts/probes_from_portal.py, not here."
             % (len(bad_refs), ", ".join(bad_refs[:4])))
    out = {}
    for gene, found in by_gene.items():
        # The gene becomes a file name under docs/probes/, so it gets the same gate the usage and
        # condition scope ids get. A target name the Portal spells oddly is dropped from the
        # per-protein view rather than allowed to name a path.
        if not SAFE_SCOPE_ID.match(gene or ""):
            err("probes.csv: target %r cannot be used as a file name "
                "(it becomes docs/probes/<gene>.json)" % gene)
            continue
        # Best rated in cells first, because that is the rating that bears on using the compound in
        # an assay; unrated last rather than treated as zero. Name breaks ties so the order is stable.
        out[gene] = sorted(found, key=lambda p: (-(p["rating_cell"] or -1),
                                                 -(p["rating_organism"] or -1),
                                                 (p["name"] or "").lower()))
    return out


def usage_scopes(stats):
    """The index of usage shards the page reads, derived from the rows without touching the disk.

    It has to be built before the error gate, because it goes into assay_db.json; the files
    themselves are written afterwards by write_usage_shards() so a failed build leaves nothing
    behind. The page uses the lists to decide whether a shard exists at all: most human proteins
    have no campaign data, and asking for a file that is not there would mean a 404 per lookup.
    """
    t, i = USAGE_COLUMNS.index("scope_type"), USAGE_COLUMNS.index("scope_id")
    found = {kind: set() for kind in USAGE_SHARD_DIRS}
    for row in stats:
        if row[t] in found:
            found[row[t]].add(row[i])
    return {"dir": "usage", "folders": dict(USAGE_SHARD_DIRS),
            "scopes": {kind: sorted(ids) for kind, ids in found.items()},
            "rows": len(stats)}


def write_usage_shards(folder, stats, sources):
    """Write one file per scope under `folder`, each shaped exactly like the table that used to sit
    in assay_db.json, so the page expands a shard with the same code it already had.

    Source text (query strings, retrieval dates, notes) is long and repeats, so it stays in a lookup
    list; here that list is rebuilt per shard and holds only the entries that shard refers to.

    Returns (files written, bytes written, largest file).
    """
    t, i, s = (USAGE_COLUMNS.index(c) for c in ("scope_type", "scope_id", "source"))
    by = {}
    for row in stats:
        by.setdefault((row[t], row[i]), []).append(row)

    # Remove the previous build's files first: a scope that has left the data must not linger as a
    # file the page could still fetch. Only .json directly inside the folders this writes is touched.
    for sub in sorted(set(USAGE_SHARD_DIRS.values())):
        path = os.path.join(folder, sub)
        if os.path.isdir(path):
            for name in os.listdir(path):
                if name.endswith(".json"):
                    os.remove(os.path.join(path, name))
        else:
            os.makedirs(path, exist_ok=True)

    count = total = biggest = 0
    for (scope_type, scope_id), rows in sorted(by.items()):
        sub = USAGE_SHARD_DIRS[scope_type]
        own, seen, out = [], {}, []
        for row in rows:
            copy = list(row)
            if row[s] not in seen:
                seen[row[s]] = len(own)
                own.append(sources[row[s]])
            copy[s] = seen[row[s]]
            out.append(copy)
        path = os.path.join(folder, sub, scope_id + ".json")
        with open(path, "w", encoding="utf-8") as handle:
            json.dump({"columns": USAGE_COLUMNS, "rows": out,
                       "source_columns": USAGE_SOURCE_COLUMNS, "sources": own},
                      handle, ensure_ascii=False, separators=(",", ":"))
        size = os.path.getsize(path)
        count, total, biggest = count + 1, total + size, max(biggest, size)
    return count, total, biggest


# Conditions and probes were the two largest blocks of assay_db.json -- 850 KB and 727 KB of the
# 2,076 KB first fetch, 76% of it -- and neither is read until a protein has been looked up. The page
# asks for conditions by scope (gene, then the protein's function classes, exactly like usage) and
# for probes by gene. Measured before the change: GitHub Pages gzips, so the wire saving is 271 KB ->
# 115 KB rather than 2.08 MB -> 0.50 MB, but the JSON the device must parse before the page becomes
# interactive drops by the full 1.58 MB, which is what the protein box was waiting for.
COND_SHARD_DIRS = {"gene": "gene", "function_class": "class"}


def clear_shard_dir(folder, subs):
    """Delete the previous build's .json files, then make sure the folders exist.

    A scope that has left the data must not linger as a file the page could still fetch. Only .json
    directly inside the named folders is touched, so nothing else under docs/ is at risk.
    """
    for sub in sorted(set(subs)) or [""]:
        path = os.path.join(folder, sub) if sub else folder
        if os.path.isdir(path):
            for name in os.listdir(path):
                if name.endswith(".json"):
                    os.remove(os.path.join(path, name))
        else:
            os.makedirs(path, exist_ok=True)


def condition_scopes(conds):
    """The index of condition shards, built before the error gate like usage_scopes()."""
    found = {kind: set() for kind in COND_SHARD_DIRS}
    for u in conds:
        if u["scope"]["type"] in found:
            found[u["scope"]["type"]].add(u["scope"]["id"])
    return {"dir": "conditions", "folders": dict(COND_SHARD_DIRS),
            "scopes": {kind: sorted(ids) for kind, ids in found.items()},
            "rows": len(conds)}


def write_condition_shards(folder, conds):
    """One file per scope, holding the rows the page used to filter out of D.conds in the browser.

    The rows keep the shape they had inside assay_db.json, so condFor() reads them unchanged; only
    where they arrive from differs. Returns (files, bytes, largest).
    """
    by = {}
    for u in conds:
        by.setdefault((u["scope"]["type"], u["scope"]["id"]), []).append(u)
    clear_shard_dir(folder, COND_SHARD_DIRS.values())
    count = total = biggest = 0
    for (scope_type, scope_id), rows in sorted(by.items()):
        path = os.path.join(folder, COND_SHARD_DIRS[scope_type], scope_id + ".json")
        with open(path, "w", encoding="utf-8") as handle:
            json.dump({"rows": rows}, handle, ensure_ascii=False, separators=(",", ":"))
        size = os.path.getsize(path)
        count, total, biggest = count + 1, total + size, max(biggest, size)
    return count, total, biggest


def probe_scopes(probe_rows):
    """The index of probe shards: which genes have one, so the page never takes a 404."""
    return {"dir": "probes", "genes": sorted(probe_rows),
            "probes": len({p["id"] for ps in probe_rows.values() for p in ps})}


def write_probe_shards(folder, probe_rows):
    """One file per gene, holding exactly what D.probes[gene] used to hold."""
    clear_shard_dir(folder, [])
    count = total = biggest = 0
    for gene, rows in sorted(probe_rows.items()):
        path = os.path.join(folder, gene + ".json")
        with open(path, "w", encoding="utf-8") as handle:
            json.dump({"rows": rows}, handle, ensure_ascii=False, separators=(",", ":"))
        size = os.path.getsize(path)
        count, total, biggest = count + 1, total + size, max(biggest, size)
    return count, total, biggest


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--include-examples", action="store_true", help="demo build: add illustrative usage numbers")
    ap.add_argument("--out", default=os.path.join(ROOT, "docs", "assay_db.json"))
    ap.add_argument("--built-on", default=date.today().isoformat(), metavar="YYYY-MM-DD",
                    help="override the build date stamped into meta.built_on, so a rebuild can be "
                         "compared byte for byte with a file built on another day (used by CI to "
                         "check that the committed docs/assay_db.json still matches data/)")
    args = ap.parse_args()

    config = json.load(open(os.path.join(DATA, "config.json"), encoding="utf-8"))
    classes = read("function_classes.csv")
    assays = read("assays.csv")
    kits = read("kits.csv")
    cites = read("citations.csv")
    usage = read("usage_stats.csv")
    # HTS suitability, measured by scripts/screening_from_pubchem.py. Optional: a clone without the
    # build caches cannot regenerate it, and the page says "not enough screening data" per entry
    # rather than falling back to a rating nobody can check.
    screening = read("screening_stats.csv") if os.path.exists(
        os.path.join(DATA, "screening_stats.csv")) else []
    if args.include_examples:
        usage += read("", os.path.join(ROOT, "examples", "usage_stats.example.csv"))

    usage_labels = {}
    for u in usage:
        rd = (u.get("readout") or "").strip()
        if rd and not rd.startswith("plate:"):      # plate-format rows share the readout column
            usage_labels[rd] = usage_labels.get(rd, 0) + 1
    term_tech = None
    if os.path.exists(TERM_TABLE):
        term_tech = {r["term"] for r in read("", TERM_TABLE) if r.get("axis", "").lower() == "technology"}
    else:
        warn("scripts/term_table.csv not found, so readout labels are only checked against the usage data")
    e_rl, w_rl, readout_labels = check_readout_labels(read("readout_labels.csv"), usage_labels, term_tech)
    ERRORS.extend(e_rl); WARNINGS.extend(w_rl)

    cond_path = os.path.join(DATA, "condition_stats.csv")        # optional, written by build_database.py
    conds = []
    known_entries = {a["entry_id"] for a in assays}             # built once (was rebuilt for every condition row)
    if os.path.exists(cond_path):
        for u in read("condition_stats.csv"):
            if u["entry_id"] not in known_entries:
                continue
            # The scope id becomes a file name under docs/conditions/, the same way it already does
            # under docs/usage/, so it gets the same gate rather than being trusted because it came
            # from our own pipeline.
            if not SAFE_SCOPE_ID.match(u["scope_id"] or ""):
                err("condition_stats.csv %s: scope_id %r cannot be used as a file name "
                    "(it becomes docs/conditions/.../<id>.json)" % (u["entry_id"], u["scope_id"]))
                continue
            def fnum(x): return float(x) if x not in ("", None) else None
            conds.append({"entry_id": u["entry_id"], "scope": {"type": u["scope_type"], "id": u["scope_id"]},
                          "parameter": u["parameter"], "kind": u["kind"], "n_using": num(u["n_campaigns_using"], "condition_stats.csv"),
                          "n_stating": num(u["n_campaigns_stating"], "condition_stats.csv"),
                          "median": fnum(u["median"]), "p25": fnum(u["p25"]), "p75": fnum(u["p75"]), "min": fnum(u["min"]), "max": fnum(u["max"]),
                          "top": [[v.rsplit("|", 1)[0], float(v.rsplit("|", 1)[1])] for v in [x.strip() for x in u["top_values"].split(";")] if "|" in v]})

    class_ids = {c["class_id"] for c in classes}
    if len(class_ids) != len(classes):
        err("function_classes.csv: duplicate class_id")
    entry_ids = set()
    for a in assays:
        e = a["entry_id"]
        if not e: err("assays.csv: a row has no entry_id"); continue
        if e in entry_ids: err("assays.csv: duplicate entry_id %s" % e)
        entry_ids.add(e)
        for c in lst(a["classes"]):
            if c not in class_ids: err("assays.csv %s: unknown class '%s'" % (e, c))
        if a["assay_category"] not in CATEGORIES: err("assays.csv %s: bad assay_category '%s'" % (e, a["assay_category"]))
        if a["scope"] not in SCOPES: err("assays.csv %s: scope must be cell-free or cell-based, got '%s'" % (e, a["scope"]))
        if not (lst(a["role"].replace(" or ", ";")) and lst(a["role"].replace(" or ", ";"))[0].lower() in ROLES):
            err("assays.csv %s: bad role '%s'" % (e, a["role"]))
        for col in ("screening_suitability", "biological_relevance"):
            if a[col] not in LEVELS: err("assays.csv %s: %s must be one of %s, got '%s'" % (e, col, sorted(LEVELS), a[col]))
        # A source may be a DOI, a PMCID (the page links those to the Europe PMC full text, which is
        # the copy the paper crawl reads) or a plain URL. Anything else is probably a typo.
        # An error rather than a warning, because srcLink() in the page uses a source that is neither
        # a DOI nor a PMCID as the href verbatim -- a warning here would still publish it.
        for d in lst(a.get("sources_doi", "")):
            if not re.match(r"(10\.\d{4,9}/\S+|PMC\d+)\Z", d) and not WEB_URL.match(d):
                err("assays.csv %s: '%s' is not a DOI, a PMCID or an http(s) URL" % (e, d[:120]))
        check_url(a.get("learn_more_url"), "assays.csv %s" % e, "learn_more_url")
        if not a["status"]: warn("assays.csv %s: no review status" % e)
        if a.get("effect", "").lower() not in ASSAY_EFFECTS: err("assays.csv %s: effect must be blank, both, inhibition or activation, got '%s'" % (e, a["effect"]))
        if a.get("qc_metric", "") not in QC_METRICS: err("assays.csv %s: qc_metric must be blank or one of %s, got '%s'" % (e, sorted(QC_METRICS - {""}), a["qc_metric"]))
        for t in lst(a.get("interference", "")):
            if t not in INTERFERENCE: err("assays.csv %s: unknown interference code '%s' (allowed: %s)" % (e, t, ", ".join(sorted(INTERFERENCE))))
        if a.get("dmso_pct") and not re.match(r"^\d+(\.\d+)?(-\d+(\.\d+)?)?$", a["dmso_pct"]):
            err("assays.csv %s: dmso_pct must be a number or a range such as 1-2, got '%s'" % (e, a["dmso_pct"]))

    for k in kits:
        for e in lst(k["applies_to_entries"]):
            if e not in entry_ids: err("kits.csv %s: unknown entry '%s'" % (k["kit_id"], e))
        if not k["url"] and k["status"] != "unverified": warn("kits.csv %s: no url" % k["kit_id"])
        check_url(k["url"], "kits.csv %s" % k["kit_id"], "url")

    # citations.csv is published whole as the `citations` block, so its url column is published too,
    # even though the page links a source through srcLink(doi) rather than through this column today.
    for c in cites:
        check_url(c.get("url"), "citations.csv %s" % (c.get("doi") or "?"), "url")
    # data/config.json is published whole as the `config` block, and the attribution list is the one
    # part of it the page turns into links -- three per entry, in the probe section's credit line.
    for i, src in enumerate(config.get("attribution") or []):
        for key in ("url", "licence_url", "citation_url"):
            check_url(src.get(key), "config.json attribution[%d] (%s)" % (i, src.get("name") or "?"), key)

    cite_by_doi = {c["doi"].lower(): c for c in cites if c["doi"]}
    w = config["prevalence"]["weights"]
    levels = config["prevalence"]["levels"]
    min_n = config["prevalence"]["min_campaigns_for_confidence"]
    # Usage rows are written as a compact table (schema 0.2): one short list per row, and the long, repeated
    # source / query / notes text stored once in a lookup list. docs/index.html turns them back into objects.
    stats, sources, source_index = [], [], {}
    for u in usage:
        where = "usage_stats.csv %s" % (u["stat_id"] or "?")
        if u["entry_id"] not in entry_ids: err("%s: unknown entry '%s'" % (where, u["entry_id"])); continue
        if u["scope_type"] not in ("gene", "function_class"): err("%s: scope_type must be gene or function_class" % where)
        if u["scope_type"] == "function_class" and u["scope_id"] not in class_ids: err("%s: unknown class '%s'" % (where, u["scope_id"]))
        # The scope id becomes a file name under docs/usage/, so refuse anything that could write
        # outside that folder or collide. Every id in the data today is a plain gene symbol,
        # accession or class id.
        if not SAFE_SCOPE_ID.match(u["scope_id"] or ""):
            err("%s: scope_id %r cannot be used as a file name (it becomes docs/usage/.../<id>.json)"
                % (where, u["scope_id"]))
        if u["stage"] not in STAGES: err("%s: stage must be one of %s" % (where, sorted(STAGES)))
        if (u.get("effect") or "any") not in USAGE_EFFECTS: err("%s: effect must be one of %s" % (where, sorted(USAGE_EFFECTS)))
        nt, nc, nu = (num(u[c], where) for c in ("n_campaigns_total", "n_campaigns_classifiable", "n_campaigns_using"))
        lt, lu = num(u["n_literature_total"], where), num(u["n_literature_using"], where)
        if nc is not None and nu is not None and nu > nc: err("%s: n_campaigns_using is larger than n_campaigns_classifiable" % where)
        if lt is not None and lu is not None and lu > lt: err("%s: n_literature_using is larger than n_literature_total" % where)
        sc = nu / nc if nc else None
        sl = lu / lt if lt else None
        parts = [(w["campaigns"], sc), (w["literature"], sl)]
        parts = [(wt, s) for wt, s in parts if s is not None]
        score = sum(wt * s for wt, s in parts) / sum(wt for wt, s in parts) if parts else None
        rd = u["readout"]
        plate = rd[6:] if rd.startswith("plate:") else None      # plate-format rows share the readout column
        if plate is not None:
            rd = ""
        src = (u["source"], u["query"], u["retrieved_on"] or None, u["method_version"] or None, u["notes"])
        if src not in source_index:
            source_index[src] = len(sources)
            sources.append(list(src))
        stats.append([
            u["entry_id"], u["scope_type"], u["scope_id"], u["stage"], u.get("effect") or "any", rd or None, plate,
            nt, nc, nu, lt, lu,
            round(score, 4) if score is not None else None,
            level_for(score, levels) if score is not None else None,
            1 if (nc is None or nc < min_n) else 0,
            source_index[src]])

    papers = mined_papers(entry_ids)
    probe_rows = probes()
    screen = screening_block(screening, entry_ids)
    versions = sorted({s[3] for s in sources if s[3]})
    paths = label_paths_block(versions, sorted({s[2] for s in sources if s[2]}))
    gaps = class_readouts_block({c["class_id"] for c in classes}, {l[0] for l in readout_labels},
                              versions, sorted({s[2] for s in sources if s[2]}))
    out = {
        # 0.3: readout_labels added (was hard-coded as TECH in docs/index.html)
        # 0.4: papers added (gene -> the crawl's papers for it, with links)
        # 0.5: probes added (gene -> the Chemical Probes Portal's probes for it), and config gained
        #      an attribution list the page renders beside any republished third-party data
        # 0.6: usage_stats replaced by usage_index; the rows now live one file per scope under
        #      docs/usage/, fetched after a lookup instead of shipped with the page
        # 0.7: screening_stats added (measured HTS suitability, from public screening deposits) and
        #      the two curator ratings dropped from the assays block
        # 0.8: meta.label_paths added (how the campaign labels behind every occurrence number were
        #      produced, from data/label_paths.csv), and the page reads it
        # 0.9: class_readouts added (per class, methods campaigns used, with campaign counts). The
        #      page decides which of them no entry on screen lists; the file carries no verdict
        # method_versions is read off the rows rather than imported from scripts/m2_label.py on
        # purpose. RULES_VERSION there is the version of the rules as they stand now; what belongs
        # in the published file is the version that actually produced these labels. Importing the
        # constant would let a bumped-but-not-yet-rerun checkout publish a relabel that never
        # happened -- the same shape of fault as the page asking for an effect view no build wrote.
        # Reading the data can only report what is in it. No schema bump: this adds provenance
        # about the file, not a block the page reads. Pinned by tests/test_rules_version.py.
        # label_paths is the same discipline one level down: method_versions says which rules ran,
        # label_paths says which of those rules actually fired, counted per route. It is null in a
        # clone without data/label_paths.csv, and the page then explains nothing rather than
        # guessing. Pinned by tests/test_label_paths.py.
        "meta": {"schema_version": "0.9", "built_on": args.built_on,
                 "method_versions": versions, "label_paths": paths,
                 "last_curated": max([a.get("reviewed_on", "") for a in assays if a.get("reviewed_on")] or [None]),
                 "counts": {"assays": len(assays), "kits": len(kits), "usage_stats": len(stats),
                            "condition_stats": len(conds), "screening_stats": len(screen),
                            "paper_genes": len(papers),
                            "papers": len({p["pmcid"] for ps in papers.values() for p in ps}),
                            "probe_genes": len(probe_rows),
                            "probes": len({p["id"] for ps in probe_rows.values() for p in ps})},
                 "includes_example_data": bool(args.include_examples)},
        "config": config,
        "function_classes": [{
            "class_id": c["class_id"], "label": c["label"], "ec_prefixes": lst(c["ec_prefixes"]), "keywords": lst(c["keywords"]),
            "go_terms": lst(c["go_terms"]), "domain_patterns": lst(c["domain_patterns"]), "needs_domain": c["needs_domain"].lower() == "yes",
            "modality": c["modality"] or None, "excludes": lst(c["excludes"]), "notes": c["notes"]} for c in classes],
        "assays": [{
            "entry_id": a["entry_id"], "assay_name": a["assay_name"], "classes": lst(a["classes"]),
            "assay_category": a["assay_category"], "scope": a["scope"], "role": a["role"],
            "effect": (a.get("effect") or "").lower() or None,
            "development_priority": priority(a["development_priority"]),
            # screening_suitability and biological_relevance are still required in assays.csv and
            # still validated above, but neither reaches the page: HTS suitability is published as
            # the measured `screening_stats` block below, and biological relevance was dropped from
            # the readout on 2026-12-02 because it was a curator rating with no rubric.
            "rating_notes": a["rating_notes"], "measures": a["measures"], "readouts": lst(a["readouts"]),
            "evidence_labels": lst(a.get("evidence_labels", "")), "conditions": a["conditions"], "reagents": a["reagents"],
            # The biological preparation an assay runs in (a Ba/F3 line, HepaRG, a donor microsome
            # panel, an organoid). Separate from `scope`, which only says cell-free or cell-based,
            # and from `reagents`, which lists what goes into the well. Blank for most entries:
            # campaign descriptions rarely state it, so this fills from the literature.
            "systems": lst(a.get("system", "")),
            "rationale": a["rationale"], "plate_formats": lst(a.get("plate_formats", "")),
            "mechanism": {"learn_more_url": a.get("learn_more_url") or None},
            "quality": {"qc_metric": a.get("qc_metric") or None, "dmso_pct": a.get("dmso_pct") or None,
                        "interference": lst(a.get("interference", ""))},
            "sources": [{"doi": d, **({k: cite_by_doi[d.lower()][k] for k in ("title", "year", "journal") if cite_by_doi.get(d.lower())})} for d in lst(a.get("sources_doi", ""))],
            "review": {"status": a["status"], "reviewer": a.get("reviewer") or None, "reviewed_on": a.get("reviewed_on") or None}} for a in assays],
        "kits": [{
            "kit_id": k["kit_id"], "vendor": k["vendor"], "product": k["product"], "product_code": k["product_code"] or None,
            "applies_to_entries": lst(k["applies_to_entries"]), "target_scope": k["target_scope"], "format": k["format"],
            "readout": k["readout"], "url": k["url"] or None,
            "verification": {"status": k["status"], "last_checked": k.get("last_checked") or None, "source": k.get("source", "")}} for k in kits],
        # Which usage shards exist, and where to find them. The rows themselves are one file per
        # scope under docs/usage/ -- see usage_scopes() and write_usage_shards().
        "usage_index": usage_scopes(stats),
        # Which condition shards exist. The rows are one file per scope under docs/conditions/,
        # fetched with the usage shards after a lookup; see condition_scopes().
        "condition_index": condition_scopes(conds),
        # entry_id -> the measured HTS-suitability level and the records behind it. Replaces the
        # curator's screening_suitability rating; see screening_block().
        "screening_stats": screen,
        "citations": cites,
        # gene -> the papers the crawl read an assay record out of, with a link to each. Provenance
        # for the protein on screen, not a curated claim; see mined_papers().
        "papers": papers,
        # Which genes have a probe shard. The probes themselves are one file per gene under
        # docs/probes/ -- the Chemical Probes Portal's expert-reviewed compounds, their ratings and
        # not ours, changing no recommendation; see probes() and probe_scopes().
        "probe_index": probe_scopes(probe_rows),
        # [label, pattern]: which words in an assay's curated readouts name each usage readout label.
        # The page compiles each pattern with new RegExp(pattern, "i").
        "readout_labels": readout_labels,
        # class_id -> methods campaigns used for that class, with campaign counts and no verdict.
        # The page works out which of them none of the entries on screen names, using the patterns
        # above; see class_readouts_block(). null in a clone without data/class_readouts.csv.
        "class_readouts": gaps,
    }
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    for m in WARNINGS: print("WARNING:", m)
    for m in ERRORS: print("ERROR:  ", m)
    if ERRORS:
        print("\nNot built: fix the %d error(s) above." % len(ERRORS)); sys.exit(1)
    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, separators=(",", ":"))      # compact: still the page's first fetch
    # The shards go next to the file they belong to, so --out into a temp folder keeps them together
    # and a build there cannot disturb the published ones.
    here = os.path.dirname(args.out)
    shards, shard_bytes, biggest = write_usage_shards(
        os.path.join(here, out["usage_index"]["dir"]), stats, sources)
    c_shards, c_bytes, c_biggest = write_condition_shards(
        os.path.join(here, out["condition_index"]["dir"]), conds)
    p_shards, p_bytes, p_biggest = write_probe_shards(
        os.path.join(here, out["probe_index"]["dir"]), probe_rows)
    size_mb = os.path.getsize(args.out) / 1e6
    if size_mb > MAX_JSON_MB:
        print("WARNING: %s is %.1f MB (limit we aim for: %d MB). The page will load slowly on phones; see AUDIT.md."
              % (os.path.relpath(args.out, ROOT), size_mb, MAX_JSON_MB))
    print("Built %s: %d assays, %d kits, %d condition rows, %d crawl paper(s) for %d "
          "protein(s), %d probe(s) for %d protein(s), %d warning(s)."
          % (os.path.relpath(args.out, ROOT), len(assays), len(kits), len(conds),
             out["meta"]["counts"]["papers"], len(papers),
             out["meta"]["counts"]["probes"], len(probe_rows), len(WARNINGS)))
    print("     %.2f MB for the page's first fetch; %d usage rows in %d shard(s), %.2f MB in all, "
          "largest %.0f KB." % (size_mb, len(stats), shards, shard_bytes / 1e6, biggest / 1e3))
    print("     %d condition row(s) in %d shard(s), %.2f MB, largest %.0f KB; "
          "%d probe shard(s), %.2f MB, largest %.0f KB."
          % (len(conds), c_shards, c_bytes / 1e6, c_biggest / 1e3,
             p_shards, p_bytes / 1e6, p_biggest / 1e3))


if __name__ == "__main__":
    main()
