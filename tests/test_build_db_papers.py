"""Tests for the mined-papers section of docs/assay_db.json (no network, never touches data/).

The page shows, for the protein on screen, the papers the literature crawl read an assay record out
of. That is the one place crawl output reaches the site, so what it may and may not carry is pinned
here: it is provenance with a link, it excludes what the rest of the pipeline excludes, and a row it
cannot link or cannot match to a real entry is reported rather than shipped.
"""
import csv
import json
import os
import shutil
import sys
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "tools"))
import build_db  # noqa: E402

EV_COLS = ["gene", "batch", "pmcid", "url", "assay_id", "confidence", "entries"]
LINK_COLS = ["pmcid", "url", "doi", "doi_url", "year", "journal", "license", "title"]


def link(pmcid, year="2024", doi="10.1000/x", title="A title", journal="J", url=None):
    return {"pmcid": pmcid, "url": url if url is not None else "https://europepmc.org/articles/" + pmcid,
            "doi": doi, "doi_url": "https://doi.org/" + doi if doi else "", "year": year,
            "journal": journal, "license": "cc by", "title": title}


def ev(gene, pmcid, entries="K1", confidence="high", assay_id=None):
    return {"gene": gene, "batch": "0", "pmcid": pmcid, "url": "https://europepmc.org/articles/" + pmcid,
            "assay_id": assay_id or (pmcid + "-A1"), "confidence": confidence, "entries": entries}


class Base(unittest.TestCase):

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir, ignore_errors=True)
        self.real_crawl = build_db.CRAWL
        build_db.CRAWL = self.dir
        self.addCleanup(setattr, build_db, "CRAWL", self.real_crawl)
        build_db.WARNINGS[:] = []
        build_db.ERRORS[:] = []
        self.addCleanup(lambda: (build_db.WARNINGS.clear(), build_db.ERRORS.clear()))

    def write(self, name, cols, rows):
        with open(os.path.join(self.dir, name), "w", newline="", encoding="utf-8") as h:
            w = csv.DictWriter(h, fieldnames=cols)
            w.writeheader()
            w.writerows(rows)

    def build(self, evidence, links, entry_ids=("K1", "G2")):
        self.write("evidence.csv", EV_COLS, evidence)
        self.write("paper_links.csv", LINK_COLS, links)
        return build_db.mined_papers(set(entry_ids))


class TestWhatItProduces(Base):

    def test_one_row_per_paper_per_gene_with_its_link(self):
        out = self.build([ev("JAK2", "PMC1")], [link("PMC1", title="Methods of JAK2")])
        self.assertEqual(list(out), ["JAK2"])
        self.assertEqual(out["JAK2"], [{
            "pmcid": "PMC1", "url": "https://europepmc.org/articles/PMC1", "doi": "10.1000/x",
            "title": "Methods of JAK2", "journal": "J", "year": "2024",
            "records": 1, "entries": ["K1"]}])

    def test_two_records_from_one_paper_are_one_row(self):
        out = self.build([ev("JAK2", "PMC1", "K1"), ev("JAK2", "PMC1", "G2", assay_id="PMC1-A2")],
                         [link("PMC1")])
        self.assertEqual(len(out["JAK2"]), 1)
        self.assertEqual(out["JAK2"][0]["records"], 2)
        self.assertEqual(out["JAK2"][0]["entries"], ["G2", "K1"])

    def test_one_paper_can_serve_two_genes(self):
        out = self.build([ev("JAK2", "PMC1"), ev("EGFR", "PMC1")], [link("PMC1")])
        self.assertEqual(sorted(out), ["EGFR", "JAK2"])

    def test_newest_first(self):
        out = self.build([ev("JAK2", "PMC1"), ev("JAK2", "PMC2"), ev("JAK2", "PMC3")],
                         [link("PMC1", year="2019"), link("PMC2", year="2026"), link("PMC3", year="2022")])
        self.assertEqual([p["pmcid"] for p in out["JAK2"]], ["PMC2", "PMC3", "PMC1"])

    def test_a_missing_year_sorts_last_and_does_not_raise(self):
        out = self.build([ev("JAK2", "PMC1"), ev("JAK2", "PMC2")],
                         [link("PMC1", year=""), link("PMC2", year="2020")])
        self.assertEqual([p["pmcid"] for p in out["JAK2"]], ["PMC2", "PMC1"])
        self.assertIsNone(out["JAK2"][1]["year"])

    def test_the_gene_key_matches_what_the_page_looks_up(self):
        """The page keys on the UniProt gene name upper-cased, so this must too."""
        out = self.build([ev("jak2", "PMC1")], [link("PMC1")])
        self.assertEqual(list(out), ["JAK2"])

    def test_a_long_title_is_cut(self):
        out = self.build([ev("JAK2", "PMC1")], [link("PMC1", title="x" * 400)])
        self.assertEqual(len(out["JAK2"][0]["title"]), build_db.PAPER_TITLE_MAX)

    def test_a_paper_with_no_doi_is_still_listed(self):
        out = self.build([ev("JAK2", "PMC1")], [link("PMC1", doi="")])
        self.assertIsNone(out["JAK2"][0]["doi"])
        self.assertEqual(out["JAK2"][0]["url"], "https://europepmc.org/articles/PMC1")

    def test_a_paper_whose_function_no_entry_covers_is_still_listed(self):
        out = self.build([ev("JAK2", "PMC1", entries="")], [link("PMC1")])
        self.assertEqual(out["JAK2"][0]["entries"], [])
        self.assertEqual(build_db.WARNINGS, [])


class TestWhatItRefuses(Base):

    def test_a_low_confidence_record_is_left_out(self):
        """The aggregate excludes `low` from every count; the site must not show more than it."""
        out = self.build([ev("JAK2", "PMC1", confidence="low")], [link("PMC1")])
        self.assertEqual(out, {})

    def test_a_paper_with_no_link_is_dropped_and_reported(self):
        out = self.build([ev("JAK2", "PMC1"), ev("JAK2", "PMC9")], [link("PMC1")])
        self.assertEqual([p["pmcid"] for p in out["JAK2"]], ["PMC1"])
        self.assertEqual(len(build_db.WARNINGS), 1)
        self.assertIn("PMC9", build_db.WARNINGS[0])
        self.assertIn("paper_crawl.py log", build_db.WARNINGS[0])

    def test_a_link_that_is_not_a_url_is_reported_and_the_paper_dropped(self):
        out = self.build([ev("JAK2", "PMC1")], [link("PMC1", url="europepmc.org/articles/PMC1")])
        self.assertEqual(out, {})
        self.assertTrue(any("is not an http:// or https:// URL" in w for w in build_db.WARNINGS))

    def test_a_link_with_a_scheme_the_page_must_not_publish_is_reported_and_dropped(self):
        """A scheme other than http(s) reaches the page as a working href: docs/index.html escapes
        the value, which stops the attribute being broken out of but not the scheme being honoured."""
        out = self.build([ev("JAK2", "PMC1")], [link("PMC1", url="javascript:alert(1)")])
        self.assertEqual(out, {})
        self.assertTrue(any("is not an http:// or https:// URL" in w for w in build_db.WARNINGS))

    def test_an_entry_that_no_longer_exists_is_reported_not_shown(self):
        out = self.build([ev("JAK2", "PMC1", entries="K1; GONE")], [link("PMC1")])
        self.assertEqual(out["JAK2"][0]["entries"], ["K1"])
        self.assertTrue(any("'GONE' is not in assays.csv" in w for w in build_db.WARNINGS))

    def test_a_row_with_no_gene_or_no_pmcid_is_skipped(self):
        out = self.build([dict(ev("JAK2", "PMC1"), gene=""), dict(ev("EGFR", "PMC1"), pmcid="")],
                         [link("PMC1")])
        self.assertEqual(out, {})

    def test_nothing_here_can_stop_the_build(self):
        """Every problem in this section is a warning: a crawl log must never take down the site."""
        self.build([ev("JAK2", "PMC9", entries="GONE")], [link("PMC1", url="not a url")])
        self.assertEqual(build_db.ERRORS, [])

    def test_a_clone_without_the_crawl_logs_builds(self):
        self.assertEqual(build_db.mined_papers({"K1"}), {})
        self.assertEqual(build_db.WARNINGS, [])


class TestTheShippedFile(unittest.TestCase):
    """Read-only checks on docs/assay_db.json as committed."""

    @classmethod
    def setUpClass(cls):
        with open(os.path.join(ROOT, "docs", "assay_db.json"), encoding="utf-8") as h:
            cls.db = json.load(h)

    def test_the_section_is_there_and_counted(self):
        papers = self.db["papers"]
        self.assertTrue(papers)
        counts = self.db["meta"]["counts"]
        self.assertEqual(counts["paper_genes"], len(papers))
        self.assertEqual(counts["papers"], len({p["pmcid"] for ps in papers.values() for p in ps}))

    def test_every_paper_has_a_link_and_a_title(self):
        for gene, ps in self.db["papers"].items():
            for p in ps:
                self.assertRegex(p["url"], r"^https://europepmc\.org/articles/PMC\d+$", gene)
                self.assertTrue(p["title"], "%s %s" % (gene, p["pmcid"]))

    def test_every_named_entry_is_a_real_assay(self):
        ids = {a["entry_id"] for a in self.db["assays"]}
        for gene, ps in self.db["papers"].items():
            for p in ps:
                self.assertEqual([e for e in p["entries"] if e not in ids], [], gene)

    def test_the_schema_version_was_bumped_for_it(self):
        self.assertGreaterEqual(self.db["meta"]["schema_version"], "0.4")


if __name__ == "__main__":
    unittest.main()
