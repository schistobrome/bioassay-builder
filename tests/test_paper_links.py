"""Tests for the paper link-out (no network, never touches data/).

Every crawl row names the paper behind it by PMCID, and the owner reviewing that row had only the
stored quote to go on. These tests pin the link that now travels with the identifier: the URL form
Europe PMC itself reports for a PMC record, the fact that it can always be built from the PMCID
alone, and the header guard that keeps a newly added column from being appended under an old
header.
"""
import csv
import os
import shutil
import sys
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
sys.path.insert(0, os.path.join(ROOT, "tools"))
import literature_stats as ls           # noqa: E402
import paper_crawl                      # noqa: E402
import papers_to_review                 # noqa: E402

CRAWL = os.path.join(ROOT, "crawl")


def load(path):
    with open(path, newline="", encoding="utf-8-sig") as h:
        return list(csv.DictReader(h))


class TestTheLinkItself(unittest.TestCase):
    """The form is Europe PMC's own: their REST fullTextUrlList gives
    https://europepmc.org/articles/PMC10102174 for site Europe_PMC, documentStyle html."""

    def test_pmcid_gives_the_europe_pmc_article(self):
        self.assertEqual(ls.paper_url("PMC10102174"), "https://europepmc.org/articles/PMC10102174")

    def test_the_pmcid_is_enough_on_its_own(self):
        """The reason the link is built from the PMCID and not the DOI: most logged papers no
        longer have a record on disk, so their DOI is not available, while the PMCID always is."""
        self.assertTrue(ls.paper_url("PMC1", doi=None))

    def test_a_doi_is_used_only_when_there_is_no_pmcid(self):
        self.assertEqual(ls.paper_url("", "10.1038/nbt.1990"), "https://doi.org/10.1038/nbt.1990")
        self.assertEqual(ls.paper_url(None, None), "")

    def test_doi_url_passes_a_url_through(self):
        self.assertEqual(ls.doi_url("10.1038/nbt.1990"), "https://doi.org/10.1038/nbt.1990")
        self.assertEqual(ls.doi_url(" 10.1038/nbt.1990 "), "https://doi.org/10.1038/nbt.1990")
        self.assertEqual(ls.doi_url("https://doi.org/10.1038/x"), "https://doi.org/10.1038/x")
        self.assertEqual(ls.doi_url(""), "")


class TestTheReviewChunkColumn(unittest.TestCase):

    def test_links_takes_a_string_a_list_or_a_set(self):
        want = "https://europepmc.org/articles/PMC1; https://europepmc.org/articles/PMC2"
        self.assertEqual(papers_to_review.links("PMC1; PMC2"), want)
        self.assertEqual(papers_to_review.links(["PMC2", "PMC1"]), want)
        self.assertEqual(papers_to_review.links({"PMC2", "PMC1"}), want)

    def test_links_are_capped_like_the_pmc_list_in_the_evidence_text(self):
        got = papers_to_review.links(["PMC%d" % i for i in range(1, 21)])
        self.assertEqual(got.count("http"), 6)

    def test_no_link_for_an_empty_cell(self):
        self.assertEqual(papers_to_review.links(""), "")
        self.assertEqual(papers_to_review.links([]), "")

    def test_the_column_is_rendered_but_never_applied(self):
        """It is review material. apply_review.py takes only columns the target table has, so the
        column must not be one of the assays.csv columns it would add."""
        self.assertIn("paper_urls", papers_to_review.REVIEW_COLS)
        sys.path.insert(0, os.path.join(ROOT, "tools"))
        import apply_review                       # noqa: E402
        for table, cols in apply_review.NEW_COLUMNS.items():
            self.assertNotIn("paper_urls", cols, table)


class TestAddingAColumnToAnAppendOnlyLog(unittest.TestCase):
    """crawl/papers.csv is appended to, not rewritten. Appending under a stale header would put
    every later row one field out of step, so append_rows rewrites the header first."""

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.path = os.path.join(self.dir, "log.csv")
        self.addCleanup(shutil.rmtree, self.dir, ignore_errors=True)

    def test_a_new_column_rewrites_the_header_and_keeps_the_old_rows(self):
        paper_crawl.append_rows(self.path, ["pmcid", "gene"], [{"pmcid": "PMC1", "gene": "JAK2"}])
        paper_crawl.append_rows(self.path, ["pmcid", "url", "gene"],
                                [{"pmcid": "PMC2", "url": "u2", "gene": "EGFR"}])
        rows = load(self.path)
        self.assertEqual([r["pmcid"] for r in rows], ["PMC1", "PMC2"])
        self.assertEqual([r["gene"] for r in rows], ["JAK2", "EGFR"], "fields must not shift")
        self.assertEqual(rows[0]["url"], "", "the old row has no value for the new column")
        self.assertEqual(rows[1]["url"], "u2")

    def test_an_unchanged_header_is_a_plain_append(self):
        paper_crawl.append_rows(self.path, ["pmcid"], [{"pmcid": "PMC1"}])
        paper_crawl.append_rows(self.path, ["pmcid"], [{"pmcid": "PMC2"}])
        self.assertEqual([r["pmcid"] for r in load(self.path)], ["PMC1", "PMC2"])


class TestTheShippedLogs(unittest.TestCase):
    """Read-only checks on what is committed, so a log rebuilt without links fails here."""

    def test_the_columns_carry_a_url(self):
        for cols in (paper_crawl.PAPER_COLS, paper_crawl.EVIDENCE_COLS, paper_crawl.OCC_COLS):
            self.assertIn("url", cols)

    def test_every_row_links_to_its_paper(self):
        for name in ("papers.csv", "evidence.csv", "term_occurrences.csv"):
            rows = load(os.path.join(CRAWL, name))
            self.assertTrue(rows, name)
            for r in rows:
                self.assertEqual(r["url"], ls.paper_url(r["pmcid"]), "%s %s" % (name, r["pmcid"]))

    def test_paper_links_resolves_every_pmcid_in_the_logs(self):
        links = load(os.path.join(CRAWL, "paper_links.csv"))
        known = {r["pmcid"] for r in links}
        self.assertEqual(len(known), len(links), "one row per paper")
        for name in ("papers.csv", "evidence.csv", "term_occurrences.csv"):
            missing = {r["pmcid"] for r in load(os.path.join(CRAWL, name))} - known
            self.assertEqual(missing, set(), name)

    def test_a_doi_is_recorded_where_we_still_have_the_record(self):
        """The DOI is a bonus, not the link. It is only expected for papers whose fetched record is
        still in build_output/papers, which is why nothing here requires it of every row."""
        links = load(os.path.join(CRAWL, "paper_links.csv"))
        with_doi = [r for r in links if r["doi"]]
        self.assertTrue(with_doi)
        for r in with_doi:
            self.assertTrue(r["doi"].startswith("10."), r["doi"])
            self.assertEqual(r["doi_url"], "https://doi.org/" + r["doi"])


if __name__ == "__main__":
    unittest.main()
