"""A record's file is named after its section, not its position (no network, never touches crawl/).

A paper fetched again for a second target is segmented again, and its blocks come back in a
different order. PMC13360121 was fetched for EGFR in batch 3 (8 blocks) and for PARP1 in batch 4
(11 blocks): "Heterologous Protein Expression" was block 2 in the first and block 6 in the second,
while "Surface Plasmon Resonance Experiments" moved from 6 to 5. Every block wrote to
`agent_queue/<PMC>/A<n>.json`, so the SPR record written for EGFR occupied the file batch 4 was
going to use for the heterologous-expression block, and `is_done()` -- which counts a block read
when its write_to exists -- marked that block read. Three blocks were hidden this way, one of them
HDAC6's "HDAC6 and HDAC10 BRET assay", a subject block holding real evidence.

Keying the file on the section title closes it: the title is the same in both worklists, so the two
batches agree on the file, and a section nobody has written up has no file.

What is pinned here: the same section gets the same name whatever its ordinal; different sections
get different names even at the same ordinal; titles that agree over the key's length are still
told apart; an untitled block falls back to its block file; and a record is validated against the
block its quotes actually come from rather than whichever batch loaded last.
"""
import os
import sys
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import paper_crawl  # noqa: E402


class TestTheKeyFollowsTheSection(unittest.TestCase):
    def test_the_same_section_keys_the_same_whatever_its_ordinal(self):
        """The PMC13360121 case, in the two shapes the worklists gave it."""
        batch3 = paper_crawl.write_path("PMC13360121", "Heterologous Protein Expression",
                                        r"blocks\PMC13360121\02_Heterologous_Protein_Expression.txt")
        batch4 = paper_crawl.write_path("PMC13360121", "Heterologous Protein Expression",
                                        r"blocks\PMC13360121\06_Heterologous_Protein_Expression.txt")
        self.assertEqual(batch3, batch4)

    def test_two_sections_at_the_same_ordinal_do_not_share_a_file(self):
        a = paper_crawl.write_path("PMC13360121", "Surface Plasmon Resonance Experiments",
                                   r"blocks\PMC13360121\06_Surface_Plasmon_Resonance_Experiments.txt")
        b = paper_crawl.write_path("PMC13360121", "Heterologous Protein Expression",
                                   r"blocks\PMC13360121\06_Heterologous_Protein_Expression.txt")
        self.assertNotEqual(a, b)

    def test_the_name_is_safe_to_put_on_disk(self):
        """Titles carry en dashes, Greek letters and stray punctuation."""
        key = paper_crawl.block_key("BRET-based β-arrestin recruitment / internalisation.")
        self.assertRegex(key, r"^[A-Za-z0-9_]+$")

    def test_a_paper_number_in_the_title_is_kept(self):
        """Numbered methods headings are how most papers title their sections."""
        self.assertEqual(paper_crawl.block_key("4.16. In Vitro Enzyme Activity Assays"),
                         "4_16_In_Vitro_Enzyme_Activity_Assays")


class TestLongTitlesStayApart(unittest.TestCase):
    """The segmenter truncates titles to 53 characters, and that paper has two that agree over the
    first 32: "Thermal Shift-CFAST Workflow for Detecting Cellular Pr" and "... for High-Throughput
    Scree". A key that is only the truncated title would merge them."""

    A = "Thermal Shift‐CFAST Workflow for Detecting Cellular Pr"
    B = "Thermal Shift‐CFAST Workflow for High‐Throughput Scree"

    def test_they_get_different_keys(self):
        self.assertNotEqual(paper_crawl.block_key(self.A), paper_crawl.block_key(self.B))

    def test_the_key_stays_short_enough_to_be_a_filename(self):
        for title in (self.A, self.B):
            with self.subTest(title=title):
                self.assertLessEqual(len(paper_crawl.block_key(title)),
                                     paper_crawl.KEY_LEN + 9)

    def test_the_key_is_stable_across_runs(self):
        self.assertEqual(paper_crawl.block_key(self.A), paper_crawl.block_key(self.A))


class TestUntitledBlocks(unittest.TestCase):
    """PMC5193077's methods sit under no heading at all. Nothing about such a block is stable
    across a re-segmentation, so it falls back to the block file -- the old behaviour, and the best
    available."""

    def test_an_untitled_block_is_named_after_its_block_file(self):
        self.assertEqual(paper_crawl.block_key("", r"blocks\PMC5193077\01_.txt"), "block_01")

    def test_two_untitled_blocks_of_one_paper_still_differ(self):
        a = paper_crawl.block_key("", r"blocks\PMC1\01_.txt")
        b = paper_crawl.block_key("", r"blocks\PMC1\02_.txt")
        self.assertNotEqual(a, b)

    def test_an_untitled_block_with_no_path_still_gets_a_name(self):
        self.assertTrue(paper_crawl.block_key("", ""))


class TestARecordIsCheckedAgainstItsOwnBlock(unittest.TestCase):
    """`record` used to resolve an id through a dict built over every worklist, so the batch loaded
    last won and a record could be validated against another section's text. The quotes decide."""

    def row(self, section, path):
        return {"assay_id": "PMC1-A6", "pmcid": "PMC1", "gene": "EGFR", "section": section,
                "block_path": path, "write_to": paper_crawl.write_path("PMC1", section, path)}

    def setUp(self):
        self.here = os.path.relpath(os.path.abspath(__file__), ROOT)
        self.other = os.path.relpath(
            os.path.join(os.path.dirname(os.path.abspath(__file__)), "test_crawl_skip_scope.py"),
            ROOT)

    def test_one_candidate_is_returned_as_is(self):
        r = self.row("Surface Plasmon Resonance", self.here)
        self.assertEqual(paper_crawl.pick_block([r], {}), r)

    def test_the_block_holding_the_quote_is_chosen(self):
        mine = self.row("Mine", self.here)
        theirs = self.row("Theirs", self.other)
        quote = "A paper fetched again for a second target is segmented again"
        rec = {"evidence": [{"quote": quote}]}
        self.assertEqual(paper_crawl.pick_block([theirs, mine], rec), mine)

    def test_a_quote_in_neither_block_resolves_to_nothing(self):
        # The "blocks" here are these two test files, so the quote is written backwards: spelled
        # out it would be in the file it is supposed to be missing from.
        rec = {"evidence": [{"quote": "elif yna ni ton ecnetnes a si siht"[::-1]}]}
        self.assertIsNone(paper_crawl.pick_block(
            [self.row("Mine", self.here), self.row("Theirs", self.other)], rec))

    def test_an_ambiguous_id_with_no_quotes_resolves_to_nothing(self):
        """Without a quote there is nothing to decide on, so `record` must reject it rather than
        guess a section."""
        self.assertIsNone(paper_crawl.pick_block(
            [self.row("Mine", self.here), self.row("Theirs", self.other)], {}))

    def test_unmapped_term_quotes_count_too(self):
        mine = self.row("Mine", self.here)
        theirs = self.row("Theirs", self.other)
        rec = {"unmapped_terms": [{"quote": "Keying the file on the section title closes it"}]}
        self.assertEqual(paper_crawl.pick_block([theirs, mine], rec), mine)


class TestTheWorklistsOnDiskAgree(unittest.TestCase):
    """The tables were written on Windows and hold backslashes, while CI runs on Linux, so every
    comparison here goes through rel_norm(). Comparing the raw strings passed on Windows and failed
    on the runner, which is how this was found."""

    def test_every_row_names_the_file_its_section_implies(self):
        """The migration of 2026-12-03 rewrote the column; this stops it drifting back."""
        rows = paper_crawl.load_worklist()
        self.assertGreater(len(rows), 0)
        wrong = [r["assay_id"] for r in rows
                 if paper_crawl.rel_norm(r["write_to"])
                 != paper_crawl.rel_norm(paper_crawl.write_path(r["pmcid"], r["section"],
                                                                r["block_path"]))]
        self.assertEqual(wrong[:5], [], "%d row(s) carry a stale write_to" % len(wrong))

    def test_no_two_sections_of_one_paper_share_a_file(self):
        by_path = {}
        for r in paper_crawl.load_worklist():
            by_path.setdefault(paper_crawl.rel_norm(r["write_to"]), set()).add(r["section"])
        shared = {p: s for p, s in by_path.items() if len(s) > 1}
        self.assertEqual(shared, {})


class TestTablePathsWorkOnEitherPlatform(unittest.TestCase):
    """CI exit code 1 on b6917eb: os.path.split cannot split a Windows path on Linux, so the
    section key came back as ('', 'build_output\\papers\\...') and no read row ever matched."""

    WIN = r"build_output\papers\agent_queue\PMC12913817\Inhibition_assays.json"
    NIX = "build_output/papers/agent_queue/PMC12913817/Inhibition_assays.json"

    def test_both_separators_give_the_same_key(self):
        self.assertEqual(paper_crawl.block_of({"write_to": self.WIN}),
                         paper_crawl.block_of({"write_to": self.NIX}))

    def test_the_key_is_the_pmcid_and_the_section(self):
        self.assertEqual(paper_crawl.block_of({"write_to": self.WIN}),
                         ("PMC12913817", "Inhibition_assays"))

    def test_both_separators_resolve_to_the_same_file(self):
        self.assertEqual(paper_crawl.in_root(self.WIN), paper_crawl.in_root(self.NIX))

    def test_the_resolved_path_is_under_the_repo(self):
        self.assertTrue(paper_crawl.in_root(self.WIN).startswith(ROOT))

    def test_rel_norm_leaves_a_plain_name_alone(self):
        self.assertEqual(paper_crawl.rel_norm("x.json"), "x.json")


if __name__ == "__main__":
    unittest.main()
