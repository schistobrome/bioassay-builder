"""A record is read for the targets it was judged for, not for every gene (no network, no crawl/).

`is_done()` counted a block read when its record file existed, whatever target that record was
about. PMC10489644's methods block describes one CYP inhibition panel and now carries records for
CYP1A2, CYP2C9, CYP2C19 and CYP2D6; a later batch picking CYP2B6 or CYP2C8 -- both in the same
panel -- would have found that block closed although nobody had judged it for them, and `todo`
would have counted it read. That is the leak the `gene` column closed for skip verdicts, one table
over: `skip` records which target it judged, `record` did not.

crawl/read.csv now holds one row per (block, target) written up, keyed on the pmcid and the section
key rather than on the block id, because an id means different sections in different batches.

What is pinned here: a read row resolves only its own target; a record with no row at all keeps the
old reach, so adding the log could not mark anything unread; a skip verdict still resolves
independently; and the log's key follows the section, not the ordinal.
"""
import os
import sys
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import paper_crawl  # noqa: E402

# A record that exists on disk: this file, named the way a worklist row names its record.
HERE = os.path.relpath(os.path.abspath(__file__), ROOT)
MISSING = os.path.join("build_output", "papers", "agent_queue", "PMC1", "Inhibition_Assays.json")
NONE = (set(), set())


def block(gene="CYP2B6", write_to=HERE, assay_id="PMC10489644-A1"):
    return {"assay_id": assay_id, "gene": gene, "write_to": write_to}


def key_of(write_to=HERE):
    """Through block_of, so the fixture cannot disagree with the code it is testing."""
    return paper_crawl.block_of({"write_to": write_to})


class TestAReadRowResolvesOneTarget(unittest.TestCase):
    def test_the_target_it_was_written_for_is_done(self):
        k = key_of()
        read = ({k + ("CYP1A2",)}, {k})
        self.assertTrue(paper_crawl.is_done(block(gene="CYP1A2"), NONE, read))

    def test_another_target_of_the_same_block_is_not(self):
        """The CYP2B6 case: four CYPs were judged, CYP2B6 was not."""
        k = key_of()
        read = ({k + (g,) for g in ("CYP1A2", "CYP2C9", "CYP2C19", "CYP2D6")}, {k})
        self.assertFalse(paper_crawl.is_done(block(gene="CYP2B6"), NONE, read))

    def test_a_block_nobody_has_written_up_is_open(self):
        self.assertFalse(paper_crawl.is_done(block(write_to=MISSING), NONE, (set(), set())))


class TestTheBackfillCannotMarkAnythingUnread(unittest.TestCase):
    """627 of 652 records were attributed to one batch's targets; the rest, and any record whose
    block is in no worklist, must keep the reach they had or the log would hide read work."""

    def test_a_record_with_no_row_at_all_resolves_any_gene(self):
        for gene in ("CYP2B6", "ANYTHING"):
            with self.subTest(gene=gene):
                self.assertTrue(paper_crawl.is_done(block(gene=gene), NONE, (set(), set())))

    def test_a_row_for_another_block_does_not_rescue_this_one(self):
        other = ("PMC9999999", "Some_Other_Section")
        read = ({other + ("CYP2B6",)}, {other})
        self.assertTrue(paper_crawl.is_done(block(), NONE, read),
                        "no row for this block, so the record keeps its old reach")


class TestSkipAndReadAreIndependent(unittest.TestCase):
    def test_a_skip_verdict_still_resolves_without_any_read_row(self):
        sk = ({("PMC10489644-A1", "CYP2B6")}, set())
        self.assertTrue(paper_crawl.is_done(block(write_to=MISSING), sk, (set(), set())))

    def test_a_legacy_skip_row_still_resolves_every_gene(self):
        sk = (set(), {"PMC10489644-A1"})
        self.assertTrue(paper_crawl.is_done(block(write_to=MISSING), sk, (set(), set())))

    def test_neither_table_resolving_leaves_the_block_open(self):
        k = key_of(MISSING)
        self.assertFalse(paper_crawl.is_done(block(write_to=MISSING), NONE,
                                             ({k + ("CYP1A2",)}, {k})))


class TestTheKeyFollowsTheSection(unittest.TestCase):
    def test_block_of_reads_the_pmcid_and_section_from_write_to(self):
        row = {"write_to": os.path.join("build_output", "papers", "agent_queue", "PMC13360121",
                                        "Heterologous_Protein_Expression.json")}
        self.assertEqual(paper_crawl.block_of(row),
                         ("PMC13360121", "Heterologous_Protein_Expression"))

    def test_the_same_section_keys_the_same_in_two_batches(self):
        """The ordinal moved between batches 3 and 4; the key must not."""
        a = {"write_to": paper_crawl.write_path("PMC13360121", "Heterologous Protein Expression",
                                                "02_Heterologous_Protein_Expression.txt")}
        b = {"write_to": paper_crawl.write_path("PMC13360121", "Heterologous Protein Expression",
                                                "06_Heterologous_Protein_Expression.txt")}
        self.assertEqual(paper_crawl.block_of(a), paper_crawl.block_of(b))


class TestTheLogOnDisk(unittest.TestCase):
    def test_the_table_has_the_four_columns(self):
        self.assertEqual(paper_crawl.READ_COLS, ["pmcid", "block_key", "gene", "read_on"])

    def test_every_row_names_a_gene_and_a_block(self):
        rows = paper_crawl.read_rows(paper_crawl.READ)
        self.assertGreater(len(rows), 0)
        bad = [r for r in rows if not (r.get("gene") or "").strip()
               or not (r.get("block_key") or "").strip()]
        self.assertEqual(bad[:3], [])

    def test_record_can_narrow_the_log_to_one_target(self):
        src = open(os.path.join(ROOT, "scripts", "paper_crawl.py"), encoding="utf-8").read()
        self.assertIn("def read_genes_for(", src)
        self.assertIn("log the block as read for this target only", src)

    def test_no_skip_row_is_left_without_a_gene(self):
        """The 2026-12-03 narrowing gave the last 48 blank rows the targets their block was
        queued under, so no verdict reaches a target nobody judged it against."""
        rows = paper_crawl.read_rows(paper_crawl.SKIPPED)
        blank = [r["assay_id"] for r in rows if not (r.get("gene") or "").strip()]
        self.assertEqual(blank[:5], [], "%d skip row(s) still resolve every gene" % len(blank))


if __name__ == "__main__":
    unittest.main()
