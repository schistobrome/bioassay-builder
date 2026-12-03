"""A skip verdict belongs to one target, not to a block id (no network, never touches crawl/).

`worklist` gives every distinct methods block one shared id, so the same block is queued under each
gene of a batch that fetched the same paper. `is_done()` keyed on that id alone, so a verdict
recorded against one protein silently resolved the block for every other protein that ever queued
it -- and `todo` then counted it as read, so nothing pointed at it.

Found on 2026-12-02 while reading batch 5. PMC12913817 was skipped in batch 3 with the reason "the
only wet assays are cholinesterase and docking, not HDAC1". Batch 5 queued the same paper for ACHE,
for which the cholinesterase assay IS the evidence, and all four of its blocks were already marked
done. 60 of batch 5's 794 blocks were hidden this way, and 9 blocks of batch 3's EGFR target had
been counted as read on another protein's verdict, in a batch recorded as finished.

What is pinned here: a verdict resolves only the (block, gene) pair it was recorded for; a legacy
row with no gene still resolves every gene, so backfilling could not drop a verdict; and a written
record still resolves a block whatever the gene.
"""
import os
import sys
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import paper_crawl  # noqa: E402


def block(assay_id="PMC1-A1", gene="ACHE", write_to="nowhere/does-not-exist.json"):
    return {"assay_id": assay_id, "gene": gene, "write_to": write_to}


class TestASkipBelongsToOneTarget(unittest.TestCase):
    def test_it_resolves_the_gene_it_was_recorded_for(self):
        sk = ({("PMC1-A1", "HDAC1")}, set())
        self.assertTrue(paper_crawl.is_done(block(gene="HDAC1"), sk))

    def test_it_does_not_resolve_another_gene_queuing_the_same_block(self):
        """The ACHE case: a verdict about HDAC1 says nothing about ACHE."""
        sk = ({("PMC1-A1", "HDAC1")}, set())
        self.assertFalse(paper_crawl.is_done(block(gene="ACHE"), sk))

    def test_several_verdicts_on_one_block_are_kept_apart(self):
        sk = ({("PMC1-A1", "HDAC1"), ("PMC1-A1", "EGFR")}, set())
        self.assertTrue(paper_crawl.is_done(block(gene="EGFR"), sk))
        self.assertFalse(paper_crawl.is_done(block(gene="ACHE"), sk))


class TestLegacyRowsKeepTheirOldReach(unittest.TestCase):
    """107 of 2,939 rows were queued under several genes inside one batch, so which target they were
    judged against cannot be recovered. They carry a blank gene and must go on resolving every gene,
    or the backfill would have quietly dropped a verdict."""

    def test_a_row_with_no_gene_resolves_any_gene(self):
        sk = (set(), {"PMC1-A1"})
        for gene in ("ACHE", "HDAC1", "ANYTHING"):
            with self.subTest(gene=gene):
                self.assertTrue(paper_crawl.is_done(block(gene=gene), sk))

    def test_an_unrelated_block_is_still_open(self):
        sk = (set(), {"PMC1-A1"})
        self.assertFalse(paper_crawl.is_done(block(assay_id="PMC1-A2"), sk))


class TestAWrittenRecordStillCounts(unittest.TestCase):
    def test_a_record_with_no_read_row_resolves_any_gene(self):
        """The other half of is_done. A record used to resolve its block for every gene outright;
        since 2026-12-03 the gene comes from crawl/read.csv, and only a record with no row there --
        one written before that log existed -- keeps the old reach. See test_crawl_read_scope."""
        here = os.path.relpath(os.path.abspath(__file__), ROOT).replace("\\", "/")
        self.assertTrue(paper_crawl.is_done(block(write_to=here), (set(), set())))


class TestTheLogRecordsTheGene(unittest.TestCase):
    def test_the_skip_table_carries_a_gene_column_second(self):
        self.assertEqual(paper_crawl.SKIP_COLS, ["assay_id", "gene", "reason", "read_on"])

    def test_the_committed_skip_log_has_the_column_filled_for_most_rows(self):
        import csv
        with open(os.path.join(ROOT, "crawl", "skipped.csv"), newline="",
                  encoding="utf-8-sig") as h:
            rows = list(csv.DictReader(h))
        self.assertIn("gene", rows[0])
        named = sum(1 for r in rows if (r.get("gene") or "").strip())
        # The backfill recovered 2,832 of 2,939; it must not silently regress to none.
        self.assertGreater(named, 0.9 * len(rows), "%d of %d rows name a gene" % (named, len(rows)))

    def test_skip_takes_a_gene_option_so_one_target_can_be_narrowed(self):
        src = open(os.path.join(ROOT, "scripts", "paper_crawl.py"), encoding="utf-8").read()
        self.assertIn('p.add_argument("--gene"', src)


if __name__ == "__main__":
    unittest.main()
