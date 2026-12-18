"""Tests for turning a typed gene symbol into the right UniProt accession (no network).

UniProt's `gene_exact:` matches a protein's synonyms as well as its primary gene name, and its
relevance order does not put the protein actually called by that symbol first. Taking the first
result, which every lookup here used to do, loaded the wrong protein for 12 of 20 symbols checked
against the live API on 2026-12-01:

    ALB   -> Q8TES7                 instead of P02768 (albumin)
    HTT   -> P31645 (SLC6A4)        instead of P42858 (huntingtin)
    KLK3  -> P03952 (KLKB1)         instead of P07288 (prostate-specific antigen)
    ATR   -> P20848 (SERPINA2)      instead of Q13535 (ATR kinase)
    GCK   -> Q12851 (MAP4K2)        instead of P35557 (hexokinase-4)
    CAD, BAP1, DAO, MST1, CCR4, HDAC7, MCM2 likewise.

A scan of the 5,852 cached UniProt entries found 97 symbols that are one human protein's primary
gene name and another's synonym; the app has campaign data for 80 of them. Nothing told the user,
so they got a full set of confident recommendations for a protein they had not asked for.

The rule these tests pin: prefer the result whose PRIMARY gene name is the symbol typed, and fall
back to the first result only when the symbol is nobody's primary name, which is what a genuinely
retired alias looks like.
"""
import os
import sys
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))

import m4_recommend  # noqa: E402
import probe_ligand_sources  # noqa: E402


def result(accession, primary=None):
    """A UniProt search hit shaped as the API returns it for fields=accession,gene_primary."""
    hit = {"primaryAccession": accession}
    if primary is not None:
        hit["genes"] = [{"geneName": {"value": primary}}]
    return hit


# The same rule is implemented in both scripts and in docs/app.js, so run every case against
# each Python copy rather than trusting that they agree.
PICKERS = [("m4_recommend", m4_recommend.pick_by_gene),
           ("probe_ligand_sources", probe_ligand_sources.pick_by_gene)]


class TestPickingTheRightProtein(unittest.TestCase):

    def check(self, results, symbol, expected):
        for name, pick in PICKERS:
            with self.subTest(picker=name):
                self.assertEqual(pick(results, symbol)["primaryAccession"], expected)

    def test_the_protein_actually_called_that_wins_over_one_that_lists_it_as_a_synonym(self):
        # What the live API returns for `gene_exact:HTT`: the serotonin transporter ranks first.
        self.check([result("P31645", "SLC6A4"), result("P42858", "HTT")], "HTT", "P42858")

    def test_albumin(self):
        self.check([result("Q8TES7", "PLEKHG4B"), result("P02768", "ALB")], "ALB", "P02768")

    def test_psa_not_plasma_kallikrein(self):
        self.check([result("P03952", "KLKB1"), result("P07288", "KLK3")], "KLK3", "P07288")

    def test_it_does_not_disturb_a_symbol_that_was_already_first(self):
        self.check([result("P00533", "EGFR"), result("Q9UK39", "SOMETHINGELSE")], "EGFR", "P00533")

    def test_a_lower_case_or_mixed_case_entry_still_matches(self):
        self.check([result("X11111", "OTHER"), result("P42858", "htt")], "HTT", "P42858")

    def test_the_symbol_typed_is_matched_regardless_of_how_it_was_typed(self):
        self.check([result("X11111", "OTHER"), result("P42858", "HTT")], "  htt  ", "P42858")

    def test_a_retired_alias_nobody_owns_falls_back_to_the_first_result(self):
        # The symbol is only ever a synonym, so there is no primary match to prefer. Returning the
        # first hit is the old behaviour and is right here: it is the only answer available.
        self.check([result("P12345", "NEWNAME"), result("P67890", "OTHER")], "OLDNAME", "P12345")

    def test_a_single_result_is_returned_whether_or_not_it_matches(self):
        self.check([result("P02768", "ALB")], "ALB", "P02768")
        self.check([result("P02768", "ALB")], "SOMETHINGELSE", "P02768")

    def test_results_with_no_gene_field_at_all_do_not_raise(self):
        # Belt and braces: an older on-disk cache entry was saved with fields=accession only, so it
        # carries no gene names. It must degrade to the first result, not blow up.
        self.check([result("P11111"), result("P22222")], "ALB", "P11111")

    def test_an_entry_with_an_empty_gene_list_does_not_raise(self):
        odd = {"primaryAccession": "P33333", "genes": []}
        self.check([odd, result("P02768", "ALB")], "ALB", "P02768")

    def test_an_entry_whose_gene_has_no_name_does_not_raise(self):
        odd = {"primaryAccession": "P44444", "genes": [{}]}
        self.check([odd, result("P02768", "ALB")], "ALB", "P02768")

    def test_the_first_primary_match_wins_when_two_claim_the_symbol(self):
        # Two reviewed human entries with the same primary symbol should not happen, but if UniProt
        # ever returns it, take its top-ranked one rather than the last seen.
        self.check([result("P00001", "DUP"), result("P00002", "DUP")], "DUP", "P00001")


class TestTheQueryAsksForWhatThePickerNeeds(unittest.TestCase):
    """The picker can only work if the search asks UniProt for gene names and for more than one hit.

    These read the scripts' own source, because the request is built inline in each and a silent
    revert to `size=1` or to `fields=accession` would make every test above pass while the bug came
    straight back.
    """

    def source(self, module):
        with open(module.__file__, encoding="utf-8") as handle:
            return handle.read()

    def test_both_scripts_ask_for_the_primary_gene_name(self):
        for module in (m4_recommend, probe_ligand_sources):
            with self.subTest(script=os.path.basename(module.__file__)):
                text = self.source(module)
                self.assertIn("gene_primary", text)
                self.assertNotIn('"size": 1,', text)
                self.assertNotIn("&size=1&", text)

    def test_the_page_does_the_same(self):
        # resolveAccession() moved to docs/app.js when the page was split on 2026-12-18.
        with open(os.path.join(ROOT, "docs", "app.js"), encoding="utf-8") as handle:
            page = handle.read()
        self.assertIn("fields=accession,gene_primary", page)
        self.assertNotIn("&format=json&size=1&fields=accession", page)
        # and it prefers the primary name rather than taking results[0]
        self.assertIn("primaryGene(r).toUpperCase()===q.toUpperCase()", page)

    def test_the_cache_name_changed_so_old_single_hit_answers_are_not_reused(self):
        # probe_ligand_sources caches each search on disk by name. Entries written under the old
        # name hold a size=1 answer picked the old way, so the new code must not read them.
        text = self.source(probe_ligand_sources)
        self.assertIn('"genesearch_" + q', text)
        self.assertNotIn('"search_" + q', text)


if __name__ == "__main__":
    unittest.main()
