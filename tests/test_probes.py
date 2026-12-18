"""Tests for chemical probes: the Chemical Probes Portal converter and the published section.

No network, and nothing here touches data/ or the Portal export.

Two things are pinned. First, the traps in the Portal's export, every one of them confirmed by
inspecting the file: a rating of 0.0 means unrated and must never ship as a score of zero, one row
can carry five targets, the target names line up position by position with the accessions, the
reference column holds no PMIDs, and row 1 is a citation banner. Each of those, read wrongly, puts
something false in front of a scientist rather than merely failing.

Second, what the published section may carry. These are someone else's expert ratings republished
under CC BY-SA 4.0, so the attribution has to travel with them, and a row that cannot be linked back
to the Portal is reported rather than shipped.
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
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import build_db                 # noqa: E402
import probes_from_portal as conv   # noqa: E402

# The export's own columns, in the order the file has them.
EXPORT_COLS = ["Probe name", "Rating in cell", "Rating in organism", "Number of Ratings", "Unsuitable",
               "URL", "Target name", "Target class", "Target subclass", "Published on", "Uniprot ID",
               "InChI key", "SMILES", "PAINS", "Toxicophore", "ChEMBL ID", "canSAR ID",
               "Reference (PMID)", "Mechanism of action", "Potency value", "Potency assay",
               "Potency value in cells", "Potency assay (cells)", "Potency in cells", "Organism",
               "Dose", "Control compound"]

BANNER = {"Probe name": "Please cite the Chemical Probes Portal"}


def export_row(name="EXAMPLE-1", **kw):
    row = dict.fromkeys(EXPORT_COLS, "")
    row.update({"Probe name": name, "URL": "https://www.chemicalprobes.org/" + name.lower(),
                "Unsuitable": "No", "Rating in cell": "3.5", "Rating in organism": "3.0",
                "Number of Ratings": "2", "Uniprot ID": "P00533", "Target name": "EGFR",
                "Target class": "Kinase", "Target subclass": "TK", "Mechanism of action": "Inhibitor",
                "PAINS": "No", "Toxicophore": "No"})
    row.update(kw)
    return row


class ConverterBase(unittest.TestCase):

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir, ignore_errors=True)

    def convert(self, rows, banner=True, **kw):
        path = os.path.join(self.dir, "ChemicalProbesPortal-11_20_2026.csv")
        with open(path, "w", newline="", encoding="utf-8") as h:
            w = csv.DictWriter(h, fieldnames=EXPORT_COLS)
            w.writeheader()
            if banner:
                w.writerow({**dict.fromkeys(EXPORT_COLS, ""), **BANNER})
            w.writerows(rows)
        return conv.convert(path, **kw)


class TestTheTrapsInTheExport(ConverterBase):

    def test_an_unrated_probe_is_blank_and_never_a_zero(self):
        """417 rows are 0.0 in cells with no reviews recorded. Shipping those as 0 would put an
        expert-reviewed compound at the bottom of a 0-4 scale, which is the one error here that
        actively misinforms rather than just looking wrong."""
        rows, _ = self.convert([export_row(**{"Rating in cell": "0.0", "Rating in organism": "0.0",
                                              "Number of Ratings": "0"})])
        self.assertEqual(rows[0]["rating_cell"], "")
        self.assertEqual(rows[0]["rating_organism"], "")
        self.assertEqual(rows[0]["n_ratings"], "0")

    def test_a_real_rating_survives(self):
        rows, _ = self.convert([export_row(**{"Rating in cell": "3.5", "Rating in organism": "4.0"})])
        self.assertEqual(rows[0]["rating_cell"], "3.5")
        self.assertEqual(rows[0]["rating_organism"], "4")

    def test_the_citation_banner_is_skipped(self):
        rows, notes = self.convert([export_row()])
        self.assertEqual(len(rows), 1)
        self.assertEqual(notes["citation banner skipped"], 1)

    def test_a_file_without_the_banner_keeps_every_row(self):
        rows, notes = self.convert([export_row("A"), export_row("B")], banner=False)
        self.assertEqual(len(rows), 2)
        self.assertNotIn("citation banner skipped", notes)

    def test_one_row_with_several_accessions_becomes_one_row_each(self):
        rows, _ = self.convert([export_row(**{
            "Uniprot ID": "P07333, P36888, P10721",
            "Target name": "CSF1R, FLT3, KIT",
            "Target class": "Kinase, Kinase, Kinase",
            "Target subclass": "TK, TK, TK"})])
        self.assertEqual([r["accession"] for r in rows], ["P07333", "P36888", "P10721"])
        self.assertEqual(len({r["probe_id"] for r in rows}), 1, "same compound throughout")

    def test_each_accession_keeps_its_own_target_name(self):
        """The target lists line up position by position with the accessions on all 1,027 targeted
        rows, so FLT3 must not be labelled CSF1R."""
        rows, _ = self.convert([export_row(**{
            "Uniprot ID": "P07333, P36888", "Target name": "CSF1R, FLT3",
            "Target class": "Kinase, Kinase", "Target subclass": "TK, PTK"})])
        self.assertEqual([(r["accession"], r["target_name"], r["target_subclass"]) for r in rows],
                         [("P07333", "CSF1R", "TK"), ("P36888", "FLT3", "PTK")])

    def test_target_lists_that_do_not_line_up_fall_back_to_the_distinct_values(self):
        rows, notes = self.convert([export_row(**{
            "Uniprot ID": "P07333, P36888", "Target name": "CSF1R", "Target class": "Kinase",
            "Target subclass": "TK"})])
        self.assertEqual(notes["rows where the target lists do not line up"], 1)
        self.assertEqual({r["target_name"] for r in rows}, {"CSF1R"})

    def test_potency_is_carried_verbatim_and_never_parsed(self):
        """`16 +/- 11 nM` and `0.5 nM, 0.6 nM, 1 nM` are both real values in the file. Turning
        either into one number would invent a precision the Portal did not state."""
        for text in ("16 ± 11 nM", "0.5 nM, 0.6 nM, 1 nM, 1.3 nM", "21.5 nM L858R/T790M; 303.3 nM WT"):
            rows, _ = self.convert([export_row(**{"Potency value": text})])
            self.assertEqual(rows[0]["potency"], text)

    def test_the_unsuitable_compounds_carry_no_target_and_are_kept_flagged(self):
        rows, notes = self.convert([export_row("JIB-04", **{
            "Unsuitable": "Yes", "Uniprot ID": "", "Target name": "", "Target class": "",
            "Target subclass": "", "Mechanism of action": ""})])
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["unsuitable"], "yes")
        self.assertEqual(rows[0]["accession"], "")
        self.assertEqual(notes["rows with no target"], 1)

    def test_unsuitable_compounds_can_be_dropped_outright(self):
        rows, notes = self.convert([export_row("JIB-04", **{"Unsuitable": "Yes", "Uniprot ID": ""}),
                                    export_row("GOOD-1")], keep_unsuitable=False)
        self.assertEqual([r["probe_name"] for r in rows], ["GOOD-1"])
        self.assertEqual(notes["unsuitable rows dropped"], 1)

    def test_probe_id_comes_from_the_portal_url_so_it_is_resolvable(self):
        rows, _ = self.convert([export_row("TDI-10229", **{"URL": "https://www.chemicalprobes.org/tdi-10229"})])
        self.assertEqual(rows[0]["probe_id"], "tdi-10229")

    def test_probe_id_for_an_unsuitable_compound_drops_the_folder(self):
        rows, _ = self.convert([export_row("JIB-04", **{
            "URL": "https://www.chemicalprobes.org/unsuitables/jib-04", "Unsuitable": "Yes",
            "Uniprot ID": ""})])
        self.assertEqual(rows[0]["probe_id"], "jib-04")


class TestTheReferenceColumn(unittest.TestCase):
    """`Reference (PMID)` holds no PMIDs at all: 803 cells are http URLs, about 227 are
    `www.doi.org/10...`, most hold several references, and five carry a typo in the host."""

    def test_a_doi_in_the_portals_own_form_becomes_a_link(self):
        link, bad = conv.reference_url("www.doi.org/10.1021/acs.jmedchem.7b00796")
        self.assertEqual(link, "https://doi.org/10.1021/acs.jmedchem.7b00796")
        self.assertEqual(bad, "")

    def test_a_cell_holding_several_references_keeps_all_of_them(self):
        link, bad = conv.reference_url(
            "www.doi.org/10.1021/acs.jmedchem.7b00796, https://pubmed.ncbi.nlm.nih.gov/28892380/")
        self.assertEqual(link.split("; "), ["https://doi.org/10.1021/acs.jmedchem.7b00796",
                                            "https://pubmed.ncbi.nlm.nih.gov/28892380/"])
        self.assertEqual(bad, "")

    def test_a_doi_containing_a_comma_is_not_split_in_half(self):
        """Splitting on every comma rather than on comma-space would cut a DOI that contains one."""
        link, _ = conv.reference_url("www.doi.org/10.1016/S1535-6108(04)00051-0")
        self.assertEqual(link, "https://doi.org/10.1016/S1535-6108(04)00051-0")

    def test_the_hand_typed_host_typos_still_resolve(self):
        for text, want in (
                ("www.doi/org/10.1021/ml400496h", "https://doi.org/10.1021/ml400496h"),
                ("www.di.org/10.1021/jm051106d", "https://doi.org/10.1021/jm051106d"),
                ("www.doi.org10.1038/nchembio.2538", "https://doi.org/10.1038/nchembio.2538"),
                ("www.doi.org/1158/1535-7163.MCT-09-0477",
                 "https://doi.org/10.1158/1535-7163.MCT-09-0477")):
            link, bad = conv.reference_url(text)
            self.assertEqual(link, want, text)
            self.assertEqual(bad, "", text)

    def test_a_bare_number_is_treated_as_a_pubmed_id(self):
        link, _ = conv.reference_url("28892380")
        self.assertEqual(link, "https://pubmed.ncbi.nlm.nih.gov/28892380/")

    def test_an_empty_cell_gives_nothing_rather_than_a_broken_link(self):
        self.assertEqual(conv.reference_url(""), ("", ""))

    def test_something_unrecognisable_is_reported_not_published(self):
        link, bad = conv.reference_url("see the supplementary information")
        self.assertEqual(link, "")
        self.assertEqual(bad, "see the supplementary information")

    def test_a_space_inside_the_link_means_it_is_text_that_merely_starts_like_a_url(self):
        """14 distinct cells carry one. Beginning with http is not the same as being a URL, and these
        published as dead links until the scheme check in tools/build_db.py turned them up: 28 of the
        686 probe shards were shipping one."""
        for text, want in (
                # The DOI is sitting right there, so it is recovered rather than lost.
                ("https://dx.doi.org/ 10.1039/d0ob00506a", "https://doi.org/10.1039/d0ob00506a"),
                ("https://dx.doi.org/ 10.1038/nature05415", "https://doi.org/10.1038/nature05415"),
                # Prose where a PMID goes. Nothing to recover, so it is reported, not published.
                ("https://pubmed.ncbi.nlm.nih.gov/Peer Reviewed at SGC", ""),
                ("https://pubmed.ncbi.nlm.nih.gov/not yet published", "")):
            with self.subTest(text=text):
                self.assertEqual(conv.one_reference(text), want)

    def test_junk_paired_with_a_real_doi_no_longer_hides_it(self):
        """Two cells pair prose with a working DOI. The build publishes the first reference only, so
        while the prose passed through it was the good link that never reached the page."""
        link, bad = conv.reference_url(
            "https://pubmed.ncbi.nlm.nih.gov/peer reviewed at SGC, "
            "https://dx.doi.org/10.6019/CHEMBL4630906")
        self.assertEqual(link, "https://dx.doi.org/10.6019/CHEMBL4630906")
        self.assertEqual(bad, "https://pubmed.ncbi.nlm.nih.gov/peer reviewed at SGC")

    def test_a_url_the_portal_got_right_is_still_passed_through_untouched(self):
        """The guard above must not start rewriting the 803 cells that were already links."""
        for text in ("https://pubmed.ncbi.nlm.nih.gov/28892380/",
                     "http://dx.doi.org/10.1038/nature05415",
                     "https://www.science.org/doi/10.1126/sciadv.abi6696"):
            with self.subTest(text=text):
                self.assertEqual(conv.one_reference(text), text)


class TestTheEffectMapping(unittest.TestCase):
    """The Portal's mechanisms have to reach the three directions the page already offers, and
    Degradation is the one that matters most: before this it had no compound-level content at all."""

    def test_inhibition(self):
        for text in ("Inhibitor", "Covalent Inhibitor", "Antagonist"):
            self.assertEqual(conv.effect_of(text), "inhibition", text)

    def test_activation(self):
        for text in ("Agonist", "Activator"):
            self.assertEqual(conv.effect_of(text), "activation", text)

    def test_degradation_covers_both_spellings_of_molecular_glue(self):
        for text in ("Degrader (PROTAC)", "Molecular Glue", "Molecular Glues"):
            self.assertEqual(conv.effect_of(text), "degradation", text)

    def test_a_mechanism_with_no_direction_claims_none(self):
        for text in ("Modulator", "Other", ""):
            self.assertEqual(conv.effect_of(text), "")

    def test_a_multi_valued_cell_takes_the_half_that_names_a_direction(self):
        self.assertEqual(conv.effect_of("Modulator, Molecular Glues"), "degradation")

    def test_an_unknown_mechanism_claims_no_direction(self):
        self.assertEqual(conv.effect_of("Allosteric potentiator"), "")

    def test_the_measure_spacing_is_closed_up(self):
        self.assertEqual(conv.measure("IC 50, EC 50"), "IC50, EC50")
        self.assertEqual(conv.measure("IC50, DC50"), "IC50, DC50")
        self.assertEqual(conv.measure(""), "")


class PublishBase(unittest.TestCase):

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir, ignore_errors=True)
        self.path = os.path.join(self.dir, "probes.csv")
        self.real = build_db.PROBES
        build_db.PROBES = self.path
        self.addCleanup(setattr, build_db, "PROBES", self.real)
        build_db.WARNINGS[:] = []
        build_db.ERRORS[:] = []
        self.addCleanup(lambda: (build_db.WARNINGS.clear(), build_db.ERRORS.clear()))

    def publish(self, rows):
        with open(self.path, "w", newline="", encoding="utf-8") as h:
            w = csv.DictWriter(h, fieldnames=conv.COLUMNS, extrasaction="ignore")
            w.writeheader()
            w.writerows([{**dict.fromkeys(conv.COLUMNS, ""), **r} for r in rows])
        return build_db.probes()


def pr(**kw):
    row = {"probe_id": "p1", "probe_name": "Example-1", "gene": "EGFR", "accession": "P00533",
           "url": "https://www.chemicalprobes.org/example-1", "mechanism": "Inhibitor",
           "effect": "inhibition", "rating_cell": "3.5", "rating_organism": "3",
           "n_ratings": "2", "target_name": "EGFR"}
    row.update(kw)
    return row


class TestWhatGetsPublished(PublishBase):

    def test_probes_are_grouped_by_gene(self):
        out = self.publish([pr(), pr(probe_id="p2", probe_name="Other", gene="JAK2", accession="O60674")])
        self.assertEqual(sorted(out), ["EGFR", "JAK2"])
        self.assertEqual(out["EGFR"][0]["name"], "Example-1")

    def test_the_best_rated_in_cells_comes_first_and_unrated_comes_last(self):
        out = self.publish([pr(probe_id="a", probe_name="Low", rating_cell="2"),
                            pr(probe_id="b", probe_name="Unrated", rating_cell="", rating_organism=""),
                            pr(probe_id="c", probe_name="High", rating_cell="4")])
        self.assertEqual([p["name"] for p in out["EGFR"]], ["High", "Low", "Unrated"])

    def test_an_unrated_probe_is_null_not_zero(self):
        out = self.publish([pr(rating_cell="", rating_organism="")])
        self.assertIsNone(out["EGFR"][0]["rating_cell"])
        self.assertIsNone(out["EGFR"][0]["rating_organism"])

    def test_a_probe_with_no_gene_is_keyed_by_its_accession_so_it_is_still_reachable(self):
        """The page keys a protein as its gene symbol or, failing that, its accession. 10 of the
        Portal's 686 accessions have no cached UniProt entry to take a symbol from."""
        out = self.publish([pr(gene="", accession="Q9XYZ1")])
        self.assertEqual(list(out), ["Q9XYZ1"])

    def test_a_probe_with_neither_gene_nor_accession_is_left_out(self):
        out = self.publish([pr(gene="", accession="", unsuitable="yes")])
        self.assertEqual(out, {})

    def test_free_text_is_flattened_and_cut(self):
        """35 potency_assay values contain a newline and the longest runs to 992 characters."""
        out = self.publish([pr(potency_assay="Kinase assay\nwith  ATP at Km" + " x" * 300)])
        text = out["EGFR"][0]["potency_assay"]
        self.assertNotIn("\n", text)
        self.assertIn("Kinase assay with ATP at Km", text)
        self.assertLessEqual(len(text), build_db.PROBE_TEXT_MAX + 1)
        self.assertTrue(text.endswith("…"))

    def test_the_flags_are_booleans_or_absent(self):
        out = self.publish([pr(pains="yes", toxicophore="")])
        self.assertIs(out["EGFR"][0]["pains"], True)
        self.assertIsNone(out["EGFR"][0]["toxicophore"])

    def test_only_the_first_reference_is_published(self):
        out = self.publish([pr(reference_url="https://doi.org/10.1/a; https://doi.org/10.1/b")])
        self.assertEqual(out["EGFR"][0]["reference_url"], "https://doi.org/10.1/a")

    def test_a_clone_without_the_table_builds_and_shows_nothing(self):
        build_db.PROBES = os.path.join(self.dir, "absent.csv")
        self.assertEqual(build_db.probes(), {})
        self.assertEqual(build_db.WARNINGS, [])


class TestWhatItRefuses(PublishBase):

    def test_a_probe_that_cannot_be_linked_is_reported_and_dropped(self):
        """Without a link the reader cannot check whose rating this is, which is the whole point of
        showing it."""
        out = self.publish([pr(url=""), pr(probe_id="p2", probe_name="Fine")])
        self.assertEqual([p["name"] for p in out["EGFR"]], ["Fine"])
        self.assertTrue(any("is not an http:// or https:// URL" in w for w in build_db.WARNINGS))

    def test_a_rating_above_the_scale_is_reported_and_shown_as_unrated(self):
        out = self.publish([pr(rating_cell="7")])
        self.assertIsNone(out["EGFR"][0]["rating_cell"])
        self.assertTrue(any("outside the Portal's 0-4 scale" in w for w in build_db.WARNINGS))

    def test_a_rating_that_is_not_a_number_is_reported_and_shown_as_unrated(self):
        out = self.publish([pr(rating_cell="good")])
        self.assertIsNone(out["EGFR"][0]["rating_cell"])
        self.assertTrue(any("is not a number" in w for w in build_db.WARNINGS))

    def test_an_unknown_effect_is_reported_and_shown_under_every_direction(self):
        out = self.publish([pr(effect="potentiation")])
        self.assertIsNone(out["EGFR"][0]["effect"])
        self.assertTrue(any("is not one of" in w for w in build_db.WARNINGS))

    def test_nothing_here_is_ever_an_error_that_stops_the_build(self):
        """A generated table must not be able to take the site down."""
        self.publish([pr(url="", rating_cell="9", effect="nonsense")])
        self.assertEqual(build_db.ERRORS, [])


class TestTheShippedFile(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        with open(os.path.join(ROOT, "docs", "assay_db.json"), encoding="utf-8") as h:
            cls.db = json.load(h)
        # The probes moved out of assay_db.json into one file per gene under docs/probes/ (727 KB of
        # the 2,076 KB first fetch, read only after a lookup). Everything below asks the same
        # questions of the same data; only where it is read from changed.
        cls.index = cls.db.get("probe_index", {})
        folder = os.path.join(ROOT, "docs", cls.index.get("dir", "probes"))
        cls.probes = {}
        for gene in cls.index.get("genes", []):
            path = os.path.join(folder, gene + ".json")
            if os.path.exists(path):
                with open(path, encoding="utf-8") as h:
                    cls.probes[gene] = json.load(h)["rows"]

    def test_the_index_is_present(self):
        self.assertTrue(self.index.get("genes"), "docs/assay_db.json carries no probe_index")

    def test_every_gene_in_the_index_has_a_shard(self):
        missing = [g for g in self.index.get("genes", []) if g not in self.probes]
        self.assertEqual(missing, [], "probe_index names %d gene(s) with no file under docs/%s: %s"
                         % (len(missing), self.index.get("dir", "probes"), missing[:5]))

    def test_the_section_is_present(self):
        self.assertTrue(self.probes, "no probe shards were loaded from docs/probes/")

    def test_the_counts_in_meta_match_the_section(self):
        counts = self.db["meta"]["counts"]
        self.assertEqual(counts["probe_genes"], len(self.probes))
        self.assertEqual(counts["probes"], len({p["id"] for ps in self.probes.values() for p in ps}))

    def test_every_probe_has_a_name_and_a_link_to_the_portal(self):
        for gene, found in self.probes.items():
            for p in found:
                self.assertTrue(p["name"], gene)
                self.assertTrue(p["url"].startswith("https://www.chemicalprobes.org/"), gene)

    def test_no_probe_is_published_with_a_zero_rating(self):
        for gene, found in self.probes.items():
            for p in found:
                for key in ("rating_cell", "rating_organism"):
                    self.assertNotEqual(p[key], 0, "%s %s" % (gene, p["id"]))
                    if p[key] is not None:
                        self.assertTrue(0 < p[key] <= 4, "%s %s %s" % (gene, p["id"], p[key]))

    def test_every_gene_key_is_upper_case_as_the_page_keys_proteins(self):
        for gene in self.probes:
            self.assertEqual(gene, gene.upper())

    def test_the_attribution_the_licence_asks_for_is_published(self):
        """These are someone else's expert ratings under CC BY-SA 4.0. The credit has to reach the
        page, not just the README, so the person reading a rating knows whose it is."""
        entry = next((a for a in self.db["config"].get("attribution", []) if a["covers"] == "probes"), None)
        self.assertIsNotNone(entry, "config.attribution has no entry covering probes")
        for key in ("name", "url", "licence", "licence_url", "citation", "citation_url"):
            self.assertTrue(entry.get(key), key)
        self.assertIn("chemicalprobes.org", entry["url"])

    def test_the_degradation_mode_now_has_compound_content(self):
        """Degradation reached only three assay rows and no compounds before this."""
        n = sum(1 for ps in self.probes.values() for p in ps if p["effect"] == "degradation")
        self.assertGreater(n, 50, "degradation should carry the Portal's PROTACs and molecular glues")

    def test_a_probes_effect_is_one_the_page_offers(self):
        for gene, found in self.probes.items():
            for p in found:
                self.assertIn(p["effect"], (None, "inhibition", "activation", "degradation"),
                              "%s %s" % (gene, p["id"]))


if __name__ == "__main__":
    unittest.main()
