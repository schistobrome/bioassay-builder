"""
Small offline tests for the pipeline (synthetic data only, no internet, nothing in build_cache/ is touched).

Run from the repo folder:
    py -m unittest discover -s tests -v

Each test builds a tiny fake cache in a temporary folder, points the scripts at it, and checks the result.
"""
import argparse
import csv
import json
import os
import shutil
import sys
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))

import build_database as bd          # noqa: E402
import target_subject as tsub        # noqa: E402


def write_json(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(data, handle)


def read_csv(path):
    with open(path, newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def camp(key, f=("Kinase activity",), t=(), e="inhibition", x="cell-free"):
    return {"c": key, "f": list(f), "t": list(t), "e": e, "x": x, "r": ["unspecified"]}


ASSAYS = [
    {"entry_id": "K1", "classes": "protein_kinase", "scope": "cell-free", "evidence_labels": "Kinase activity",
     "readouts": "TR-FRET; luminescence"},
    {"entry_id": "K2", "classes": "protein_kinase", "scope": "cell-based", "evidence_labels": "Kinase activity",
     "readouts": "cellular phosphorylation"},
    {"entry_id": "G1", "classes": "generic", "scope": "cell-free", "evidence_labels": "", "readouts": "DSF"},
]

# The readout gap rule judges coverage with data/readout_labels.csv, so the fixture needs one too. These
# are the real patterns for the labels these tests use, copied from that file: without them every
# technology comes back "cannot judge" and the test asserts nothing about coverage.
LABELS = [
    {"label": "Thermal shift (DSF)", "pattern": r"(?<!cellular )thermal[ -]shift|\bdsf\b", "notes": ""},
    {"label": "Radiometric", "pattern": r"radiometric|radiolabel|\[(3h|32p|33p|35s)\]|scintillation|tritiat|rubidium",
     "notes": ""},
    {"label": "TR-FRET / HTRF", "pattern": r"tr-?fret|htrf", "notes": ""},
]


class FakeCache(unittest.TestCase):
    """Points build_database.py at an empty temporary folder for each test."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="bd_test_")
        self.saved = {k: getattr(bd, k) for k in ("CACHE", "OUTDIR", "SUMMARY", "SUMMARY_BDB", "PLATES_DIR",
                                                   "CONDS_DIR", "DATA")}
        bd.CACHE = os.path.join(self.tmp, "build_cache")
        bd.OUTDIR = os.path.join(self.tmp, "build_output")
        bd.SUMMARY = os.path.join(bd.CACHE, "summary")
        bd.SUMMARY_BDB = os.path.join(bd.CACHE, "summary_bdb")
        bd.PLATES_DIR = os.path.join(bd.CACHE, "plates")
        bd.CONDS_DIR = os.path.join(bd.CACHE, "conditions")
        bd.DATA = os.path.join(self.tmp, "data")
        for d in (bd.SUMMARY, bd.OUTDIR, bd.DATA):
            os.makedirs(d, exist_ok=True)
        bd.write_csv(os.path.join(bd.DATA, "readout_labels.csv"), LABELS,
                     ["label", "pattern", "notes"])

    def tearDown(self):
        for k, v in self.saved.items():
            setattr(bd, k, v)
        shutil.rmtree(self.tmp, ignore_errors=True)

    def summary(self, acc, gene, campaigns, classes=("protein_kinase",)):
        write_json(os.path.join(bd.SUMMARY, acc + ".json"),
                   {"acc": acc, "gene": gene, "scope": gene, "classes": list(classes),
                    "n_campaigns": len(campaigns), "campaigns": campaigns})

    def run_aggregate(self, assays=None, **flags):
        args = argparse.Namespace(min_readout=2, suggest_min=1, no_bindingdb=False, **flags)
        return bd.aggregate(args, ASSAYS if assays is None else assays, [], "2026-01-01")

    def usage(self):
        return read_csv(os.path.join(bd.OUTDIR, "usage_stats.generated.csv"))


# ---------------------------------------------------------------------------------------------- campaign identity

class TestCampaignIdentity(unittest.TestCase):

    def test_chembl_copy_joins_pubchem_original(self):
        records = [
            {"id": "pubchem:100", "source": "PubChem/NCGC", "campaign": "pc:100", "pubchem_aid": "100",
             "function_labels": "Kinase activity", "technology_labels": "", "effect": "inhibition", "context": "cell-free"},
            {"id": "chembl:CHEMBL1", "source": "ChEMBL", "campaign": "doc:D9", "pubchem_aid": "100",
             "function_labels": "", "technology_labels": "TR-FRET", "effect": "unspecified", "context": "cell-free"},
            {"id": "chembl:CHEMBL2", "source": "ChEMBL", "campaign": "doc:D5", "pubchem_aid": "",
             "function_labels": "Kinase activity", "technology_labels": "", "effect": "activation", "context": "cell-based"},
        ]
        campaigns, merged = bd.dedupe_campaigns(records)
        self.assertEqual(merged, 1)
        by_key = {c["c"]: c for c in campaigns}
        self.assertEqual(sorted(by_key), ["doc:D5", "pc:100"])
        self.assertEqual(by_key["pc:100"]["t"], ["TR-FRET"])           # labels from both copies are pooled
        self.assertEqual(by_key["pc:100"]["e"], "inhibition")           # unspecified does not dilute a direction
        self.assertEqual(by_key["doc:D5"]["x"], "cell-based")

    def test_merge_effect(self):
        self.assertEqual(bd.merge_effect(["inhibition", "unspecified"]), "inhibition")
        self.assertEqual(bd.merge_effect(["inhibition", "activation"]), "mixed")
        self.assertEqual(bd.merge_effect(["unspecified", ""]), "unspecified")    # a blank is not a direction
        self.assertEqual(bd.merge_effect([]), "unspecified")

    def test_effect_subset(self):
        cs = [camp("a", e="inhibition"), camp("b", e="activation"), camp("c", e="mixed"), camp("d", e="unspecified")]
        self.assertEqual([c["c"] for c in bd.effect_subset(cs, "inhibition")], ["a", "c", "d"])
        self.assertEqual([c["c"] for c in bd.effect_subset(cs, "activation")], ["b", "c"])
        self.assertEqual([c["c"] for c in bd.effect_subset(cs, "inhibition_labeled")], ["a", "c"])
        self.assertEqual([c["c"] for c in bd.effect_subset(cs, "activation_with_unspecified")], ["b", "c", "d"])

    def test_canonical_patent_keys(self):
        self.assertEqual(bd.canonical_campaign("patent:US9023767B2"), "patent:US9023767")
        self.assertEqual(bd.canonical_campaign("patent:US9023767"), "patent:US9023767")
        self.assertEqual(bd.canonical_campaign("patent:US20240368106A1"), "patent:US20240368106")
        self.assertEqual(bd.canonical_campaign("patent:WO2012123456"), "patent:WO2012123456")
        self.assertEqual(bd.canonical_campaign("doc:CHEMBL1"), "doc:CHEMBL1")
        self.assertEqual(bd.canonical_campaign("doc:CHEMBL1", {"doc:CHEMBL1": "patent:US1234567"}), "patent:US1234567")


# ---------------------------------------------------------------------------------------------- text extraction

class TestTextExtraction(unittest.TestCase):

    def test_plates(self):
        self.assertEqual(bd.plates_in("Assays were run in 384-well plates."), ["384"])
        self.assertEqual(bd.plates_in("1536 well format; compounds from a 384-well source plate"), ["1536"])
        self.assertEqual(bd.plates_in("cells seeded in 96 well microtiter plates and 6-well dishes"), ["96", "low"])
        self.assertEqual(bd.plates_in("IC50 of 384 nM"), [])
        self.assertEqual(bd.plates_in("compound plates (384-well) were stamped into 1536-well assay plates"), ["1536"])

    def test_conditions(self):
        text = ("Reactions in 50 mM HEPES pH 7.5, 10 mM MgCl2, 1 mM DTT, 0.01% Tween-20, 0.1% BSA, 10 uM ATP, "
                "1% DMSO final, incubated for 60 min at room temperature; final volume 10 uL.")
        c = bd.conditions_in(text)
        self.assertEqual(c["ph"], 7.5)
        self.assertEqual(c["mgcl2_mm"], 10.0)
        self.assertEqual(c["atp_um"], 10.0)
        self.assertEqual(c["dmso_pct"], 1.0)
        self.assertEqual(c["bsa_pct"], 0.1)
        self.assertEqual(c["incubation_min"], 60.0)
        self.assertEqual(c["volume_ul"], 10.0)
        self.assertEqual(c["temperature"], ["room temperature"])
        self.assertEqual(c["buffer"], ["HEPES"])
        self.assertEqual(c["detergent"], ["Tween-20"])
        self.assertEqual(c["reducing_agent"], ["DTT"])

    def test_conditions_rejects_implausible(self):
        c = bd.conditions_in("Compounds dissolved in 100% DMSO. ATP 1 mM. Incubated 2 h at 37 C. pH 14")
        self.assertNotIn("dmso_pct", c)                      # 100 % is the stock, not the assay
        self.assertEqual(c["atp_um"], 1000.0)
        self.assertEqual(c["incubation_min"], 120.0)
        self.assertEqual(c["temperature"], ["37 C"])
        self.assertNotIn("ph", c)


# ---------------------------------------------------------------------------------------------- aggregate

class TestAggregate(FakeCache):

    def test_gene_rows_and_cell_scope(self):
        self.summary("P1", "KIN1", [
            camp("doc:D1", t=["TR-FRET"]),
            camp("pc:100", t=["TR-FRET"], e="unspecified"),
            camp("pc:101", t=["Luminescence"], e="activation"),
            camp("doc:D2", e="inhibition", x="cell-based"),
        ])
        res = self.run_aggregate()
        rows = self.usage()
        top = {(r["entry_id"], r["effect"]): r for r in rows if r["scope_type"] == "gene" and not r["readout"]}
        k1 = top[("K1", "inhibition")]
        self.assertEqual((k1["n_campaigns_total"], k1["n_campaigns_classifiable"], k1["n_campaigns_using"]),
                         ("3", "3", "2"))                   # the cell-based campaign is not counted for a cell-free entry
        k2 = top[("K2", "inhibition")]
        self.assertEqual(k2["n_campaigns_using"], "1")
        self.assertEqual(top[("K1", "activation")]["n_campaigns_using"], "1")
        self.assertEqual(top[("K1", "inhibition_labeled")]["n_campaigns_total"], "2")            # pc:100 (unspecified) left out
        self.assertEqual(top[("K1", "activation_with_unspecified")]["n_campaigns_total"], "2")
        ids = [r["stat_id"] for r in rows]
        self.assertEqual(len(ids), len(set(ids)))                                                # no stat_id collisions
        tr = [r for r in rows if r["entry_id"] == "K1" and r["effect"] == "inhibition" and r["readout"] == "TR-FRET"
              and r["scope_type"] == "gene"]
        self.assertEqual((tr[0]["n_campaigns_classifiable"], tr[0]["n_campaigns_using"]), ("2", "2"))
        self.assertEqual(res["entries_without_evidence_labels"], ["G1"])
        cls = [r for r in rows if r["scope_type"] == "function_class" and r["entry_id"] == "K1"
               and r["effect"] == "inhibition" and not r["readout"]]
        self.assertEqual(cls[0]["n_campaigns_using"], "2")

    def suggestions(self):
        return {r["technology"]: r
                for r in read_csv(os.path.join(bd.OUTDIR, "readout_suggestions.csv"))}

    def test_generic_entries_cover_readout_suggestions(self):
        self.summary("P1", "KIN1", [camp("doc:D1", t=["Thermal shift (DSF)"]), camp("doc:D2", t=["Radiometric"])])
        self.run_aggregate()
        sug = self.suggestions()
        self.assertEqual(sug["Thermal shift (DSF)"]["suggestion"], "covered")           # G1 (generic) lists DSF
        self.assertEqual(sug["Thermal shift (DSF)"]["playbook_entries_listing_it"], "G1")
        self.assertEqual(sug["Radiometric"]["suggestion"], "NOT in any playbook readout list for this class")

    def test_coverage_is_judged_by_the_label_patterns_not_by_the_words(self):
        """The entry says "Radiolabeled substrate uptake"; the technology is called "Radiometric".

        The rule used to look for a contiguous substring of the technology's own name, so an entry
        that plainly runs the assay in different words was not credited with it. That is how
        gpcr / Radioligand binding came to be reported as a gap against GPCR6, whose name is
        "Ligand binding on membranes (radioligand or fluorescent ligand)", on 4,303 campaigns.
        data/readout_labels.csv is what maps the prose to the label; the page's readShare and
        screening_from_pubchem.py already use it, and now so does this.
        """
        one = [{"entry_id": "T9", "classes": "protein_kinase", "scope": "cell-free",
                "evidence_labels": "Kinase activity", "readouts": "Radiolabeled substrate uptake"}]
        self.summary("P1", "KIN1", [camp("doc:D1", t=["Radiometric"])])
        self.run_aggregate(assays=one)
        row = self.suggestions()["Radiometric"]
        self.assertEqual(row["suggestion"], "covered")
        self.assertEqual(row["playbook_entries_listing_it"], "T9")

    def test_a_technology_with_no_label_row_is_not_called_a_gap(self):
        """Saying "not in the playbook" would be a claim the data cannot support.

        build_db.py already warns when a technology term has no row in data/readout_labels.csv, so
        reporting a gap here would contradict it. The row says it cannot be judged instead.
        """
        self.summary("P1", "KIN1", [camp("doc:D1", t=["Haunted resonance imaging"])])
        self.run_aggregate()
        row = self.suggestions()["Haunted resonance imaging"]
        self.assertEqual(row["suggestion"],
                         "cannot judge: no data/readout_labels.csv row for this technology")
        self.assertEqual(row["playbook_entries_listing_it"], "")

    def test_class_rows_count_a_shared_campaign_once(self):
        self.summary("P1", "KIN1", [camp("pc:100"), camp("doc:D1")])
        self.summary("P2", "KIN2", [camp("pc:100"), camp("doc:D3")])
        self.run_aggregate()
        cls = [r for r in self.usage() if r["scope_type"] == "function_class" and r["entry_id"] == "K1"
               and r["effect"] == "inhibition" and not r["readout"]]
        self.assertEqual(cls[0]["n_campaigns_total"], "3")

    def test_patent_copies_are_one_campaign(self):
        """A PubChem patent deposit (key with kind code) and the BindingDB row for the same patent are one campaign."""
        self.summary("P1", "KIN1", [camp("patent:US9023767B2"), camp("doc:D1")])
        write_json(os.path.join(bd.SUMMARY_BDB, "P1.json"),
                   {"acc": "P1", "campaigns": [camp("patent:US9023767", t=["TR-FRET"]), camp("pmid:55")]})
        self.run_aggregate()
        top = [r for r in self.usage() if r["scope_type"] == "gene" and r["entry_id"] == "K1"
               and r["effect"] == "inhibition" and not r["readout"]]
        self.assertEqual(top[0]["n_campaigns_total"], "3")       # not 4

    def test_bindingdb_alias_joins_chembl_document(self):
        """BindingDB tells us which ChEMBL document is the same patent; the three copies collapse to one."""
        self.summary("P1", "KIN1", [camp("patent:US1111111B2"), camp("doc:CHEMBL7"), camp("doc:D1")])
        write_json(os.path.join(bd.SUMMARY_BDB, "P1.json"),
                   {"acc": "P1", "campaigns": [camp("patent:US1111111")],
                    "aliases": {"doc:CHEMBL7": "patent:US1111111"}})
        self.run_aggregate()
        top = [r for r in self.usage() if r["scope_type"] == "gene" and r["entry_id"] == "K1"
               and r["effect"] == "inhibition" and not r["readout"]]
        self.assertEqual(top[0]["n_campaigns_total"], "2")
        effect = read_csv(os.path.join(bd.OUTDIR, "effect_by_gene.csv"))
        self.assertEqual(effect[0]["n_campaigns"], "2")

    def test_no_bindingdb_flag_ignores_aliases(self):
        self.summary("P1", "KIN1", [camp("doc:CHEMBL7"), camp("doc:D1")])
        write_json(os.path.join(bd.SUMMARY_BDB, "P1.json"),
                   {"acc": "P1", "campaigns": [camp("patent:US1111111")], "aliases": {"doc:CHEMBL7": "patent:US1111111"}})
        args = argparse.Namespace(min_readout=2, suggest_min=1, no_bindingdb=True)
        bd.aggregate(args, ASSAYS, [], "2026-01-01")
        top = [r for r in self.usage() if r["scope_type"] == "gene" and r["entry_id"] == "K1"
               and r["effect"] == "inhibition" and not r["readout"]]
        self.assertEqual(top[0]["n_campaigns_total"], "2")

    def test_plates_attach_to_original_key(self):
        self.summary("P1", "KIN1", [camp("patent:US1111111B2"), camp("doc:D1"), camp("doc:D2"), camp("doc:D3"),
                                    camp("doc:D4")])
        write_json(os.path.join(bd.PLATES_DIR, "P1.json"),
                   {"campaigns": {"patent:US1111111B2": ["384"], "doc:D1": ["384"], "doc:D2": ["1536"]}})
        self.run_aggregate()
        plates = {r["readout"]: r for r in self.usage() if r["scope_type"] == "gene" and r["entry_id"] == "K1"
                  and r["effect"] == "inhibition" and r["readout"].startswith("plate:")}
        self.assertEqual(plates["plate:384"]["n_campaigns_using"], "2")
        self.assertEqual(plates["plate:384"]["n_campaigns_classifiable"], "3")


# ------------------------------------------------------------------- how much of a gap a visitor would miss

# A second class, so a protein can hold two. Its entry names the radiometric assay in its own words,
# which the Radiometric pattern matches on "scintillation".
TWO_CLASS_ASSAYS = ASSAYS + [
    {"entry_id": "X1", "classes": "transporter", "scope": "cell-free", "evidence_labels": "Kinase activity",
     "readouts": "scintillation counting"},
]


class TestWhatAVisitorWouldActuallyMiss(FakeCache):
    """readout_suggestions.csv says whether a class lists a technology. That is true and not the whole
    question, because nobody looks at a class: they look at a protein, and they see the entries of every
    class it holds. A technology this class omits may still be on screen through another class, or the
    campaign that used it may carry a second readout that is listed. Each row carries that split so the
    queue can be read for what is actually invisible."""

    def all_rows(self):
        return read_csv(os.path.join(bd.OUTDIR, "readout_suggestions.csv"))

    def rows(self):
        """Keyed by class and technology, which is unique in every test here but one: a campaign with two
        function labels produces two rows that differ only in the function, and that test reads the list."""
        return {(r["class_id"], r["technology"]): r for r in self.all_rows()}

    def test_another_class_of_the_same_protein_showing_it_is_not_something_a_visitor_misses(self):
        self.summary("P1", "KIN1", [camp("doc:D1", t=["Radiometric"])],
                     classes=("protein_kinase", "transporter"))
        self.run_aggregate(assays=TWO_CLASS_ASSAYS)
        row = self.rows()[("protein_kinase", "Radiometric")]
        self.assertEqual(row["suggestion"], "NOT in any playbook readout list for this class")
        self.assertEqual(row["shown_via_another_class"], "1")
        self.assertEqual(row["this_label_alone"], "0")
        self.assertEqual(row["classes_showing_it_instead"], "transporter (1)")

    def test_a_campaign_that_also_used_a_listed_readout_is_riding_with_it(self):
        """The campaign is on screen under the readout the class does list, so the technology missing
        from the playbook costs the visitor nothing on this campaign."""
        self.summary("P1", "KIN1", [camp("doc:D1", t=["Radiometric", "TR-FRET / HTRF"])])
        self.run_aggregate()
        row = self.rows()[("protein_kinase", "Radiometric")]
        self.assertEqual(row["riding_with_a_covered_label"], "1")
        self.assertEqual(row["this_label_alone"], "0")
        self.assertEqual(row["covered_labels_it_rides_with"], "TR-FRET / HTRF (1)")

    def test_the_residue_is_the_campaigns_nothing_else_shows(self):
        self.summary("P1", "KIN1", [camp("doc:D1", t=["Radiometric"])])
        res = self.run_aggregate()
        row = self.rows()[("protein_kinase", "Radiometric")]
        self.assertEqual(row["this_label_alone"], "1")
        self.assertEqual(row["shown_via_another_class"], "0")
        self.assertEqual(row["riding_with_a_covered_label"], "0")
        self.assertEqual(row["classes_showing_it_instead"], "")
        self.assertEqual(row["covered_labels_it_rides_with"], "")
        self.assertEqual((res["suggestions_unseen"], res["unseen_campaigns"]), (1, 1))

    def test_the_three_add_up_to_the_protein_campaigns_counted(self):
        self.summary("P1", "KIN1", [camp("doc:D1", t=["Radiometric"]),
                                    camp("doc:D2", t=["Radiometric", "TR-FRET / HTRF"])],
                     classes=("protein_kinase", "transporter"))
        self.summary("P2", "KIN2", [camp("doc:D3", t=["Radiometric"])])
        self.run_aggregate(assays=TWO_CLASS_ASSAYS)
        row = self.rows()[("protein_kinase", "Radiometric")]
        parts = [int(row[k]) for k in ("shown_via_another_class", "riding_with_a_covered_label",
                                       "this_label_alone")]
        self.assertEqual([2, 0, 1], parts)        # KIN1's two ride on transporter; KIN2 has no second class
        self.assertEqual(int(row["protein_campaigns"]), sum(parts))

    def test_a_campaign_shared_by_two_proteins_is_two_protein_campaigns(self):
        """n_campaigns beside it counts that campaign once, because the class saw one campaign. The split
        is in protein-campaigns because it is the protein a visitor arrives with, and the same campaign is
        missing from the page twice. The two columns are different units and the header says so."""
        self.summary("P1", "KIN1", [camp("pc:100", t=["Radiometric"])])
        self.summary("P2", "KIN2", [camp("pc:100", t=["Radiometric"])])
        self.run_aggregate()
        row = self.rows()[("protein_kinase", "Radiometric")]
        self.assertEqual(row["n_campaigns"], "1")
        self.assertEqual(row["protein_campaigns"], "2")
        self.assertEqual(row["this_label_alone"], "2")

    def test_two_function_labels_make_two_rows_but_not_two_campaigns(self):
        """Each row is a real queue item and counts the campaign, so the rows cannot simply be summed.
        The headline figure is counted per class and technology, which is why it is not 2 here."""
        self.summary("P1", "KIN1", [camp("doc:D1", f=["Kinase activity", "Hydrolase activity"],
                                         t=["Radiometric"])])
        res = self.run_aggregate()
        both = [r for r in self.all_rows() if r["technology"] == "Radiometric"]
        self.assertEqual(2, len(both))
        self.assertEqual({"Kinase activity", "Hydrolase activity"},
                         {r["function_label"] for r in both})
        self.assertEqual(["1", "1"], sorted(r["this_label_alone"] for r in both))
        self.assertEqual((2, 1), (res["suggestions_unseen"], res["unseen_campaigns"]))

    def test_a_covered_row_is_left_blank_rather_than_counted_as_nothing_missing(self):
        """Zeros would read as a measurement. There is nothing to miss, which is a different statement."""
        self.summary("P1", "KIN1", [camp("doc:D1", t=["Thermal shift (DSF)"])])
        self.run_aggregate()
        row = self.rows()[("protein_kinase", "Thermal shift (DSF)")]
        self.assertEqual(row["suggestion"], "covered")
        for col in ("protein_campaigns", "shown_via_another_class", "riding_with_a_covered_label",
                    "this_label_alone", "classes_showing_it_instead", "covered_labels_it_rides_with"):
            self.assertEqual("", row[col], col)

    def test_a_technology_with_no_label_row_is_left_blank_too(self):
        """Its coverage is unknown, so whether anything shows it is unknown as well."""
        self.summary("P1", "KIN1", [camp("doc:D1", t=["Haunted resonance imaging"])])
        res = self.run_aggregate()
        row = self.rows()[("protein_kinase", "Haunted resonance imaging")]
        self.assertTrue(row["suggestion"].startswith("cannot judge"))
        self.assertEqual("", row["this_label_alone"])
        self.assertEqual((0, 0), (res["suggestions_unseen"], res["unseen_campaigns"]))

    def test_an_unjudgeable_second_readout_does_not_count_as_covering_the_campaign(self):
        """It might be listed somewhere, but nothing in the data says so. Counting it as cover would
        shrink the queue on a guess; counting it as absent overstates the residue instead, which is the
        direction that cannot hide work."""
        self.summary("P1", "KIN1", [camp("doc:D1", t=["Radiometric", "Haunted resonance imaging"])])
        self.run_aggregate()
        row = self.rows()[("protein_kinase", "Radiometric")]
        self.assertEqual(row["this_label_alone"], "1")
        self.assertEqual(row["riding_with_a_covered_label"], "0")


class TestBindingDBAliases(unittest.TestCase):

    def test_one_to_one_text_match(self):
        import bindingdb_label as bdl
        long_a = "Kinase Assay: The inhibitory activity of the compounds against JAK1 was measured by HTRF in 384-well plates"
        long_b = "Cell assay: phosphorylation of STAT5 in TF-1 cells stimulated with GM-CSF was measured by AlphaLISA SureFire"
        generic = "Inhibition assay"
        chembl = [
            {"id": "chembl:A1", "source": "ChEMBL", "campaign": "doc:CHEMBL7", "title": long_a},
            {"id": "chembl:A2", "source": "ChEMBL", "campaign": "doc:CHEMBL8", "title": long_b},
            {"id": "chembl:A3", "source": "ChEMBL", "campaign": "doc:CHEMBL9", "title": long_b},   # same text, 2 docs
            {"id": "chembl:A4", "source": "ChEMBL", "campaign": "doc:CHEMBL10", "title": generic},
        ]
        bdb = [
            {"id": "bdb:1", "campaign": "patent:US1111111", "title": long_a[:150]},
            {"id": "bdb:2", "campaign": "patent:US2222222", "title": long_b[:150]},   # ambiguous: two ChEMBL docs
            {"id": "bdb:3", "campaign": "patent:US3333333", "title": generic},         # too short to trust
        ]
        self.assertEqual(bdl.chembl_aliases(bdb, chembl), {"doc:CHEMBL7": "patent:US1111111"})

    def test_rekey_runs_without_folder_and_labeling_still_needs_it(self):
        import bindingdb_label as bdl
        from unittest import mock
        with mock.patch.object(bdl, "rekey_only", return_value="rekeyed") as rk:
            self.assertEqual(bdl.main(["--rekey"]), "rekeyed")
            rk.assert_called_once()
        with mock.patch("sys.stderr"), self.assertRaises(SystemExit):
            bdl.main([])

    def test_chembl_document_linked_to_two_patents_is_not_merged(self):
        import bindingdb_label as bdl
        text = "Biochemical assay: inhibition of recombinant human PDE4B catalytic domain measured by IMAP FP readout"
        chembl = [{"id": "chembl:A1", "source": "ChEMBL", "campaign": "doc:CHEMBL7", "title": text}]
        bdb = [{"id": "bdb:1", "campaign": "patent:US1", "title": text}, {"id": "bdb:2", "campaign": "patent:US2", "title": text}]
        self.assertEqual(bdl.chembl_aliases(bdb, chembl), {})


class TestEquipmentScan(unittest.TestCase):

    def test_whole_campaign_is_read_and_proteins_counted(self):
        import equipment_scan as es
        p1 = [
            {"id": "chembl:C1", "source": "ChEMBL", "campaign": "doc:D1", "pubchem_aid": "100", "text": "Inhibition of X"},
            {"id": "pubchem:100", "source": "PubChem/NCGC", "campaign": "pc:100", "pubchem_aid": "100",
             "text": "Reagents were dispensed with a Multidrop Combi and read on an EnVision plate reader."},
        ]
        p2 = [{"id": "pubchem:100", "source": "PubChem/NCGC", "campaign": "pc:100", "pubchem_aid": "100",
               "text": "Reagents were dispensed with a Multidrop Combi."}]
        hits, cands, n_camp, n_prot, n_text = es.scan([("P1", p1), ("P2", p2)])
        md = hits[("bulk reagent dispenser", "Multidrop / Multidrop Combi")]
        self.assertEqual(md["camps"], {"pc:100"})                  # one campaign, although two proteins and two records
        self.assertEqual(md["prots"], {"P1", "P2"})
        self.assertIn(("plate readers / detectors", "EnVision (PerkinElmer)"), hits)
        self.assertEqual((n_camp, n_prot), (1, 2))

    def test_false_positives_removed(self):
        import equipment_scan as es
        text = ("Geminin degradation in mosquito C6/36 cells; cells were harvested; omega-3 fatty acids; "
                "drug synergy; antagonist at the M5 muscarinic receptor; a Hamilton syringe.")
        hits, *_ = es.scan([("P1", [{"id": "x", "source": "PubChem/A", "campaign": "pc:1", "text": text}])])
        self.assertEqual(sorted(name for _, name in hits), [])


class TestUsageFromM2(unittest.TestCase):

    def test_assays_of_one_paper_count_once(self):
        import usage_from_m2 as um
        records = [{"campaign": "doc:D1", "function_labels": "Kinase activity", "technology_labels": "TR-FRET"},
                   {"campaign": "doc:D1", "function_labels": "Kinase activity", "technology_labels": "Luminescence"},
                   {"campaign": "pc:5", "function_labels": "", "technology_labels": ""}]
        camps = um.campaigns_of(records)
        self.assertEqual(len(camps), 2)
        self.assertEqual(camps[0]["technology_labels"], "Luminescence; TR-FRET")


# ---------------------------------------------------------------------------------------------- merge into data/

class TestMerge(FakeCache):

    COLS = bd.USAGE_COLUMNS

    def row(self, entry, scope, effect, version, readout="", using="1"):
        return {"stat_id": "%s-%s-%s" % (scope, entry, effect), "entry_id": entry, "scope_type": "gene",
                "scope_id": scope, "stage": "any", "effect": effect, "readout": readout, "n_campaigns_total": "5",
                "n_campaigns_classifiable": "5", "n_campaigns_using": using, "method_version": version}

    def test_merge_rules(self):
        self.summary("P1", "KIN1", [camp("doc:D1")])
        self.summary("P2", "KIN2", [camp("doc:D2")])
        existing = [
            self.row("K1", "KIN1", "inhibition", "bd-20260101", using="1"),     # auto, regenerated: replaced
            self.row("K2", "KIN1", "inhibition", "bd-20260101"),                # auto, not produced again: pruned
            self.row("K1", "KIN1", "activation", "hand"),                       # yours: kept even if not regenerated
            self.row("K1", "KIN2", "any", "bd-20260101"),                       # auto, protein summarized, no rows now: pruned
            self.row("K1", "OTHER", "any", "bd-20260101"),                      # auto, protein not summarized: kept
        ]
        bd.write_csv(os.path.join(bd.DATA, "usage_stats.csv"), existing, self.COLS)
        gen = [self.row("K1", "KIN1", "inhibition", "bd-20260202", using="4")]
        bd.write_csv(os.path.join(bd.OUTDIR, "usage_stats.generated.csv"), gen, self.COLS)
        added, replaced, kept, conflicts, pruned = bd.merge_into_data(False)
        final = read_csv(os.path.join(bd.DATA, "usage_stats.csv"))
        keys = sorted((r["entry_id"], r["scope_id"], r["effect"], r["method_version"]) for r in final)
        self.assertEqual(keys, [("K1", "KIN1", "activation", "hand"), ("K1", "KIN1", "inhibition", "bd-20260202"),
                                ("K1", "OTHER", "any", "bd-20260101")])
        self.assertEqual((added, replaced, kept, pruned), (0, 1, 0, 2))
        self.assertTrue(os.listdir(os.path.join(bd.DATA, "backup")))         # a backup was written

    def test_hand_row_wins_over_generated(self):
        bd.write_csv(os.path.join(bd.DATA, "usage_stats.csv"), [self.row("K1", "KIN1", "inhibition", "hand")], self.COLS)
        bd.write_csv(os.path.join(bd.OUTDIR, "usage_stats.generated.csv"),
                     [self.row("K1", "KIN1", "inhibition", "bd-20260202", using="4")], self.COLS)
        added, replaced, kept, conflicts, pruned = bd.merge_into_data(False)
        final = read_csv(os.path.join(bd.DATA, "usage_stats.csv"))
        self.assertEqual([r["method_version"] for r in final], ["hand"])
        self.assertEqual(kept, 1)


# --------------------------------------------------------------------------- labeling fixes (2026-11-11)

class TestMembraneContext(unittest.TestCase):
    """Membrane preparations and GTPgammaS binding are cell-free, even when the receptor was expressed in cells."""

    def ctx(self, text, bao="", cell_type=""):
        return bd.m2.context_of(text, bao, cell_type)

    def test_membrane_assays_are_cell_free(self):
        self.assertEqual(self.ctx("Displacement of [3H]NMS from human M2 receptor expressed in HEK293T cell membranes",
                                  cell_type="HEK293T"), "cell-free")
        self.assertEqual(self.ctx("Agonist activity at human S1P2 receptor expressed in CHO cells assessed as induction of "
                                  "[35S]GTPgammaS binding", cell_type="CHO"), "cell-free")
        self.assertEqual(self.ctx("Agonist-stimulated GTPγS binding", cell_type="CHO"), "cell-free")
        self.assertEqual(self.ctx("Binding affinity to human CB1 receptor", bao="cell membrane format", cell_type="CHO"),
                         "cell-free")

    def test_cell_assays_stay_cell_based(self):
        self.assertEqual(self.ctx("Inhibition of hERG measured by membrane potential dye in HEK293 cells"), "cell-based")
        self.assertEqual(self.ctx("Displacement of [3H]ligand from receptor in intact CHO cells membranes"), "cell-based")
        self.assertEqual(self.ctx("Agonist activity at receptor expressed in CHO cells assessed as cAMP accumulation",
                                  cell_type="CHO"), "cell-based")
        self.assertEqual(self.ctx("Kinase activity of enzyme expressed in Sf9 cells"), "cell-free")       # unchanged rule
        # ChEMBL's loose "expressed in ... cell membrane" on ordinary cell assays (real examples)
        self.assertEqual(self.ctx("Activation of human TRPV4 expressed in HEK293T cell membrane at 30 uM in presence of GSK",
                                  cell_type="HEK293T"), "cell-based")
        self.assertEqual(self.ctx("Antagonist activity at human mGlu1 expressed in AV12 cell membrane assessed as reduction "
                                  "in glutamate-induced calcium influx", cell_type="AV12"), "cell-based")
        self.assertEqual(self.ctx("Antagonist activity at human S1P2 receptor expressed in CHO cell membrane by FLIPR assay",
                                  cell_type="CHO"), "cell-based")
        self.assertEqual(self.ctx("Corrector activity at CFTR expressed in CFBE41o- cells assessed as restoration of "
                                  "plasma membrane density", bao="cell membrane format", cell_type="CFBE41o-"), "cell-based")
        self.assertEqual(self.ctx("Cell membrane integrity measured by LDH release in HepG2 cells"), "cell-based")
        # GTPgammaS binding is a membrane assay even when the text says "uptake"
        self.assertEqual(self.ctx("Activity at S1P2 receptor expressed in CHO cells measured as S1P-induced "
                                  "[35S]GTP-gamma-S uptake", cell_type="CHO"), "cell-free")

    def test_rules_version_is_part_of_the_label_cache_key(self):
        self.assertTrue(bd.label_hash().endswith(bd.m2.RULES_VERSION))


class TestTermTableFixes(unittest.TestCase):
    """Reads scripts/term_table.csv (read-only) and checks the 2026-11-11 synonym fixes."""

    @classmethod
    def setUpClass(cls):
        cls.terms = bd.m2.load_terms()

    def hits(self, axis, text):
        return set(bd.m2.rule_match(self.terms, axis, bd.m2.norm(text)))

    def test_tritiated_displacement_is_radioligand_binding(self):
        text = "Displacement of [3H]-(S)-ligand from human OX1R expressed in CHOK1 cells"
        self.assertIn("Radioligand binding", self.hits("technology", text))
        self.assertIn("Receptor radioligand binding", self.hits("function", text))
        self.assertIn("Radioligand binding", self.hits("technology", "Displacement of [125I]-CXCL12 from CXCR4"))
        self.assertNotIn("Radioligand binding", self.hits("technology", "[3H]thymidine incorporation in cells"))

    def test_ip_one_has_a_function_label(self):
        self.assertIn("Inositol phosphate accumulation", self.hits("function", "Agonist activity by IP-One HTRF assay"))
        self.assertIn("Inositol phosphate accumulation", self.hits("function", "assessed as IP1 accumulation"))
        self.assertIn("Inositol phosphate accumulation",
                      self.hits("function", "assessed as stimulation of [3H]inositol phosphates accumulation"))
        # enzyme assays on inositol phosphates must not get this cell-only label
        self.assertNotIn("Inositol phosphate accumulation",
                         self.hits("function", "Inhibition of SHIP1 inositol phosphate 5-phosphatase activity"))
        self.assertNotIn("Inositol phosphate accumulation",
                         self.hits("function", "Inhibition of inositol trisphosphate 3-kinase ITPKA"))

    def test_discoverx_is_not_kinomescan(self):
        t = self.hits("technology", "PathHunter beta-arrestin assay (DiscoverX)")
        self.assertNotIn("KINOMEscan competition binding", t)
        self.assertIn("Enzyme fragment complementation", t)
        self.assertIn("Enzyme fragment complementation", self.hits("technology", "cAMP measured by HitHunter assay"))
        self.assertIn("KINOMEscan competition binding", self.hits("technology", "DiscoverX KINOMEscan panel"))

    def test_erk_phosphorylation_is_cellular_signaling(self):
        self.assertIn("Cellular signaling", self.hits("function", "assessed as ERK1/2 phosphorylation by AlphaScreen SureFire"))


class TestNotCellEvidence(unittest.TestCase):
    """2026-12-11: a cell-based-only term may name the synonyms that are NOT evidence of cells.

    applies_to is all-or-nothing per term, so a bare target, histone-mark or compound-class name
    inside a term that asserts cells used to make a biochemical assay cell-based all by itself.
    The not_cell_evidence column in scripts/term_table.csv takes those synonyms out of the
    override without taking them out of the matcher. Reads the real table."""

    @classmethod
    def setUpClass(cls):
        cls.m2 = bd.m2
        cls.terms = cls.m2.load_terms()

    def label(self, text, bao="", cell_type=""):
        rec = {"text": text, "bao": bao, "cell_type": cell_type, "id": "t", "text_level": "title"}
        self.m2.label_records([rec], self.terms, None, [], 0)
        return rec

    def test_the_column_is_read_and_only_for_cell_based_terms(self):
        flagged = {t.name: t.weak for t in self.terms if t.weak}
        self.assertTrue(flagged, "no term carries not_cell_evidence any more")
        for name, weak in flagged.items():
            term = next(t for t in self.terms if t.name == name)
            self.assertEqual(term.applies_to, "cell-based",
                             "%s lists not_cell_evidence but is not cell-based-only" % name)
            self.assertTrue(weak <= set(term.phrases),
                            "%s lists a phrase it does not have" % name)
            self.assertIsNotNone(term.cell_regex,
                                 "%s has no synonym left that means cells" % name)

    def test_a_flagged_synonym_alone_does_not_make_an_assay_cellular(self):
        # a purified-enzyme caspase assay: the word names the enzyme, not the system
        rec = self.label("Inhibition of caspase 10 assessed as residual activity at 10 uM "
                         "by fluorescence assay", bao="single protein format")
        self.assertEqual(rec["context"], "cell-free")
        self.assertNotIn("Apoptosis / DNA damage (cellular)", rec["function_labels"])
        self.assertEqual(rec["in_v1_scope"], "yes")
        # ... and the same for a histone mark used as a substrate peptide
        rec = self.label("Inhibition of EHMT1 using biotinylated H3K9 peptide by HTRF assay")
        self.assertEqual(rec["context"], "cell-free")
        self.assertNotIn("Cellular histone modification", rec["function_labels"])

    def test_the_label_still_lands_when_something_else_says_cells(self):
        rec = self.label("Induction of apoptosis in HeLa cells assessed as caspase 3 activation")
        self.assertEqual(rec["context"], "cell-based")
        self.assertIn("Apoptosis / DNA damage (cellular)", rec["function_labels"])

    def test_an_unflagged_synonym_still_carries_the_override(self):
        """The override itself is intact: a cell-only readout beats a cell-free-looking text."""
        rec = self.label("Reduction in cellular histone methylation level", bao="single protein format")
        self.assertEqual(rec["context"], "cell-based")
        self.assertIn("Cellular histone modification", rec["function_labels"])

    def test_perk_and_p_erk_are_told_apart(self):
        """norm() collapses 'pERK' and 'PERK' (EIF2AK3) to one string, so that string cannot mean
        cells. The hyphenated form is unambiguous and still does."""
        rec = self.label("Inhibition of PERK assessed as [33P]gamma-ATP incorporation into substrate")
        self.assertEqual(rec["context"], "cell-free")
        self.assertIn("Kinase activity", rec["function_labels"])
        rec = self.label("Decrease in p-ERK in A431 cells by western blot")
        self.assertEqual(rec["context"], "cell-based")
        self.assertIn("Cellular signaling", rec["function_labels"])

    def test_an_empty_column_leaves_a_term_exactly_as_it_was(self):
        """The default has to be the old behaviour, or the column would be a silent rewrite of
        every other cell-based-only term."""
        plain = [t for t in self.terms if t.applies_to == "cell-based" and not t.weak]
        self.assertTrue(plain)
        for term in plain:
            self.assertIs(term.cell_regex, term.regex, term.name)

    def test_a_misspelled_entry_is_reported_not_swallowed(self):
        term = self.m2.Term("function", "Cell proliferation / viability", "proliferation|viability",
                            "", "", "cell-based", "no such synonym|viability")
        self.assertEqual(term.unknown_weak, ["no such synonym"])
        self.assertEqual(term.weak, {"viability"})


class TestStripProvenance(unittest.TestCase):
    """2026-12-11: "expressed in <mammalian line> cells" is no longer read as provenance.

    The old rule removed every expression phrase before asking CELLISH whether the text mentions
    cells, which treated "expressed in HEK293 cells" the same as "expressed in Sf9 cells". Measured
    over the 454,852 cached campaigns, that published 1,747 cell assays as cell-free. A production
    host is still provenance; a mammalian line is only provenance when the text says the cells were
    taken apart, or describes an assay on isolated protein with no live-cell readout."""

    def ctx(self, text, bao="", cell_type=""):
        return bd.m2.context_of(text, bao, cell_type)

    def test_a_production_host_is_still_provenance(self):
        for text in [
            "Inhibition of recombinant human caspase-1 expressed in Escherichia coli BL21 cells "
            "using Ac-WHED-AMC as substrate",
            "Binding affinity to recombinant His-FLAG-GST-tagged AAK1 expressed in baculovirus "
            "infected Sf9 insect cells",
            "Inhibition of human N-terminal His6-tagged KDM3B expressed in insect cells using "
            "H3K9(Me2) as substrate",
        ]:
            self.assertEqual(self.ctx(text), "cell-free", text[:60])

    def test_a_mammalian_line_is_the_assay_system(self):
        for text in [
            "Agonist activity at human kappa opioid receptor expressed in CHO cells assessed as "
            "beta-arrestin2 recruitment by enzyme fragment complementation",
            "Displacement of [3H]-DAMGO from recombinant human mu-opioid receptor expressed in "
            "CHOK1 cells",
            "Inhibition of human BGT1 mutant expressed in tsA201 cells assessed as reduction in "
            "[3H]GABA uptake after 3 mins by scintillation counting",
            "Inhibition of human DAT expressed in CHOK1 cells assessed as decrease in "
            "[3H]-dopamine reuptake",
        ]:
            self.assertEqual(self.ctx(text), "cell-based", text[:60])

    def test_an_assay_on_isolated_protein_stays_cell_free(self):
        """The guard ChEMBL cannot provide: it calls these cell-based too, because the protein came
        from cells. Without it 453 biochemical assays would be relabelled."""
        for text in [
            "Inhibition of recombinant human HDAC11 expressed in HEK293T/17 cells using "
            "Boc-Lys(TFA)-AMC as substrate preincubated for 10 mins",
            "Inhibition of GST-tagged recombinant human Aurora A kinase expressed in High5 cells "
            "using LRRWSLGL substrate and [gamma33-ATP]",
            "Competitive inhibition of human recombinant N-HA-tagged carbonic anhydrase 2 "
            "expressed in HEK293T cells",
        ]:
            self.assertEqual(self.ctx(text), "cell-free", text[:60])

    def test_a_preparation_made_from_cells_stays_cell_free(self):
        self.assertEqual(self.ctx(
            "Inhibition of ATM derived from human HeLa cell nuclear extract using glutathione "
            "S-transferase p53N66 as substrate"), "cell-free")
        self.assertEqual(self.ctx(
            "Homogenous Time-Resolved Fluorescence Assay: GST-hMDM2 was purified from cell paste "
            "by affinity chromatography"), "cell-free")
        self.assertEqual(self.ctx(
            "Inhibition of human endothelial lipase derived from human HT1080 cell conditioned "
            "media using PED-A1 as substrate"), "cell-free")

    def test_yeast_is_not_a_production_host_here(self):
        """Measured 2026-12-11: the 142 rows expressing in yeast are GPCR reporter assays in living
        yeast. A yeast membrane preparation is caught by the preparation words instead."""
        self.assertEqual(self.ctx(
            "Agonist activity at human Adenosine A1 receptor expressed in yeast cells after 16 hrs "
            "by LacZ reporter gene assay"), "cell-based")
        self.assertEqual(self.ctx(
            "Displacement of [3H]ZM241385 from human A2AR expressed in Pichia pastoris SMD1168 "
            "cell membranes incubated for 3 hrs"), "cell-free")

    def test_a_text_that_says_cell_free_is_taken_at_its_word(self):
        """CELLISH matched the "cell" inside "cell-free", so 329 campaigns whose description says
        plainly that the assay has no cells in it were labeled cell-based."""
        for text in [
            "Inhibition of Abl kinase by cell free assay",
            "Tested for inhibitory activity against AK in an in vitro cell-free enzyme assay",
            "Inhibition of Akt using RPRTSSF peptide and [gamma32]ATP by cell-free radioactive assay",
            "Inhibition of human recombinant 5-lipoxygenase expressed in Escherichia coli "
            "assessed as 5LO product formation by cell free assay",
        ]:
            self.assertEqual(self.ctx(text), "cell-free", text[:60])
        # the bare word still means cells everywhere else
        self.assertEqual(self.ctx("Inhibition of EGFR in A431 cells"), "cell-based")
        self.assertEqual(self.ctx("Cytotoxicity against free-floating HeLa cells"), "cell-based")

    def test_a_live_cell_readout_beats_the_biochemical_wording(self):
        """CELL_FREE_ASSAY is broad on purpose ("tagged" alone counts), so LIVE_READOUT has to be
        able to overrule it, or a tagged construct in a live-cell assay would read cell-free."""
        self.assertEqual(self.ctx(
            "Inhibition of GFP-tagged human ABCG2 expressed in MDCK2 cells assessed as Hoechst "
            "33342 efflux"), "cell-based")


class TestCatalogueBlurb(unittest.TestCase):
    """2026-12-14: a source database's standing blurb is taken out before labeling.

    Every IUPHAR / Guide to PHARMACOLOGY record repeats "Where possible the data described are at
    transfected receptors expressed in cell lines", which is the database's editorial policy and not
    a statement about the assay. Once a mammalian line counted as the assay system (TestStripProvenance),
    that phrase named no production host, so it read as the system and called all 1,348 IUPHAR
    catalogue records cell-based -- thrombin and pepsinogen among them. Measured over the 173,199
    cached PubChem rows: 1,332 go back to cell-free and the 16 with their own cell wording stay."""

    BLURB = ("Where possible the data described are at transfected receptors expressed in cell lines "
             "and the ligands described are those that are potent, selective, endogenous, or those "
             "used as prescription medications. The International Union of Basic and Clinical "
             "Pharmacology/British Pharmacological Society (IUPHAR/BPS) Guide to PHARMACOLOGY "
             "Database (GtoPdb) uses expert subcommittees to collate peer-reviewed information from "
             "the published literature regarding individual protein targets, and describes the "
             "pharmacology, genetics, function and anatomy of each target. Its pages provide a "
             "richly curated overview of the pharmacology of receptors, ion channels, enzymes and "
             "other target types, which can be found by following the external link to the GtoPdb "
             "website.")
    OPENING = ('Human coagulation factor II, thrombin (S1: Chymotrypsin) This assay details affinity '
               'data for ligands at human coagulation factor II, thrombin, part of the family '
               '"S1: Chymotrypsin", as described in the published literature. ')

    def test_the_blurb_is_removed_and_the_assay_text_is_kept(self):
        out = bd.m2.strip_catalogue(self.OPENING + self.BLURB)
        self.assertNotIn("expressed in cell lines", out)
        self.assertNotIn("GtoPdb", out)
        self.assertIn("coagulation factor II, thrombin", out)
        self.assertIn("as described in the published literature", out)

    def test_the_older_iuphar_db_wording_is_removed_too(self):
        """18 of the 1,348 records use it; it differs only in the database's name."""
        older = self.BLURB.replace(
            "The International Union of Basic and Clinical Pharmacology/British Pharmacological "
            "Society (IUPHAR/BPS) Guide to PHARMACOLOGY Database (GtoPdb)",
            "The International Union of Basic and Clinical Pharmacology Database (IUPHAR-DB)")
        out = bd.m2.strip_catalogue(self.OPENING + older)
        self.assertNotIn("expressed in cell lines", out)
        self.assertIn("coagulation factor II, thrombin", out)

    def test_a_catalogue_record_is_cell_free(self):
        self.assertEqual(bd.m2.context_of(bd.m2.strip_catalogue(self.OPENING + self.BLURB), "", ""),
                         "cell-free")

    def test_a_record_with_its_own_cell_wording_still_reads_cell_based(self):
        """The 16 that stay: the blurb is not their only mention of cells."""
        text = ("Human EP3 receptor (Prostanoid receptors) Agonist activity measured as cAMP "
                "accumulation in HEK293 cells. " + self.BLURB)
        self.assertEqual(bd.m2.context_of(bd.m2.strip_catalogue(text), "", ""), "cell-based")

    def test_text_without_the_blurb_is_untouched(self):
        for text in [
            "Inhibition of human EGFR expressed in A431 cells",
            "Displacement of [3H]-DAMGO from recombinant human mu-opioid receptor expressed in "
            "CHOK1 cells",
            "",
        ]:
            self.assertEqual(bd.m2.strip_catalogue(text), bd.m2.clean(text), text[:50])


class TestEcImpliedFunction(unittest.TestCase):
    """2026-11-12: when no UniProt domain names a function term, the EC number may (one clear term, or nothing)."""
    NAMES = {"Kinase activity", "Protease activity", "Exonuclease / nuclease activity", "Helicase unwinding",
             "Cytochrome P450 activity", "Phosphodiesterase activity", "Enzyme activity",
             "DNA / RNA methyltransferase activity", "Deubiquitinase activity"}

    def test_ec_mapping(self):
        f = bd.m2.ec_implied
        self.assertEqual(f(["1.14.14.1", "1.14.14.55"], self.NAMES), "Cytochrome P450 activity")     # CYP3A4
        self.assertEqual(f(["3.1.4.35"], self.NAMES), "Phosphodiesterase activity")                    # PDE5A
        self.assertEqual(f(["4.2.1.1"], self.NAMES), "Enzyme activity")                                # carbonic anhydrase
        self.assertEqual(f(["3.4.19.12"], self.NAMES), "Deubiquitinase activity")                      # USP7, not protease
        self.assertIsNone(f(["3.6.5.2"], self.NAMES))                       # KRAS: no activity is implied
        self.assertIsNone(f(["7.6.2.2"], self.NAMES))                       # ABC transporter
        self.assertIsNone(f(["2.7.11.1", "3.4.21.5"], self.NAMES))          # two different activities: nothing
        self.assertIsNone(f([], self.NAMES))
        self.assertEqual(f(["2.1.1.37"], self.NAMES), "DNA / RNA methyltransferase activity")        # DNMT1
        self.assertEqual(f(["2.1.1.370"], self.NAMES | {"Histone methyltransferase activity"}),
                         "Histone methyltransferase activity")             # exact match: NSD3 is an HMT, not a DNMT
        self.assertEqual(f(["2.7.1.153"], self.NAMES), "Kinase activity")  # PI3K: lipid kinase
        self.assertIsNone(f(["1.14.14.1"], {"Kinase activity"}))             # term not in the table: nothing

    def test_domain_still_wins_and_ec_only_fills_gaps(self):
        terms = bd.m2.load_terms()
        tmp = tempfile.mkdtemp()
        try:
            def entry(acc, domains, ecs):
                write_json(os.path.join(tmp, "uniprot_%s.json" % acc), {
                    "features": [{"type": "Domain", "description": d} for d in domains],
                    "proteinDescription": {"recommendedName": {"ecNumbers": [{"value": e} for e in ecs]}}})
            entry("K", ["Protein kinase"], ["2.7.11.1"])
            entry("W", ["Helicase ATP-binding", "3'-5' exonuclease"], ["3.6.4.12", "3.1.11.1"])
            entry("C", [], ["4.2.1.1"])
            self.assertEqual(bd.m2.implied_function(terms, tmp, "K")[0], "Kinase activity")
            self.assertIsNone(bd.m2.implied_function(terms, tmp, "W")[0])       # WRN-like: several domains, no guess
            name, detail = bd.m2.implied_function(terms, tmp, "C")
            if "Enzyme activity" in {t.name for t in terms}:
                self.assertEqual((name, detail), ("Enzyme activity", "EC 4.2.1.1"))
            else:
                self.assertIsNone(name)
        finally:
            shutil.rmtree(tmp)


class TestClassRules(FakeCache):
    """Class rules (2026-11-11): needs_domain means domain AND another match; classes are recomputed at aggregate."""
    RECEPTOR = {"class_id": "receptor_ectodomain", "label": "Receptor", "ec_prefixes": "", "keywords": "receptor",
                "go_terms": "receptor activity", "domain_patterns": "extracellular", "needs_domain": "yes",
                "modality": "", "excludes": "", "notes": ""}
    KINASE = {"class_id": "protein_kinase", "label": "Kinase", "ec_prefixes": "2.7.11", "keywords": "",
              "go_terms": "", "domain_patterns": "", "needs_domain": "no", "modality": "", "excludes": "", "notes": ""}

    @staticmethod
    def info(keywords=(), go=(), ecs=(), extracellular=True):
        feats = [{"type": "Topological domain", "description": "Extracellular", "start": 1, "end": 100}] if extracellular else []
        return {"ecs": list(ecs), "keywords": list(keywords), "go": list(go), "features": feats}

    def test_extracellular_region_alone_is_not_a_receptor(self):
        cls = [self.RECEPTOR]
        self.assertNotIn("receptor_ectodomain", bd.m4.classify(self.info(), cls))                     # e.g. an aquaporin
        self.assertIn("receptor_ectodomain", bd.m4.classify(self.info(keywords=["Receptor"]), cls))  # real receptor
        self.assertNotIn("receptor_ectodomain", bd.m4.classify(self.info(keywords=["Receptor"], extracellular=False), cls))

    def test_aggregate_recomputes_classes_from_cached_uniprot(self):
        bd_m1 = bd.m1.DATA
        bd.m1.DATA = os.path.join(bd.CACHE, "m1_data")
        try:
            write_json(os.path.join(bd.m1.DATA, "uniprot_P1.json"),
                       {"proteinDescription": {"recommendedName": {"ecNumbers": [{"value": "2.7.11.1"}]}}})
            # the stored summary says "ion_channel", but the cached UniProt entry makes it a kinase under today's rules
            self.summary("P1", "KIN1", [camp("doc:D1", t=["TR-FRET"])], classes=("ion_channel",))
            args = argparse.Namespace(min_readout=2, suggest_min=1, no_bindingdb=False)
            res = bd.aggregate(args, ASSAYS, [self.KINASE], "2026-01-01")
            self.assertEqual(res["reclassed"], 1)
            rows = self.usage()
            self.assertTrue(any(r["entry_id"] == "K1" and r["scope_type"] == "gene" for r in rows))
        finally:
            bd.m1.DATA = bd_m1


class TestCellFreeFunctions(FakeCache):
    """A campaign with a membrane binding assay AND a cell assay counts for cell-free entries too."""

    def test_dedupe_keeps_cell_free_functions_and_technologies(self):
        recs = [{"id": "a1", "campaign": "doc:D1", "context": "cell-free", "function_labels": "Kinase activity",
                 "technology_labels": "TR-FRET", "effect": "inhibition", "role": ""},
                {"id": "a2", "campaign": "doc:D1", "context": "cell-based", "function_labels": "Cell proliferation / viability",
                 "technology_labels": "Luminescence", "effect": "inhibition", "role": ""}]
        (c,), _ = bd.dedupe_campaigns(recs)
        self.assertEqual(c["x"], "cell-based")                         # unchanged: any cell record makes it cell-based
        self.assertEqual(c["ff"], ["Kinase activity"])
        self.assertEqual(c["tf"], ["TR-FRET"])

    def test_old_summaries_without_ff_behave_as_before(self):
        self.assertEqual(bd.cell_free_functions(camp("x", x="cell-based")), set())
        self.assertEqual(bd.cell_free_functions(camp("x", x="cell-free")), {"Kinase activity"})
        merged = bd.merge_campaign_lists([camp("pc:1", x="cell-based")], [camp("pc:1", x="cell-free")])
        self.assertEqual(merged[0]["x"], "cell-based")
        self.assertEqual(merged[0]["ff"], ["Kinase activity"])         # the cell-free copy keeps its function

    def test_mixed_campaign_counts_for_cell_free_entry_with_cell_free_technologies_only(self):
        mixed = dict(camp("doc:D2", f=["Kinase activity", "Cell proliferation / viability"], t=["TR-FRET", "Luminescence"],
                          x="cell-based"), ff=["Kinase activity"], tf=["TR-FRET"])
        self.summary("P1", "KIN1", [camp("doc:D1", t=["TR-FRET"]), mixed])
        self.run_aggregate()
        rows = self.usage()
        top = {(r["entry_id"], r["effect"]): r for r in rows if r["scope_type"] == "gene" and not r["readout"]}
        self.assertEqual(top[("K1", "inhibition")]["n_campaigns_using"], "2")    # cell-free entry: both campaigns
        self.assertEqual(top[("K2", "inhibition")]["n_campaigns_using"], "1")    # cell-based entry: only the mixed one
        k1_reads = {r["readout"] for r in rows if r["entry_id"] == "K1" and r["scope_type"] == "gene" and r["readout"]
                    and not r["readout"].startswith("plate:")}
        self.assertEqual(k1_reads, {"TR-FRET"})                                  # no cell-assay technology leaks in


def rec(rid, campaign, fn, tech, context="cell-free"):
    return {"id": rid, "source": "ChEMBL", "campaign": campaign, "pubchem_aid": "", "context": context,
            "function_labels": fn, "technology_labels": tech, "effect": "inhibition", "role": ""}


class TestReadoutPairing(FakeCache):
    """A readout counts for an entry only if it was on a record that measured the entry's function."""

    def readouts(self, gene="KIN1", entry="K1"):
        return {r["readout"]: r for r in self.usage() if r["entry_id"] == entry and r["scope_type"] == "gene"
                and r["scope_id"] == gene and r["effect"] == "inhibition" and r["readout"]
                and not r["readout"].startswith("plate:")}

    def test_dedupe_pairs_readouts_with_functions(self):
        (c,), _ = bd.dedupe_campaigns([rec("a1", "doc:D1", "Kinase activity", "TR-FRET / HTRF"),
                                       rec("a2", "doc:D1", "Ligand binding affinity", "KINOMEscan competition binding"),
                                       rec("a3", "doc:D1", "Kinase activity", "Western blot", "cell-based")])
        self.assertEqual(c["tpf"], {"Kinase activity": ["TR-FRET / HTRF"],
                                    "Ligand binding affinity": ["KINOMEscan competition binding"]})
        self.assertEqual(c["tpc"], {"Kinase activity": ["Western blot"]})

    def test_binding_readout_in_same_paper_does_not_count_for_activity_entry(self):
        (c,), _ = bd.dedupe_campaigns([rec("a1", "doc:D1", "Kinase activity", "TR-FRET / HTRF"),
                                       rec("a2", "doc:D1", "Ligand binding affinity", "KINOMEscan competition binding")])
        self.summary("P1", "KIN1", [c])
        self.run_aggregate()
        reads = self.readouts()
        self.assertEqual(set(reads), {"TR-FRET / HTRF"})
        self.assertEqual(reads["TR-FRET / HTRF"]["n_campaigns_classifiable"], "1")

    def test_panels_left_out_of_readout_shares_only(self):
        panel = lambda: bd.dedupe_campaigns([rec("p", "doc:PANEL", "Kinase activity", "Radiometric")])[0][0]
        own = bd.dedupe_campaigns([rec("a", "doc:D1", "Kinase activity", "TR-FRET / HTRF")])[0][0]
        self.summary("P1", "KIN1", [own, panel()])
        self.summary("P2", "KIN2", [panel()])
        self.summary("P3", "KIN3", [panel()])
        self.run_aggregate(panel_min=3)
        reads = self.readouts()
        self.assertEqual(set(reads), {"TR-FRET / HTRF"})                         # the 3-protein panel is left out
        self.assertIn("selectivity panels", reads["TR-FRET / HTRF"]["notes"])
        top = [r for r in self.usage() if r["entry_id"] == "K1" and r["scope_type"] == "gene" and r["scope_id"] == "KIN1"
               and r["effect"] == "inhibition" and not r["readout"]][0]
        self.assertEqual(top["n_campaigns_using"], "2")                          # function occurrence still counts it
        self.run_aggregate(panel_min=0)
        self.assertEqual(set(self.readouts()), {"TR-FRET / HTRF", "Radiometric"})

    def test_old_summary_is_upgraded_once_from_label_file(self):
        old = camp("doc:D1", f=["Kinase activity", "Ligand binding affinity"],
                   t=["TR-FRET / HTRF", "KINOMEscan competition binding"])
        self.summary("P1", "KIN1", [old])
        path = os.path.join(bd.CACHE, "m2_data", "KIN1_labeled.csv")
        os.makedirs(os.path.dirname(path), exist_ok=True)
        rows = [rec("a1", "doc:D1", "Kinase activity", "TR-FRET / HTRF"),
                rec("a2", "doc:D1", "Ligand binding affinity", "KINOMEscan competition binding")]
        with open(path, "w", newline="", encoding="utf-8") as handle:
            w = csv.DictWriter(handle, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        res = self.run_aggregate()
        self.assertEqual(res["upgraded"], 1)
        with open(os.path.join(bd.SUMMARY, "P1.json"), encoding="utf-8") as handle:
            self.assertIn("tpf", json.load(handle)["campaigns"][0])
        self.assertEqual(set(self.readouts()), {"TR-FRET / HTRF"})
        self.assertEqual(self.run_aggregate()["upgraded"], 0)                    # nothing left to upgrade


class TestTargetSubject(unittest.TestCase):
    """The subject-versus-biomarker filter, scripts/target_subject.py.

    These tests do not depend on the alias index, which is a build artefact; they pass an explicit
    index so the behaviour is pinned whether or not --build-index has been run."""

    EMPTY = ({}, [])

    def verdict(self, title, gene, extra=()):
        return tsub.classify_title(title, [gene] + list(extra), gene=gene)

    def test_biomarker_mention_is_not_subject(self):
        for title in ("Discovery of selective PRMT5 inhibitors for MTAP-deleted cancers",
                      "Loss of MTAP sensitises tumours to PRMT5 inhibition",
                      "MTAP deletion confers dependency on PRMT5",
                      "Targeting PRMT5 in MTAP-null glioblastoma"):
            self.assertEqual(self.verdict(title, "MTAP"), "context", title)

    def test_real_assay_paper_is_subject(self):
        for title in ("Coupled-enzyme assay for MTAP activity in biological samples",
                      "Transition state analogue inhibitors of human MTAP"):
            self.assertEqual(self.verdict(title, "MTAP"), "subject", title)

    def test_same_title_differs_by_which_gene_is_asked_about(self):
        t = "ATR inhibition is selectively lethal in ATM-deficient tumour cells"
        self.assertEqual(self.verdict(t, "ATR"), "subject")
        self.assertEqual(self.verdict(t, "ATM"), "context")

    def test_short_gene_symbol_is_never_dropped(self):
        # Regression: a four-character floor dropped WRN, ATM and PLG whenever a longer alias
        # survived, which silently removed the protein from its own literature.
        kept = tsub.specific_aliases(["WRN", "Werner syndrome ATP-dependent helicase"],
                                     gene="WRN", index=self.EMPTY)
        self.assertIn("WRN", kept)
        self.assertEqual(self.verdict("Fragment-based discovery of WRN helicase inhibitors",
                                      "WRN", ["Werner syndrome ATP-dependent helicase"]), "subject")

    def test_family_phrase_aliases_are_dropped(self):
        for alias in ("Purinergic receptor", "ATP receptor", "protein kinase", "Peptidase M"):
            self.assertFalse(tsub.alias_is_specific(alias, self.EMPTY), alias)

    def test_unique_short_abbreviations_are_kept(self):
        for alias in ("P53", "BRM", "PKR", "S2R"):
            self.assertTrue(tsub.alias_is_specific(alias, self.EMPTY), alias)

    def test_index_catches_names_claimed_by_two_proteins(self):
        index = ({"ck1": 7}, [])
        self.assertFalse(tsub.alias_is_specific("CK1", index))
        self.assertTrue(tsub.alias_is_specific("CK1", self.EMPTY))  # unknowable without the index

    def test_index_catches_family_stems(self):
        index = ({}, sorted(["cpa1", "cpa2", "cpa3", "brms1"]))
        self.assertFalse(tsub.alias_is_specific("CPA", index))
        self.assertTrue(tsub.alias_is_specific("BRM", index))  # stem of one symbol only

    def test_isogenic_pair_makes_cell_line_labels_context(self):
        # "SDMA ELISA" beside "HCT116 MTAP cells" credited ELISA to MTAP before this rule.
        prmt5 = ("hct116 mtap wt and hct116 mtap del cells were grown in dmem and hct116 mtap "
                 "cells were implanted for sdma elisa")
        pat = tsub.alias_pattern(["mtap"])
        self.assertTrue(tsub.isogenic_pair(prmt5, pat))
        self.assertEqual(tsub.subject_positions(prmt5, pat), [])

    def test_expression_system_is_still_subject(self):
        taar1 = "hek293 taar1 cells were plated and camp in taar1 cells was read by glosensor"
        pat = tsub.alias_pattern(["taar1"])
        self.assertFalse(tsub.isogenic_pair(taar1, pat))
        self.assertEqual(len(tsub.subject_positions(taar1, pat)), 2)

    def test_subject_fraction_is_shrunk_toward_one(self):
        one_bad = ["Loss of MTAP in cancer", "An assay for MTAP activity"]
        frac = tsub.subject_fraction(one_bad, ["MTAP"], gene="MTAP")[0]
        self.assertGreater(frac, 0.6)       # one biomarker title must not halve a protein
        all_bad = ["Loss of MTAP in cancer", "MTAP-deleted tumours", "MTAP deficiency",
                   "MTAP-null cells", "MTAP status", "MTAP wild-type models"]
        self.assertLess(tsub.subject_fraction(all_bad, ["MTAP"], gene="MTAP")[0], 0.3)
        self.assertEqual(tsub.subject_fraction([], ["MTAP"], gene="MTAP")[0], 1.0)

    def test_absent_is_not_a_penalty(self):
        # The Europe PMC query matches title OR abstract, so a title need not name the protein.
        self.assertEqual(self.verdict("Pyrazole inhibitors of ATP-competitive kinases", "MTAP"),
                         "absent")
        frac, n_sub, n_ctx, n_abs = tsub.subject_fraction(
            ["Pyrazole inhibitors of ATP-competitive kinases"], ["MTAP"], gene="MTAP")
        self.assertEqual((frac, n_sub, n_ctx, n_abs), (1.0, 0, 0, 1))


class TestLiteratureStats(FakeCache):
    """data/literature_stats.csv -> the two usage columns that have always been empty."""

    def write_lit(self, rows):
        path = os.path.join(bd.DATA, "literature_stats.csv")
        os.makedirs(bd.DATA, exist_ok=True)
        with open(path, "w", newline="", encoding="utf-8") as h:
            w = csv.DictWriter(h, fieldnames=bd.LITERATURE_COLUMNS, extrasaction="ignore")
            w.writeheader()
            for r in rows:
                w.writerow(r)
        return path

    def setUp(self):
        super().setUp() if hasattr(super(), "setUp") else None
        self._data = bd.DATA
        bd.DATA = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(bd.DATA, ignore_errors=True)
        bd.DATA = self._data

    def test_missing_file_is_not_an_error(self):
        self.assertEqual(bd.read_literature_stats(), {})

    def test_row_is_keyed_the_way_a_usage_row_is_keyed(self):
        self.write_lit([{"lit_id": "x", "entry_id": "G1", "scope_type": "gene",
                         "scope_id": "GPBAR1", "effect": "activation", "readout": "SPR / BLI",
                         "n_papers_total": "25", "n_papers_using": "3"}])
        got = bd.read_literature_stats()
        self.assertEqual(got[("G1", "gene", "GPBAR1", "activation", "SPR / BLI")],
                         {"n_papers_total": 25, "n_papers_using": 3})

    def test_star_effect_expands_to_every_view(self):
        # A binding measurement has no direction, so it must count under every effect view;
        # otherwise it is invisible whenever the user switches the inhibition/activation toggle.
        self.write_lit([{"lit_id": "x", "entry_id": "G1", "scope_type": "gene",
                         "scope_id": "GPBAR1", "effect": bd.LIT_ALL_EFFECTS, "readout": "CETSA",
                         "n_papers_total": "25", "n_papers_using": "2"}])
        got = bd.read_literature_stats()
        self.assertEqual(len(got), len(bd.EFFECTS))
        for view in bd.EFFECTS:
            self.assertIn(("G1", "gene", "GPBAR1", view, "CETSA"), got)

    def test_bad_rows_are_skipped_not_fatal(self):
        # A six-hour build must not die on one malformed row.
        self.write_lit([
            {"lit_id": "ok", "entry_id": "G1", "scope_type": "gene", "scope_id": "A",
             "effect": "activation", "readout": "", "n_papers_total": "10", "n_papers_using": "4"},
            {"lit_id": "nan", "entry_id": "G1", "scope_type": "gene", "scope_id": "B",
             "effect": "activation", "readout": "", "n_papers_total": "lots", "n_papers_using": "4"},
            {"lit_id": "inverted", "entry_id": "G1", "scope_type": "gene", "scope_id": "C",
             "effect": "activation", "readout": "", "n_papers_total": "3", "n_papers_using": "9"},
        ])
        got = bd.read_literature_stats()
        self.assertEqual(list(got), [("G1", "gene", "A", "activation", "")])


class TestPaperCrawl(unittest.TestCase):
    """scripts/paper_crawl.py: the two rules that decide what a paper's record is allowed to claim."""

    @classmethod
    def setUpClass(cls):
        import paper_crawl
        cls.pc = paper_crawl

    def entry(self, entry_id, classes, readouts):
        return {"entry_id": entry_id, "classes": set(classes), "readouts": set(readouts),
                "labels": {"Ligand binding affinity"}, "cell": False}

    def test_generic_entry_needs_its_own_technique(self):
        # One MST binding result must not link the DSF, SPR, ITC and MS entries at once just
        # because all four answer to "Ligand binding affinity".
        dsf = self.entry("G1", ["generic"], ["Thermal shift (DSF)"])
        spr = self.entry("G2", ["generic"], ["SPR / BLI"])
        self.assertFalse(self.pc.generic_tech_ok(dsf, ["SPR / BLI"]))
        self.assertTrue(self.pc.generic_tech_ok(spr, ["SPR / BLI"]))

    def test_generic_entry_with_no_technology_label_links_nothing(self):
        # An unmapped technique (MST) carries no technology_labels, so no generic entry may claim it.
        for eid, readout in (("G1", "Thermal shift (DSF)"), ("G5", "Mass spectrometry")):
            self.assertFalse(self.pc.generic_tech_ok(self.entry(eid, ["generic"], [readout]), []))

    def test_class_entry_is_not_gated_on_technique(self):
        # Only the generic G-entries are defined by one technique; a class entry lists several.
        k3 = self.entry("K3", ["protein_kinase"], ["KINOMEscan competition binding"])
        self.assertTrue(self.pc.generic_tech_ok(k3, ["SPR / BLI"]))

    def test_record_rejects_a_quote_that_is_not_in_the_block(self):
        # The quote is the whole audit trail: a paraphrase must not reach evidence.csv.
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp, True)
        block = os.path.join(tmp, "b.txt")
        with open(block, "w", encoding="utf-8") as h:
            h.write("The enzyme  activity\nwas read by ADP-Glo luminescence.")
        spec = os.path.join(tmp, "spec.json")
        rows = [{"assay_id": "PMC1-A1", "pmcid": "PMC1", "gene": "X", "chars": "1", "section": "s",
                 "flag": "subject", "block_path": os.path.relpath(block, self.pc.ROOT),
                 "write_to": os.path.relpath(os.path.join(tmp, "out.json"), self.pc.ROOT)}]
        self.pc.write_rows(os.path.join(tmp, "batch_09.csv"), self.pc.WORK_COLS, rows)
        orig = self.pc.WORKLISTS
        self.pc.WORKLISTS = tmp
        self.addCleanup(setattr, self.pc, "WORKLISTS", orig)
        # `record` also logs the block as read, per target; keep that out of crawl/.
        orig_read = self.pc.READ
        self.pc.READ = os.path.join(tmp, "read.csv")
        self.addCleanup(setattr, self.pc, "READ", orig_read)

        def run(quote):
            with open(spec, "w", encoding="utf-8") as h:
                json.dump([{"assay_id": "PMC1-A1", "scope": "cell-free",
                            "evidence": [{"field": "technology_labels", "quote": quote}]}], h)
            self.pc.cmd_record(argparse.Namespace(spec=spec))
            return os.path.exists(os.path.join(tmp, "out.json"))

        self.assertFalse(run("was measured with ADP-Glo"))
        # Whitespace differences are fine; the wording must match.
        self.assertTrue(run("The enzyme activity was read by ADP-Glo luminescence."))


if __name__ == "__main__":
    unittest.main()
