"""Tests for splitting the usage table into one file per scope (no network, never touches data/).

The usage table used to be carried inside docs/assay_db.json: 113,054 rows, about 11.8 MB of the
13.6 MB the page downloaded, parsed and turned into objects before it became interactive. A visitor
looks up one protein and reads that protein's rows plus those of the one to three function classes
it matched - on the order of ten to a few hundred. The rows now live one file per scope under
docs/usage/, fetched after the lookup.

What the split has to guarantee, and what is pinned here:

  * no row is lost, changed or duplicated: the shards put back together are the whole table;
  * the source lookup list still resolves, having been rebuilt per shard;
  * the index names exactly the scopes that have a file, because the page trusts it instead of
    taking a 404 for the many proteins with no data;
  * a scope id can never escape the folder it is written into;
  * a scope that leaves the data takes its file with it.
"""
import json
import os
import shutil
import sys
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "tools"))
import build_db  # noqa: E402

COLS = build_db.USAGE_COLUMNS
IX = {c: i for i, c in enumerate(COLS)}


def row(entry="K1", scope_type="gene", scope_id="JAK2", source=0, **over):
    """One usage row in the compact layout build_db writes."""
    values = {"entry_id": entry, "scope_type": scope_type, "scope_id": scope_id, "stage": "primary",
              "effect": "any", "readout": None, "plate": None, "total": 10, "classifiable": 8,
              "using": 4, "lit_total": None, "lit_using": None, "score": 0.5, "level": "common",
              "low_confidence": 0, "source": source}
    values.update(over)
    return [values[c] for c in COLS]


SOURCES = [["PubChem", "q1", "2026-01-01", "v1", ""],
           ["ChEMBL", "q2", "2026-02-02", "v2", "a note"],
           ["Example", "q3", "2026-03-03", "example", ""]]


class Base(unittest.TestCase):

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir, ignore_errors=True)
        build_db.WARNINGS[:] = []
        build_db.ERRORS[:] = []
        self.addCleanup(lambda: (build_db.WARNINGS.clear(), build_db.ERRORS.clear()))

    def write(self, stats, sources=None):
        return build_db.write_usage_shards(self.dir, stats, sources if sources is not None else SOURCES)

    def shard(self, sub, scope_id):
        with open(os.path.join(self.dir, sub, scope_id + ".json"), encoding="utf-8") as handle:
            return json.load(handle)

    def files(self, sub):
        path = os.path.join(self.dir, sub)
        return sorted(os.listdir(path)) if os.path.isdir(path) else []


class TestWhatGetsWritten(Base):

    def test_one_file_per_scope_in_the_folder_for_its_type(self):
        self.write([row(scope_id="JAK2"), row(scope_id="EGFR"),
                    row(scope_type="function_class", scope_id="protein_kinase")])
        self.assertEqual(self.files("gene"), ["EGFR.json", "JAK2.json"])
        self.assertEqual(self.files("class"), ["protein_kinase.json"])

    def test_rows_for_one_scope_all_land_in_its_file(self):
        self.write([row(entry="K1"), row(entry="K2"), row(entry="K3"), row(scope_id="EGFR")])
        self.assertEqual(len(self.shard("gene", "JAK2")["rows"]), 3)
        self.assertEqual(len(self.shard("gene", "EGFR")["rows"]), 1)

    def test_a_shard_has_the_same_shape_the_page_already_expanded(self):
        # The page reuses expandUsage() on a shard, so the keys must match the old inline table.
        self.write([row()])
        self.assertEqual(sorted(self.shard("gene", "JAK2")),
                         ["columns", "rows", "source_columns", "sources"])
        self.assertEqual(self.shard("gene", "JAK2")["columns"], COLS)
        self.assertEqual(self.shard("gene", "JAK2")["source_columns"], build_db.USAGE_SOURCE_COLUMNS)

    def test_the_count_and_sizes_reported_describe_what_was_written(self):
        count, total, biggest = self.write([row(scope_id="JAK2"), row(scope_id="EGFR")])
        self.assertEqual(count, 2)
        on_disk = sum(os.path.getsize(os.path.join(self.dir, "gene", n)) for n in self.files("gene"))
        self.assertEqual(total, on_disk)
        self.assertEqual(biggest, max(os.path.getsize(os.path.join(self.dir, "gene", n))
                                      for n in self.files("gene")))


class TestNothingIsLost(Base):

    def test_the_shards_put_back_together_are_the_whole_table(self):
        stats = [row(entry="K1", scope_id="JAK2", source=0),
                 row(entry="K2", scope_id="JAK2", source=1),
                 row(entry="K1", scope_id="EGFR", source=1),
                 row(entry="K1", scope_type="function_class", scope_id="protein_kinase", source=2)]
        self.write(stats)
        rebuilt = []
        for sub in ("gene", "class"):
            for name in self.files(sub):
                shard = self.shard(sub, name[:-5])
                for r in shard["rows"]:
                    restored = list(r)
                    # the source index is shard-local, so map it back through the shard's own list
                    restored[IX["source"]] = SOURCES.index(shard["sources"][r[IX["source"]]])
                    rebuilt.append(restored)
        self.assertEqual(sorted(map(repr, rebuilt)), sorted(map(repr, stats)))

    def test_each_shard_carries_only_the_sources_it_refers_to(self):
        self.write([row(scope_id="JAK2", source=2), row(scope_id="EGFR", source=0)])
        self.assertEqual(self.shard("gene", "JAK2")["sources"], [SOURCES[2]])
        self.assertEqual(self.shard("gene", "EGFR")["sources"], [SOURCES[0]])

    def test_a_source_used_twice_in_one_shard_is_stored_once(self):
        self.write([row(entry="K1", source=1), row(entry="K2", source=1)])
        shard = self.shard("gene", "JAK2")
        self.assertEqual(shard["sources"], [SOURCES[1]])
        self.assertEqual([r[IX["source"]] for r in shard["rows"]], [0, 0])

    def test_every_source_index_in_a_shard_resolves(self):
        self.write([row(source=0), row(source=1), row(source=2, scope_id="EGFR")])
        for sub in ("gene", "class"):
            for name in self.files(sub):
                shard = self.shard(sub, name[:-5])
                for r in shard["rows"]:
                    self.assertLess(r[IX["source"]], len(shard["sources"]),
                                    "%s has a source index with nothing behind it" % name)


class TestTheIndex(Base):

    def test_it_names_every_scope_and_nothing_else(self):
        stats = [row(scope_id="JAK2"), row(scope_id="EGFR"),
                 row(scope_type="function_class", scope_id="protein_kinase")]
        index = build_db.usage_scopes(stats)
        self.assertEqual(index["scopes"]["gene"], ["EGFR", "JAK2"])
        self.assertEqual(index["scopes"]["function_class"], ["protein_kinase"])
        self.assertEqual(index["rows"], 3)

    def test_it_says_where_the_files_are(self):
        index = build_db.usage_scopes([row()])
        self.assertEqual(index["dir"], "usage")
        self.assertEqual(index["folders"], {"gene": "gene", "function_class": "class"})

    def test_it_matches_the_files_actually_written(self):
        stats = [row(scope_id="JAK2"), row(scope_type="function_class", scope_id="protein_kinase")]
        index = build_db.usage_scopes(stats)
        self.write(stats)
        for kind, scopes in index["scopes"].items():
            self.assertEqual(sorted(s + ".json" for s in scopes),
                             self.files(index["folders"][kind]))

    def test_it_touches_no_files(self):
        build_db.usage_scopes([row()])
        self.assertEqual(os.listdir(self.dir), [],
                         "the index is built before the error gate, so it must not write anything")


class TestWhatItRefuses(Base):

    def test_a_scope_id_that_would_escape_the_folder_is_an_error_in_the_table_check(self):
        for bad in ("../../evil", "a/b", "", ".hidden", "C:evil", "a b", "x" * 80):
            with self.subTest(scope_id=bad):
                self.assertIsNone(build_db.SAFE_SCOPE_ID.match(bad),
                                  "%r would be accepted as a file name" % bad)

    def test_the_ids_the_data_really_uses_are_accepted(self):
        for good in ("JAK2", "P06881", "HLA-A", "protein_kinase",
                     "nucleic_acid_methyltransferase", "P2RY1"):
            with self.subTest(scope_id=good):
                self.assertIsNotNone(build_db.SAFE_SCOPE_ID.match(good))


class TestStaleFiles(Base):

    def test_a_scope_that_leaves_the_data_loses_its_file(self):
        self.write([row(scope_id="JAK2"), row(scope_id="EGFR")])
        self.assertIn("EGFR.json", self.files("gene"))
        self.write([row(scope_id="JAK2")])
        self.assertEqual(self.files("gene"), ["JAK2.json"],
                         "a shard the data no longer has must not stay fetchable")

    def test_rebuilding_leaves_the_same_files(self):
        stats = [row(scope_id="JAK2"), row(scope_type="function_class", scope_id="protein_kinase")]
        first = self.write(stats)
        before = {sub: self.files(sub) for sub in ("gene", "class")}
        self.assertEqual(self.write(stats), first)
        self.assertEqual({sub: self.files(sub) for sub in ("gene", "class")}, before)

    def test_it_leaves_files_that_are_not_shards_alone(self):
        os.makedirs(os.path.join(self.dir, "gene"), exist_ok=True)
        keep = os.path.join(self.dir, "gene", "README.txt")
        with open(keep, "w", encoding="utf-8") as handle:
            handle.write("not mine")
        self.write([row(scope_id="JAK2")])
        self.assertTrue(os.path.exists(keep), "only .json shards should be cleared")


if __name__ == "__main__":
    unittest.main()
