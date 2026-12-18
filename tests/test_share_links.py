"""The URL fragment that makes a result shareable (no network, never writes).

Why this file exists
--------------------
Every choice on the page used to live only in memory, so a result could be passed on as a screenshot
and nothing else. docs/index.html now writes the state into the URL fragment and reads it back:
writeHash() packs it, parseHash() and applyHash() unpack it. That round trip rests on two things
neither function can check for itself, and both of them break quietly rather than loudly.

The separator. Members of a set are joined with "." -- `pn=E4.G1.T1`, `pl=384.1536`. That is safe only
for as long as nothing that can appear in the fragment contains ".", "&", "=" or "#". Most of those
values are keys written into the page by hand, but the plan carries entry_ids straight out of
data/assays.csv. An entry called "E4.1" would split into two ids on the way back, both unknown, and
readSet() would drop them and show a plan the link did not ask for. Nothing else in the project cares
what an entry_id looks like, so nothing else would notice.

The two halves drifting. writeHash() names each field it writes and applyHash() names each field it
reads, in separate lists. Add a filter to one and forget the other and the link still works -- it
simply loses that one choice, or carries a key nobody reads. A shared link that silently drops the
construct range is worse than one that errors, because the recipient has no way to tell.

What is pinned here:

  * TestFragmentValuesStaySeparable -- nothing that can go into the fragment contains a separator,
    checked against the real data and against the page's own vocabularies.
  * TestTheTwoHalvesAgree -- every field written is read back, and every field read is written.
  * TestItStaysOutOfTheHistory -- replaceState, not pushState: a filter click is not navigation.
  * TestTheLinkIsValidated -- a value from outside is checked against the page's vocabulary before it
    is used, which is what keeps a stale or hand-edited link from showing a half-applied view.
"""
import csv
import os
import re
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# The page is two files since 2026-12-18. This test needs both: writeHash() and applyHash() are in
# app.js, while the effect buttons, the plate buttons and the sort select -- whose values are exactly
# what the fragment carries -- are markup in index.html. Which file a string landed in is not what
# any check here is about, so they are read as one.
MARKUP = os.path.join(ROOT, "docs", "index.html")
SCRIPT = os.path.join(ROOT, "docs", "app.js")
PAGE = "docs/index.html + docs/app.js"      # for the messages below
ASSAYS_CSV = os.path.join(ROOT, "data", "assays.csv")

SEPARATORS = ".&=# "          # "." joins set members, "&" pairs, "=" key from value; "#" opens the
                              # fragment and a space ends a URL in most mail and chat clients


def page_source():
    out = []
    for path in (MARKUP, SCRIPT):
        with open(path, encoding="utf-8") as handle:
            out.append(handle.read())
    return "\n".join(out)


def write_hash_body(src):
    body = re.search(r"function writeHash\(\)\{(.*?)\n\}", src, re.S)
    assert body, "writeHash() not found in %s -- this test needs updating" % PAGE
    return body.group(1)


def apply_hash_body(src):
    body = re.search(r"async function applyHash\(raw\)\{(.*?)\n\}\nconst lookupVia", src, re.S)
    assert body, "applyHash() not found in %s -- this test needs updating" % PAGE
    return body.group(1)


def keys_written(src):
    """Each field writeHash() puts in the fragment, read off its q.push calls."""
    return set(re.findall(r'q\.push\(\["(\w+)"', write_hash_body(src)))


def keys_read(src):
    """Each field applyHash() takes back out, read off its uses of the parsed object."""
    return set(re.findall(r"\bh\.(\w+)\b", apply_hash_body(src)))


def dom_values(src, attr):
    """Values of a data- attribute in the page's markup, which are what the fragment carries for the
    instrument, plate and effect groups."""
    return set(re.findall(r'data-%s="([^"]*)"' % attr, src))


def object_keys(src, name):
    """The keys of one of the page's small vocabulary objects (CATS, SCOPES, AVAIL)."""
    block = re.search(r"const %s = \{(.*?)\};" % name, src, re.S)
    assert block, "%s not found in %s -- this test needs updating" % (name, PAGE)
    return set(re.findall(r'(?:^|,|\{)\s*(\w+)\s*:', block.group(1)))


def sort_values(src):
    row = re.search(r'<select id="sort">(.*?)</select>', src, re.S)
    assert row, "the sort select was not found in %s -- this test needs updating" % PAGE
    return set(re.findall(r'value="([^"]*)"', row.group(1)))


def entry_ids():
    with open(ASSAYS_CSV, newline="", encoding="utf-8-sig") as handle:
        return [(r.get("entry_id") or "").strip() for r in csv.DictReader(handle)]


class TestFragmentValuesStaySeparable(unittest.TestCase):
    """Nothing that can reach the fragment may contain a character the fragment uses structurally."""

    @classmethod
    def setUpClass(cls):
        cls.src = page_source()

    def assert_separable(self, values, what, key):
        bad = sorted(v for v in values if any(c in v for c in SEPARATORS))
        self.assertEqual(bad, [], "%s contains a character the URL fragment uses to separate "
                                  "values: %s. These are written into the fragment as %s=a.b.c, so "
                                  "one of them would split in two on the way back and be dropped as "
                                  "unrecognised, giving the recipient of a link a different view "
                                  "from the sender." % (what, bad, key))

    def test_entry_ids_survive_the_plan_list(self):
        ids = entry_ids()
        self.assertTrue(ids, "read no entry_id out of data/assays.csv")
        self.assert_separable(ids, "an entry_id in data/assays.csv", "pn")

    def test_entry_ids_are_letters_and_digits_only(self):
        """Stricter than the separator check and deliberately so: this is the invariant the fragment
        relies on, and it is cheaper to hold here than to discover from a link that came back wrong.
        Nothing else in the project constrains the shape of an entry_id."""
        odd = sorted(i for i in entry_ids() if not re.match(r"^[A-Za-z0-9_]+$", i))
        self.assertEqual(odd, [], "entry_id(s) %s are not plain letters, digits and underscores. "
                                  "They travel in a shared link's plan list; anything else needs "
                                  "percent-encoding, which writeHash() does not do." % odd)

    def test_the_instrument_keys_survive(self):
        vals = dom_values(self.src, "i")
        self.assertTrue(vals, "found no data-i attributes; the parser needs updating")
        self.assert_separable(vals, "an instrument key", "i")

    def test_the_plate_keys_survive(self):
        vals = dom_values(self.src, "p")
        self.assertTrue(vals, "found no data-p attributes; the parser needs updating")
        self.assert_separable(vals, "a plate-format key", "pl")

    def test_the_effect_keys_survive(self):
        vals = dom_values(self.src, "v")
        self.assertTrue(vals, "found no data-v attributes; the parser needs updating")
        self.assert_separable(vals, "an effect key", "e")

    def test_the_tag_group_keys_survive(self):
        for name, key in (("CATS", "c"), ("SCOPES", "sc"), ("AVAIL", "av")):
            vals = object_keys(self.src, name)
            self.assertTrue(vals, "parsed no keys out of %s" % name)
            self.assert_separable(vals, "a %s key" % name, key)

    def test_the_sort_values_survive(self):
        self.assert_separable(sort_values(self.src), "a sort option", "o")

    def test_nothing_is_called_none(self):
        """"none" is the sentinel for a group the user emptied, which is not the same as a group left
        at its default and so cannot simply be omitted. A real key spelled "none" would be read back
        as "the user cleared this group"."""
        groups = {"instruments": dom_values(self.src, "i"),
                  "plate formats": dom_values(self.src, "p"),
                  "categories": object_keys(self.src, "CATS"),
                  "assay settings": object_keys(self.src, "SCOPES"),
                  "availability": object_keys(self.src, "AVAIL"),
                  "plan entries": set(entry_ids())}
        clashes = sorted(g for g, vals in groups.items() if "none" in vals)
        self.assertEqual(clashes, [], "%s contains a value spelled \"none\", which writeHash() uses "
                                      "to mean the group was emptied" % clashes)


class TestTheTwoHalvesAgree(unittest.TestCase):
    """writeHash() and applyHash() name their fields separately; they must name the same ones."""

    @classmethod
    def setUpClass(cls):
        cls.src = page_source()

    def test_every_field_written_is_read_back(self):
        lost = sorted(keys_written(self.src) - keys_read(self.src))
        self.assertEqual(lost, [], "writeHash() puts %s in the fragment but applyHash() never reads "
                                   "them, so a shared link carries those choices and silently drops "
                                   "them when it is opened." % lost)

    def test_every_field_read_is_written(self):
        unwritable = sorted(keys_read(self.src) - keys_written(self.src))
        self.assertEqual(unwritable, [], "applyHash() reads %s out of the fragment but writeHash() "
                                         "never writes them, so nothing the page produces can "
                                         "restore them." % unwritable)

    def test_the_protein_travels_as_both_name_and_accession(self):
        """The accession is what identifies the protein on the way back, because a gene symbol also
        matches synonyms and UniProt's relevance order is not stable -- the trap resolveAccession()
        already works around. Losing it would let a link drift onto a different protein."""
        written = keys_written(self.src)
        self.assertIn("p", written, "the gene symbol is what makes a link readable")
        self.assertIn("a", written, "the accession is what makes a link exact")
        self.assertRegex(apply_hash_body(self.src), r"h\.a\s*\?\s*await\s+lookupVia\(h\.a\)",
                         "applyHash() must try the accession before the gene symbol, or a link can "
                         "resolve to a protein that merely shares a synonym")


class TestItStaysOutOfTheHistory(unittest.TestCase):
    def test_the_address_bar_is_replaced_and_not_pushed(self):
        """Ticking a filter is not navigation. With pushState the back button would walk back through
        every tag the user clicked instead of leaving the page."""
        src = page_source()
        self.assertNotIn("history.pushState", src,
                         "pushState would turn the back button into an undo stack for filters")
        self.assertIn("history.replaceState", src,
                      "writeHash() must keep the address bar in step with the view")

    def test_the_fragment_is_rebuilt_rather_than_appended_to(self):
        """location.pathname+location.search, so a second write replaces the fragment instead of
        producing a URL with two of them."""
        self.assertRegex(write_hash_body(page_source()),
                         r"location\.pathname\+location\.search",
                         "writeHash() must rebuild the URL, not append to the current one")


class TestTheLinkIsValidated(unittest.TestCase):
    """A fragment is input from outside the page, including from a link someone edited by hand."""

    @classmethod
    def setUpClass(cls):
        cls.src = page_source()
        cls.apply = apply_hash_body(cls.src)

    def test_the_decode_cannot_take_the_page_down(self):
        """decodeURIComponent throws URIError on a half-typed escape such as "%ZZ", which is exactly
        what a hand-edited link contains. One bad pair must cost that pair and nothing more."""
        body = re.search(r"function parseHash\(raw\)\{(.*?)\n\}", self.src, re.S)
        self.assertTrue(body, "parseHash() not found -- this test needs updating")
        self.assertRegex(body.group(1), r"try\{[^}]*decodeURIComponent",
                         "the decode must be guarded, or a malformed link throws before any of it "
                         "is applied")

    def test_each_single_valued_field_is_checked_against_the_page(self):
        for field, vocabulary in (("h.e", "EFFECT_KEYS"), ("h.o", "SORT_KEYS")):
            self.assertRegex(self.apply, re.escape(field) + r"[^;]*" + vocabulary + r"\.has\(",
                             "%s comes from the link and must be checked against %s before it is "
                             "used, or a stale link leaves the page in a state it has no control "
                             "for" % (field, vocabulary))

    def test_each_set_valued_field_goes_through_the_checked_reader(self):
        for field in ("h.i", "h.sc", "h.av", "h.c", "h.pl", "h.pn"):
            self.assertIn("readSet(%s," % field, self.apply,
                          "%s must go through readSet(), which drops members this version of the "
                          "app does not have" % field)

    def test_the_choices_are_reset_before_a_link_is_applied(self):
        """Opening a second link in the same tab fires hashchange rather than reloading. Without the
        reset the new link would be merged into the old view and show neither."""
        self.assertIn("resetChoices()", self.apply,
                      "applyHash() must start from the defaults")
        self.assertRegex(
            self.src, r"function resetChoices\(\)\{\s*refill\(",
            "resetChoices() must refill the sets in place: mkTags() hands its Set to a click "
            "handler that closes over that object, so assigning a new Set would leave the tags "
            "toggling a set nothing reads")

    def test_a_protein_that_will_not_load_clears_the_one_on_screen(self):
        """Otherwise the previous protein's recommendations stay on screen under an address naming a
        different one, which is the one way a shared link could actively mislead."""
        self.assertRegex(self.apply, r"if\(!key\)\{[^}]*S\.prot=null",
                         "a link whose protein cannot be loaded must fall back to the empty state")


if __name__ == "__main__":
    unittest.main()
