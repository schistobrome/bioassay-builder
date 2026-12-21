"""The three typefaces are served from this repository (no network, never writes).

Until 21 December 2026 docs\\index.html linked Google's stylesheet, which was the only third-party
request the page made. The font files now live in docs\\fonts\\ and the @font-face blocks are at the
top of docs\\app.css.

Three things can go wrong quietly, and each is checked here.

  A face that points at a file that is not there. The browser does not complain: it falls back to a
  system font, and the page still looks like a page. TestEveryFaceHasItsFile resolves every src.

  The link creeping back, or another one arriving. The point of the change is that a visitor's
  browser talks to nobody but this site, and one <link> undoes that. TestNothingIsFetchedFromAnyoneElse
  checks the markup and the stylesheet.

  Data arriving that the kept subsets do not cover. Four of Google's seven subsets were dropped after
  mapping every character in the 6,412 published files against their ranges -- nothing fell in
  cyrillic, cyrillic-ext or vietnamese, and symbols2 covers box-drawing and spacing characters only.
  That was true of the data as it stood. TestTheKeptSubsetsStillCoverTheData re-checks it against
  whatever is published now, so a protein or an author name bringing in a new script is a test
  failure rather than a word that renders in Times New Roman on somebody's screen.

Five characters the page uses are in no Google subset at all -- the up-right arrow on an external
link, the warning sign, >= , <= and the tilde operator. They rendered in a system font before this
change and they still do; they are listed in UNCOVERED so the subset check does not flag them.
"""
import os
import re
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOCS = os.path.join(ROOT, "docs")
MARKUP = os.path.join(DOCS, "index.html")
CSS = os.path.join(DOCS, "app.css")
FONTS = os.path.join(DOCS, "fonts")

# What the stylesheet asks of each family, and what Google's CSS declared for the old <link>.
EXPECTED = {"IBM Plex Sans": {"400", "500", "600"},
            "IBM Plex Mono": {"400", "500"},
            "Fraunces": {"500", "600"}}

# Already in no subset before the change, so not a sign that anything was dropped wrongly.
UNCOVERED = {0x2197, 0x26A0, 0x2265, 0x2264, 0x223C}


def read(path):
    with open(path, encoding="utf-8") as handle:
        return handle.read()


def faces():
    """Every @font-face in app.css, as a dict per block."""
    out = []
    for block in re.findall(r"@font-face\s*\{(.*?)\}", read(CSS), re.S):
        def field(name, block=block):
            m = re.search(name + r":\s*([^;]+);", block)
            return m.group(1).strip().strip("'\"") if m else None
        out.append({
            "family": field("font-family"),
            "weight": field("font-weight"),
            "style": field("font-style"),
            "display": field("font-display"),
            "range": field("unicode-range"),
            "url": (re.search(r"url\(([^)]+)\)", block) or [None, None])[1],
        })
    return out


def ranges_in_use():
    """Every codepoint the kept subsets cover, as a list of (low, high) pairs read from app.css."""
    pairs = []
    for face in faces():
        for part in face["range"].split(","):
            part = part.strip()[2:]
            if "-" in part:
                low, high = part.split("-")
                pairs.append((int(low, 16), int(high, 16)))
            else:
                pairs.append((int(part, 16), int(part, 16)))
    return pairs


def published_text_files():
    names = [os.path.join(DOCS, n) for n in
             ("index.html", "app.css", "app.js", "assay_db.json", "demo_proteins.json")]
    for sub in ("usage", "conditions", "probes"):
        root = os.path.join(DOCS, sub)
        if not os.path.isdir(root):
            continue
        for dirpath, _, files in os.walk(root):
            names.extend(os.path.join(dirpath, f) for f in files if f.endswith(".json"))
    return [n for n in names if os.path.exists(n)]


class TestEveryFaceHasItsFile(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.faces = faces()

    def test_there_are_faces_to_check(self):
        """A guard: no @font-face at all would make every check below vacuous."""
        self.assertEqual(17, len(self.faces),
                         "expected 17 @font-face blocks (Sans 3 weights x 3 subsets, Mono 2 x 2, "
                         "Fraunces 2 x 2), found %d" % len(self.faces))

    def test_each_src_resolves_to_a_woff2_that_is_really_there(self):
        for face in self.faces:
            self.assertRegex(face["url"], r"^fonts/[a-z0-9-]+\.woff2$",
                             "a src that is not a local woff2: %r" % face["url"])
            path = os.path.join(DOCS, face["url"].replace("/", os.sep))
            self.assertTrue(os.path.exists(path), "%s is declared but not in the repository" % path)
            with open(path, "rb") as handle:
                self.assertEqual(b"wOF2", handle.read(4), "%s is not woff2" % path)

    def test_no_font_file_is_left_unused(self):
        """An orphan means a subset was vendored and then not declared, which is dead weight."""
        declared = {f["url"].split("/")[-1] for f in self.faces}
        present = {n for n in os.listdir(FONTS) if n.endswith(".woff2")}
        self.assertEqual(set(), present - declared, "font files nothing points at")
        self.assertEqual(set(), declared - present, "faces pointing at files that are not here")

    def test_the_families_and_weights_are_the_ones_the_stylesheet_uses(self):
        got = {}
        for face in self.faces:
            got.setdefault(face["family"], set()).add(face["weight"])
        self.assertEqual(EXPECTED, got)

    def test_every_face_still_swaps_rather_than_blocking_the_first_paint(self):
        """The old link asked for display=swap; dropping it would hold text invisible while the font
        loads, which is a visible change on a slow connection."""
        for face in self.faces:
            self.assertEqual("swap", face["display"], "%s %s" % (face["family"], face["weight"]))
            self.assertEqual("normal", face["style"])

    def test_the_licence_travels_with_the_files(self):
        """The SIL Open Font Licence requires the notice and the licence to be redistributed."""
        text = read(os.path.join(FONTS, "OFL.txt"))
        self.assertIn("IBM Corp", text)
        self.assertIn("Fraunces Project Authors", text)
        self.assertIn("SIL OPEN FONT LICENSE Version 1.1", text)
        self.assertIn("PERMISSION & CONDITIONS", text)


class TestNothingIsFetchedFromAnyoneElse(unittest.TestCase):

    def test_the_markup_links_nothing_off_this_site(self):
        markup = read(MARKUP)
        for host in ("fonts.googleapis.com", "fonts.gstatic.com"):
            self.assertNotIn(host, markup)
        for tag in re.findall(r"<(?:link|script)[^>]*>", markup):
            url = re.search(r'(?:href|src)="([^"]+)"', tag)
            if url:
                self.assertFalse(url.group(1).startswith(("http://", "https://", "//")),
                                 "the markup loads %s from another site" % url.group(1))

    def test_the_stylesheet_fetches_nothing_off_this_site(self):
        css = read(CSS)
        self.assertNotIn("@import", css)
        for url in re.findall(r"url\(([^)]+)\)", css):
            self.assertFalse(url.strip("'\"").startswith(("http://", "https://", "//")),
                             "app.css loads %s from another site" % url)

    def test_the_only_remaining_outside_links_are_ones_a_reader_clicks(self):
        """Links a visitor chooses to follow are fine; a resource the browser fetches on its own is
        not, which is the distinction this change is about."""
        markup = read(MARKUP)
        self.assertEqual(0, len(re.findall(r'<link[^>]*href="https?://', markup)))


class TestTheKeptSubsetsStillCoverTheData(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.pairs = ranges_in_use()
        cls.files = published_text_files()

    def test_the_scan_really_read_the_published_files(self):
        self.assertGreater(len(self.files), 1000,
                           "only %d published files found" % len(self.files))

    def test_the_ranges_kept_are_latin_latin_ext_and_greek(self):
        subsets = set(re.findall(r"/\*\s*([a-z0-9-]+)\s*\*/\s*@font-face", read(CSS)))
        self.assertEqual({"latin", "latin-ext", "greek"}, subsets)

    def test_greek_is_only_there_for_the_body_font(self):
        """Google offers a greek subset for IBM Plex Sans alone; the mono and display faces have
        none, which is why Greek letters in those contexts already fall back."""
        greek = [f for f in faces() if "0370" in (f["range"] or "")]
        self.assertTrue(greek)
        self.assertEqual({"IBM Plex Sans"}, {f["family"] for f in greek})

    def test_no_published_character_falls_outside_the_kept_subsets(self):
        covered = self.pairs
        seen = set()
        for path in self.files:
            for ch in read(path):
                if ord(ch) > 127:
                    seen.add(ord(ch))
        missing = sorted(cp for cp in seen
                         if cp not in UNCOVERED
                         and not any(low <= cp <= high for low, high in covered))
        self.assertEqual([], missing,
                         "the published data now uses %s, which no vendored subset covers, so those "
                         "characters render in a system font: either vendor the subset they belong "
                         "to or accept the fallback and add them to UNCOVERED"
                         % ["U+%04X %r" % (cp, chr(cp)) for cp in missing])

    def test_the_characters_that_were_never_covered_are_still_only_those_five(self):
        """If one of these starts being covered, the comment above is out of date."""
        covered = self.pairs
        for cp in UNCOVERED:
            self.assertFalse(any(low <= cp <= high for low, high in covered),
                             "U+%04X is covered now, so it should come out of UNCOVERED" % cp)
