"""The page is loaded in a browser and driven, instead of being read as text (no network, never writes).

Every other test that touches docs/app.js reads it as a string. tests/test_page_files.py checks the
script tag's position, tests/test_page_classifier.py re-implements classifyProtein in Python and
compares the two, and the rest assert that some sentence appears in the source. None of them runs a
single line of it, so none of them can tell whether the page still works.

That gap is not theoretical. A source-text test passes when the code it is checking for has been
deleted, as long as the string it greps for survives somewhere else in the file -- a call to
`_lpNote()` and the declaration `function _lpNote(){` both contain "_lpNote()". It also passes when
the code is present and throws on line one.

So these tests open the real page in a real browser and look at what came out.

How it works, and why each piece is the way it is.

  A local HTTP server, not file://. The page fetches assay_db.json, demo_proteins.json and its
  shards with relative URLs, and a file:// origin refuses those as cross-origin. The server hands
  out docs/ exactly as published, so what the browser sees is the shipped bytes.

  UniProt is made unreachable, on purpose. Resolving a gene name goes to rest.uniprot.org, which
  would make these tests slow, flaky, dependent on somebody else's uptime, and a source of outbound
  traffic on every CI run. Chrome's host resolver is told that name does not exist, so lookup()
  falls into the built-in-copy path it already has for an offline visitor, and the three proteins in
  docs/demo_proteins.json (BRD4, GLP1R, HDAC1) resolve from the file. That path is worth exercising
  for its own sake: it is what a visitor behind a failing network gets.

  Share links are the way state is set. Everything the page can show is reachable from a fragment
  (p, a, e, r, c, sc, av, i, pl, o, pn, u), because that is what the copy-link button writes. So a
  test states a view as a URL and reads the result, with no driver protocol in between.

  One synthetic page for the things a URL cannot reach. Opening a card's details and adding to the
  plan are clicks, and which cards are open is deliberately not in the link. /__pagetest__.html is
  docs/index.html with two scripts added and nothing else changed: a recorder in front of app.js
  that collects anything thrown, and a driver after it that clicks what the query string names and
  then writes what it found into hidden divs. TestTheHarnessIsTheRealPage pins that it adds those
  two scripts and alters nothing else, because a harness that quietly patched the page under test
  would make every assertion here worthless.

  The driver reads live properties, not just markup. $("sort").value and $("unspec").disabled are
  JavaScript properties that never appear in the serialised DOM, so a `read` parameter asks the
  browser for them by name. That is how syncControls() is checked: restoring a link has to push the
  choices back onto the controls, and a dumped DOM alone cannot see whether it did.

  Every case asserts __done. Chrome dumps whatever DOM exists when its time budget runs out, so a
  page that died half way through still produces output. The driver writes __done last; a missing
  one means the run did not finish and the assertions below it would be reading a corpse.

Cost: about a second per distinct URL, and the DOMs are cached per URL, so the whole file is a few
seconds. It needs a Chrome or Chromium binary. Without one the tests skip, which keeps the suite
usable on a machine that has no browser -- except in CI, where PAGE_TESTS_REQUIRE_BROWSER=1 turns
the skip into a failure, so the one place that must never silently stop running them cannot.
"""
import functools
import html as html_mod
import http.server
import io
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
import threading
import unittest
import urllib.parse

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOCS = os.path.join(ROOT, "docs")
MARKUP = os.path.join(DOCS, "index.html")
HARNESS = "/__pagetest__.html"
APP_TAG = '<script src="app.js"></script>'

# Fail fast and in one place rather than letting a renamed demo protein surface as eight unrelated
# assertion failures about missing cards.
DEMO = os.path.join(DOCS, "demo_proteins.json")

RECORD = """<script>
/* Added by tests/test_page_runs.py. Collects anything the page throws, and runs before app.js so
   that a failure during its very first statements is still recorded. */
window.__err=[];
addEventListener("error",function(e){window.__err.push("error: "+(e.message||e.type))});
addEventListener("unhandledrejection",function(e){
  var r=e.reason;window.__err.push("rejection: "+((r&&r.message)||r));});
</script>
"""

DRIVE = """<script>
/* Added by tests/test_page_runs.py. Clicks what ?drive= names, answers what ?probe= and ?read=
   ask, and writes the answers into hidden divs for the test to read out of the dumped DOM. */
(function(){
  function put(id,text){var d=document.createElement("div");d.id=id;d.textContent=text;
    d.setAttribute("hidden","");document.body.appendChild(d);}
  function sleep(ms){return new Promise(function(r){setTimeout(r,ms)});}
  function parts(name){
    var v=new URLSearchParams(location.search).get(name)||"";
    return v.split(";").filter(function(s){return s.length});
  }
  async function waitFor(sel,ms){
    var end=Date.now()+ms;
    while(Date.now()<end){
      var el=null;try{el=document.querySelector(sel)}catch(e){return "bad selector"}
      if(el)return el;
      await sleep(25);
    }
    return null;
  }
  /* app.js is an async function that awaits its fetches, so at the moment this script is parsed the
     page is still the bare markup: reading a property here would report the state before boot. Wait
     for the DOM to stop changing instead of for any particular element, so this knows nothing about
     what the page is supposed to end up looking like. */
  async function settled(ms){
    var last=-1,same=0,end=Date.now()+ms;
    while(Date.now()<end){
      var now=document.body.innerHTML.length;
      if(now===last){if(++same>=3)return true;}else{same=0;last=now;}
      await sleep(50);
    }
    return false;
  }
  (async function(){
    var log=[],steps=parts("drive");
    if(!await settled(8000))log.push("NEVER SETTLED before the first step");
    for(var i=0;i<steps.length;i++){
      var el=await waitFor(steps[i],8000);
      if(!el||el==="bad selector"){log.push("MISSING "+steps[i]);break;}
      el.click();
      log.push("clicked "+steps[i]);
      if(!await settled(8000))log.push("NEVER SETTLED after "+steps[i]);
    }
    put("__drivelog",log.join(" | "));
    /* JSON, not key=value pairs: a CSS selector is full of = and quotes, so anything flatter would
       need the test to guess where the key ended. */
    var probe={};
    parts("probe").forEach(function(s){
      try{probe[s]=!!document.querySelector(s)}catch(e){probe[s]="bad selector"}
    });
    put("__probe",JSON.stringify(probe));
    var got={};
    parts("read").forEach(function(s){
      var at=s.lastIndexOf("@"),el=null;
      try{el=document.querySelector(s.slice(0,at))}catch(e){got[s]="bad selector";return}
      got[s]=el?String(el[s.slice(at+1)]):"no such element";
    });
    put("__read",JSON.stringify(got));
    put("__hash",location.hash);
    put("__err",(window.__err||[]).join(" | "));
    put("__done","yes");       /* last on purpose: its absence means the run did not finish */
  })();
})();
</script>
"""

BROWSERS = ("google-chrome", "google-chrome-stable", "chromium", "chromium-browser", "chrome")
WINDOWS_BROWSERS = (
    r"C:\Program Files\Google\Chrome\Application\chrome.exe",
    r"C:\Program Files (x86)\Google\Chrome\Application\chrome.exe",
    r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
)


def read(path):
    with io.open(path, encoding="utf-8") as handle:
        return handle.read()


def find_browser():
    """A Chrome-family binary, or None. $CHROME wins so a machine with an odd install can say where."""
    named = os.environ.get("CHROME") or os.environ.get("CHROME_PATH")
    if named:
        return named if os.path.exists(named) else shutil.which(named)
    for name in BROWSERS:
        found = shutil.which(name)
        if found:
            return found
    for path in WINDOWS_BROWSERS:
        if os.path.exists(path):
            return path
    return None


def harness_html():
    """docs/index.html with the recorder in front of app.js and the driver behind it."""
    html = read(MARKUP)
    if html.count(APP_TAG) != 1:
        raise AssertionError(
            "tests/test_page_runs.py looks for exactly one %s in docs/index.html and found %d. The "
            "page's script tag was renamed or duplicated; fix APP_TAG here." % (APP_TAG, html.count(APP_TAG)))
    return html.replace(APP_TAG, RECORD + APP_TAG + DRIVE)


class _Handler(http.server.SimpleHTTPRequestHandler):
    """docs/ as published, plus the one synthetic path. Silent: the suite's output is the result."""

    def log_message(self, *args):
        pass

    def do_GET(self):
        if urllib.parse.urlparse(self.path).path == HARNESS:
            body = harness_html().encode("utf-8")
            self.send_response(200)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)
            return
        return http.server.SimpleHTTPRequestHandler.do_GET(self)


_server = None
_base = None
_browser = None
_skip = None
_cache = {}


def setUpModule():
    """One server and one browser lookup for the whole file; the per-URL DOMs are cached below."""
    global _server, _base, _browser, _skip
    _browser = find_browser()
    if not _browser:
        _skip = ("No Chrome or Chromium binary was found, so the page cannot be run. Set $CHROME to "
                 "one to run these tests.")
        if os.environ.get("PAGE_TESTS_REQUIRE_BROWSER"):
            raise AssertionError(
                _skip + " PAGE_TESTS_REQUIRE_BROWSER is set, which says this machine is one where "
                "these tests must not be skipped (CI sets it in .github/workflows/pages.yml). "
                "Install a browser there or drop the variable.")
        return
    handler = functools.partial(_Handler, directory=DOCS)
    _server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    threading.Thread(target=_server.serve_forever, daemon=True).start()
    _base = "http://127.0.0.1:%d" % _server.server_address[1]


def tearDownModule():
    if _server is not None:
        _server.shutdown()
        _server.server_close()


def dump(path, fragment="", drive="", probe="", read_props="", budget=20000):
    """Load one URL in a headless browser and return the DOM it ended up with.

    Cached on the whole URL: several tests asking about the same view cost one browser launch.
    """
    query = [(k, v) for k, v in (("drive", drive), ("probe", probe), ("read", read_props)) if v]
    url = _base + path + (("?" + urllib.parse.urlencode(query)) if query else "") + fragment
    if url in _cache:
        return _cache[url]
    profile = tempfile.mkdtemp(prefix="pagetest-chrome-")
    try:
        out = os.path.join(profile, "dom.html")
        command = [
            _browser, "--headless=new", "--disable-gpu", "--no-sandbox", "--disable-dev-shm-usage",
            "--disable-default-apps", "--no-first-run", "--disable-extensions", "--mute-audio",
            # The one piece of network the page would otherwise reach for. ~NOTFOUND fails the
            # lookup immediately instead of waiting out a connection timeout.
            "--host-resolver-rules=MAP rest.uniprot.org ~NOTFOUND",
            "--virtual-time-budget=%d" % budget, "--user-data-dir=" + profile, "--dump-dom", url,
        ]
        with io.open(out, "wb") as handle:
            subprocess.run(command, stdout=handle, stderr=subprocess.DEVNULL, timeout=180, check=False)
        dom = io.open(out, encoding="utf-8", errors="replace").read()
    finally:
        shutil.rmtree(profile, ignore_errors=True)
    _cache[url] = dom
    return dom


def text_of(html):
    """Markup to readable text, scripts dropped: for asserting on sentences a visitor would read."""
    without = re.sub(r"<script.*?</script>", " ", html, flags=re.S)
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", without)).strip()


def field(dom, name):
    """One of the driver's hidden divs.

    Unescaped, because the driver writes with textContent and the serialised DOM therefore carries
    &amp; for every & -- which matters: the one field most worth reading is a URL fragment.
    """
    found = re.search(r'<div id="__%s"[^>]*>(.*?)</div>' % name, dom, re.S)
    return html_mod.unescape(found.group(1).strip()) if found else None


def answers(dom, name):
    """One of the driver's JSON fields, keyed by the selector the test asked about."""
    raw = field(dom, name)
    if raw is None:
        raise AssertionError(
            "the driver wrote no __%s field, so the run did not get that far. Driver log: %r"
            % (name, field(dom, "drivelog")))
    return json.loads(raw)


def cards(dom):
    """The entry ids of the assay cards on the page, in the order they are rendered."""
    return re.findall(r'<article class="card[^"]*" id="a-([A-Za-z0-9]+)"', dom)


def hidden(dom, element_id):
    """Whether an element carries the hidden attribute, which is how the page shows and hides."""
    found = re.search(r'<[a-z]+[^>]*\bid="%s"((?:\s+[a-z-]+(?:="[^"]*")?)*)\s*>' % element_id, dom)
    if not found:
        raise AssertionError("no element with id=%r in the page" % element_id)
    return " hidden" in found.group(1) or found.group(1).endswith("hidden")


class PageCase(unittest.TestCase):
    """Shared setUp: skip when there is no browser, and refuse to assert on an unfinished run."""

    def setUp(self):
        if _skip:
            self.skipTest(_skip)

    def finished(self, dom):
        self.assertEqual("yes", field(dom, "done"),
                         "the driver did not reach the end of its run, so the DOM below is "
                         "whatever existed when the browser gave up. Driver log: %r. Errors: %r"
                         % (field(dom, "drivelog"), field(dom, "err")))
        self.assertEqual("", field(dom, "err") or "",
                         "the page threw while rendering this view")
        return dom


class TestTheHarnessIsTheRealPage(PageCase):
    """If the harness differed from the published page, nothing else in this file would mean much."""

    def test_it_adds_two_scripts_and_changes_nothing_else(self):
        rebuilt = harness_html().replace(RECORD, "").replace(DRIVE, "")
        self.assertEqual(read(MARKUP), rebuilt,
                         "the harness page is not docs/index.html plus the two added scripts")

    def test_the_added_scripts_do_not_touch_the_page_under_test(self):
        """They may observe and click. They may not reach into anything the page owns.

        Checked against the code with its comments stripped, since the comments are where the added
        scripts explain themselves and naturally name app.js.
        """
        code = [re.sub(r"/\*.*?\*/", "", block, flags=re.S) for block in (DRIVE, RECORD)]
        for forbidden in ("app.js", "assay_db", "D.", "S.", "fetch(", "localStorage"):
            for block in code:
                with self.subTest(token=forbidden):
                    self.assertNotIn(forbidden, block)

    def test_the_driver_only_ever_reads_the_page_it_does_not_rewrite_it(self):
        """It appends its own divs to the body. It must not assign into anything already there."""
        code = re.sub(r"/\*.*?\*/", "", DRIVE, flags=re.S)
        self.assertNotIn(".innerHTML=", code)
        self.assertNotIn(".textContent=", code.replace("d.textContent=text", ""))

    def test_the_three_offline_proteins_are_the_ones_these_tests_name(self):
        """These tests resolve genes from this file, so a rename here is their problem, not a mystery."""
        self.assertEqual(["BRD4", "GLP1R", "HDAC1"], sorted(json.loads(read(DEMO))))


class TestCIStillRequiresABrowser(unittest.TestCase):
    """Deliberately not a PageCase: this one has to run on the machine that has no browser.

    Skipping is the right answer for a contributor without Chrome, and the wrong answer in CI, where
    it would mean the only tests that run the page quietly stopped running and everything stayed
    green. The workflow says so with an environment variable, and dropping that variable would be an
    invisible change -- so it is pinned here rather than left to be noticed.
    """

    WORKFLOW = os.path.join(ROOT, ".github", "workflows", "pages.yml")

    def test_the_workflow_sets_the_variable_that_turns_the_skip_into_a_failure(self):
        said = read(self.WORKFLOW)
        self.assertIn("PAGE_TESTS_REQUIRE_BROWSER", said,
                      "the test step in %s no longer requires a browser, so these tests would skip "
                      "in CI and the page would stop being run at all" % self.WORKFLOW)

    def test_the_variable_is_on_the_step_that_runs_the_tests(self):
        """On another step it would be set for a process that never reads it."""
        steps = read(self.WORKFLOW).split("- name:")
        running = [s for s in steps if re.search(r"^\s*run:.*\bpytest\b", s, re.M)]
        self.assertEqual(1, len(running), "expected exactly one step that runs pytest")
        self.assertIn("PAGE_TESTS_REQUIRE_BROWSER", running[0])

    def test_the_variable_actually_does_something_in_this_file(self):
        """Guards the pairing: a renamed variable here would leave the workflow setting nothing."""
        self.assertIn("PAGE_TESTS_REQUIRE_BROWSER", read(os.path.abspath(__file__)))


class TestThePageRuns(PageCase):

    def test_the_empty_page_loads_and_throws_nothing(self):
        dom = self.finished(dump(HARNESS))
        self.assertFalse(hidden(dom, "welcome"), "the welcome panel should be the first thing shown")
        self.assertTrue(hidden(dom, "results"), "results should be hidden until a protein is chosen")
        self.assertEqual([], cards(dom), "no assay cards belong on the empty page")

    def test_the_database_loaded(self):
        """The failure branch in app.js replaces main with 'Could not load the database'."""
        dom = dump(HARNESS)
        self.assertNotIn("Could not load the database", dom)
        self.assertIn("Curated assay database last reviewed", dom,
                      "the header line is written by JavaScript from meta, so its absence means the "
                      "script did not get as far as reading the database")

    def test_the_lookup_box_was_enabled_by_the_script(self):
        """It ships disabled, and only the script that gives it behaviour turns it on."""
        got = answers(dump(HARNESS, read_props="#prot@disabled;#lookup@disabled;#prot@placeholder"),
                      "read")
        self.assertEqual("false", got["#prot@disabled"])
        self.assertEqual("false", got["#lookup@disabled"])
        self.assertEqual("Gene name or UniProt accession", got["#prot@placeholder"])

    def test_the_published_page_runs_too_not_only_the_harness(self):
        """No added scripts at all: the artifact as served, driven by nothing but its own URL."""
        dom = dump("/", "#p=GLP1R&a=P43220&e=activation")
        self.assertIn("GLP1R", dom)
        self.assertGreater(len(cards(dom)), 0, "a share link on the published page rendered no cards")
        self.assertNotIn("Could not load the database", dom)


class TestAShareLinkRestoresTheView(PageCase):

    def view(self):
        return self.finished(dump(HARNESS, "#p=BRD4&a=O60885&e=inhibition"))

    def test_the_protein_is_resolved_and_the_results_are_shown(self):
        dom = self.view()
        self.assertTrue(hidden(dom, "welcome"))
        self.assertFalse(hidden(dom, "results"))
        self.assertIn("Bromodomain-containing protein 4", dom)
        self.assertIn("O60885", dom)

    def test_it_came_from_the_built_in_copy_because_uniprot_was_unreachable(self):
        """Pins the offline path these tests depend on, so it cannot rot unnoticed."""
        dom = self.view()
        self.assertIn("Showing the built-in copy of BRD4", dom)
        self.assertIn("built-in example copy", dom)

    def test_cards_were_chosen_for_this_protein(self):
        dom = self.view()
        got = cards(dom)
        self.assertGreater(len(got), 4, "BRD4 should match more than a handful of entries")
        self.assertEqual(len(got), len(set(got)), "an entry was rendered twice")

    def test_the_construct_defaults_to_the_whole_protein(self):
        dom = self.view()
        self.assertIn("Construct 1-1362 (full length)", text_of(dom))

    def test_a_range_in_the_link_is_applied(self):
        dom = self.finished(dump(HARNESS, "#p=BRD4&a=O60885&e=inhibition&r=58-169"))
        body = text_of(dom)
        self.assertIn("Construct 58-169", body)
        self.assertNotIn("Construct 1-1362", body)

    def test_the_address_bar_is_rewritten_to_a_canonical_link(self):
        """writeHash() runs on every render, so the link a visitor would copy is the one it builds."""
        dom = self.finished(dump(HARNESS, "#p=BRD4&a=O60885&e=inhibition"))
        self.assertEqual("#p=BRD4&a=O60885&e=inhibition", field(dom, "hash"))

    def test_a_default_is_not_written_into_the_link(self):
        """Only values that differ from the default are written, which is what keeps links short."""
        dom = self.finished(dump(HARNESS, "#p=BRD4&a=O60885&e=inhibition"))
        for key in ("&i=", "&sc=", "&av=", "&c=", "&o=", "&pn=", "&u="):
            self.assertNotIn(key, field(dom, "hash"))


class TestDegradationShowsItsEvidence(PageCase):
    """Degradation asks the usage data for the pooled `any` view.

    It used to ask for a view that did not exist, and every card on the whole Degradation path lost
    its occurrence share, its readout ranking and its plate breakdown. The view was added to the
    pipeline (EFFECT_VIEWS in scripts/build_database.py) and tests/test_effect_views.py pins that
    the data holds every view the page can name -- but only by reading both as text. This runs it.
    """

    def view(self):
        return self.finished(dump(HARNESS, "#p=BRD4&a=O60885&e=degradation"))

    def test_the_cards_carry_pooled_usage_and_not_nothing(self):
        dom = self.view()
        self.assertGreater(len(cards(dom)), 4)
        self.assertIn("all directions", dom,
                      "no card reported pooled usage, which is what Degradation reads")
        self.assertGreater(dom.count('<span class="pill">all directions</span>'), 1)

    def test_the_readout_ranking_is_populated(self):
        """"Most used" is drawn from the same rows, so it is the other half of the same failure."""
        said = text_of(self.view())
        self.assertIn("Most used for BRD4:", said)
        self.assertRegex(said, r"Most used for BRD4: [^·]*\d+%",
                         "the readout ranking rendered with no shares on it")

    def test_the_pooling_is_disclosed_rather_than_silent(self):
        dom = self.view()
        self.assertIn("Campaign records do not label degradation, so usage shares here pool all "
                      "directions", text_of(dom))

    def test_the_degrader_specific_entries_are_offered(self):
        """The whole point of the path: assays that only make sense for a degrader."""
        shown = cards(self.view())
        for entry in ("U3", "U4"):
            self.assertIn(entry, shown)

    def test_those_entries_say_they_have_no_counts_rather_than_showing_zero(self):
        dom = self.view()
        self.assertIn("no campaign data yet", dom)
        self.assertNotIn("0% of 0 HTS campaigns", dom)

    def test_the_evidence_line_reports_the_campaigns_it_found(self):
        """The cards survive a wrong view name, because usageFor() falls back to the pooled rows
        whatever effView() asked for. The line above them does not: it reads the view directly, and
        a view the data does not hold turns it into a denial that the evidence exists at all. So
        this is the assertion that notices effView() asking for the wrong thing.
        """
        said = text_of(self.view())
        self.assertRegex(said, r"Behind this page: [\d,]+ public campaigns for BRD4",
                         "the summary does not report any campaigns for a protein that has 587")
        self.assertNotIn("No public campaign for BRD4 is labeled degradation", said)
        self.assertNotIn("No public screening campaign for BRD4 is in this database", said)

    def test_the_unspecified_toggle_is_disabled_because_pooling_is_the_only_view(self):
        """A live property. It is set by JavaScript and never appears in the markup."""
        got = answers(dump(HARNESS, "#p=BRD4&a=O60885&e=degradation", read_props="#unspec@disabled"),
                      "read")
        self.assertEqual("true", got["#unspec@disabled"])

    def test_it_is_enabled_again_for_an_ordinary_direction(self):
        got = answers(dump(HARNESS, "#p=BRD4&a=O60885&e=inhibition", read_props="#unspec@disabled"),
                      "read")
        self.assertEqual("false", got["#unspec@disabled"])


class TestThePooledFallbackFillsThinDirections(PageCase):
    """usageFor() tries four tiers: this protein in this direction, its class in this direction,
    then the same two against the pooled `any` view. The last two are what puts a number on a card
    for a protein that has barely been screened in the direction the visitor chose.

    It needs a view that actually depends on them, which neither BRD4 inhibition nor BRD4
    degradation does -- the first has direction-specific data throughout and the second asks for the
    pooled view to begin with. GLP1R inhibition does: four of its assays have nothing but pooled
    rows. Without that case, removing both fallback tiers changes nothing any test looks at.
    """

    def view(self):
        return self.finished(dump(HARNESS, "#p=GLP1R&a=P43220&e=inhibition"))

    def test_the_summary_counts_the_assays_that_only_have_pooled_data(self):
        self.assertRegex(text_of(self.view()),
                         r"GLP1R: \d+ assays have inhibition-specific usage data for this protein"
                         r".*?\d+ only have data pooled over all directions",
                         "no assay here reported falling back to the pooled view")

    def test_those_cards_carry_a_meter_rather_than_an_empty_one(self):
        """`std none` is the class the meter gets when there is no number to show at all."""
        dom = self.view()
        self.assertIn('<span class="pill">all directions</span>', dom)
        self.assertRegex(dom, r'<div class="sbar"><i[^>]*style="width:\d+%"',
                         "no occurrence bar was drawn on any card")


class TestTheNumbersOnACardAddUp(PageCase):
    """The occurrence sentence is arithmetic done in the browser, so check the browser's answer."""

    SENTENCE = re.compile(
        r"([\d.]+)% of ([\d,]+) HTS campaigns with a determinable assay type measured the function "
        r"this assay measures \(([\d,]+) did; ([\d,]+) found in total\)")

    def opened(self):
        return self.finished(dump(HARNESS, "#p=BRD4&a=O60885&e=inhibition",
                                  drive="#a-E4 [data-open]"))

    def test_the_details_opened(self):
        dom = self.opened()
        self.assertEqual("clicked #a-E4 [data-open]", field(dom, "drivelog"))
        self.assertIn("<dt>Why use it</dt>", dom, "the card body did not render")

    def test_the_share_is_what_the_two_counts_divide_to(self):
        dom = self.opened()
        found = self.SENTENCE.search(text_of(dom))
        self.assertIsNotNone(found, "no occurrence sentence on the opened card")
        share, classifiable, using, total = found.groups()
        classifiable, using, total = (int(x.replace(",", "")) for x in (classifiable, using, total))
        self.assertGreater(classifiable, 0)
        # Math.round in the page rounds a half up; Python's round() rounds a half to even, so the
        # comparison is done the way JavaScript does it rather than the way Python would.
        self.assertEqual(int(math.floor(100.0 * using / classifiable + 0.5)), int(float(share)),
                         "the percentage shown is not what the counts it quotes divide to")

    def test_the_counts_nest_the_way_they_must(self):
        dom = self.opened()
        share, classifiable, using, total = self.SENTENCE.search(text_of(dom)).groups()
        classifiable, using, total = (int(x.replace(",", "")) for x in (classifiable, using, total))
        self.assertLessEqual(using, classifiable,
                            "more campaigns used the assay than could be classified at all")
        self.assertLessEqual(classifiable, total,
                             "more campaigns were classifiable than were found")

    def test_the_counts_are_the_published_ones_and_not_invented(self):
        """The quoted denominator has to be a number that is actually in the shard for this entry."""
        dom = self.opened()
        _, classifiable, _, _ = self.SENTENCE.search(text_of(dom)).groups()
        shard = json.loads(read(os.path.join(DOCS, "usage", "gene", "BRD4.json")))
        column = shard["columns"].index("classifiable")
        entry = shard["columns"].index("entry_id")
        published = {row[column] for row in shard["rows"] if row[entry] == "E4"}
        self.assertIn(int(classifiable.replace(",", "")), published,
                      "the denominator on the card is not one of the values published for E4")

    def test_the_readout_shares_are_percentages_and_not_blanks(self):
        dom = self.opened()
        body = re.search(r"<dt>Readouts</dt><dd>(.*?)</dd>", dom, re.S)
        self.assertIsNotNone(body)
        self.assertRegex(body.group(1), r"\d+%")


class TestTheFiltersFilter(PageCase):

    def test_restricting_the_category_drops_the_other_categories(self):
        everything = self.finished(dump(HARNESS, "#p=BRD4&a=O60885&e=inhibition"))
        one = self.finished(dump(HARNESS, "#p=BRD4&a=O60885&e=inhibition&c=biophysical_binding"))
        self.assertLess(len(cards(one)), len(cards(everything)),
                        "narrowing to one category did not remove anything")
        self.assertGreater(len(cards(one)), 0)
        for other in ("Biochemical HTS", "Cell-based functional", "Orthogonal confirmation"):
            self.assertNotIn('<span class="pill">%s</span>' % other, one)
        self.assertIn('<span class="pill">Biophysical binding</span>', one)

    def test_restricting_to_cell_free_drops_the_cell_based_cards(self):
        dom = self.finished(dump(HARNESS, "#p=BRD4&a=O60885&e=inhibition&sc=free"))
        self.assertGreater(len(cards(dom)), 0)
        self.assertNotIn('<span class="pill cell">cell-based</span>', dom)

    def test_an_empty_set_in_a_link_really_means_empty(self):
        """`c=none` is how the link says 'every category unticked', which must show no cards."""
        dom = self.finished(dump(HARNESS, "#p=BRD4&a=O60885&e=inhibition&c=none"))
        self.assertEqual([], cards(dom))
        self.assertFalse(hidden(dom, "results"), "the results panel should still be on screen")

    def test_the_controls_are_pushed_back_into_step_with_a_restored_link(self):
        """syncControls(). The sort value is a property; the plate choice is an attribute."""
        dom = dump(HARNESS, "#p=HDAC1&a=Q13547&e=inhibition&pl=384&o=standard",
                   probe='#plates [data-p="384"][aria-pressed="true"]', read_props="#sort@value")
        self.finished(dom)
        self.assertEqual("standard", answers(dom, "read")["#sort@value"],
                         "the sort control still shows the default after a link asked for another")
        self.assertIs(True, answers(dom, "probe")['#plates [data-p="384"][aria-pressed="true"]'],
                      "the 384-well choice in the link is not shown as chosen on the control")


class TestThePlan(PageCase):

    def added(self):
        return self.finished(dump(HARNESS, "#p=BRD4&a=O60885&e=inhibition",
                                  drive="#a-E4 [data-plan]"))

    def test_adding_marks_the_card_and_fills_the_plan(self):
        dom = self.added()
        self.assertEqual(1, len(re.findall(r'<article class="card inplan', dom)))
        self.assertIn("E4", field(dom, "hash"), "the plan is not in the shareable link")

    def test_the_plan_arrives_from_a_link_without_any_clicking(self):
        dom = self.finished(dump(HARNESS, "#p=BRD4&a=O60885&e=inhibition&pn=E4.G1"))
        self.assertEqual(2, len(re.findall(r'<article class="card inplan', dom)))

    def test_an_entry_that_does_not_exist_is_dropped_from_the_plan(self):
        dom = self.finished(dump(HARNESS, "#p=BRD4&a=O60885&e=inhibition&pn=E4.NOSUCHENTRY"))
        self.assertEqual(1, len(re.findall(r'<article class="card inplan', dom)))
        self.assertNotIn("NOSUCHENTRY", field(dom, "hash"))


class TestALinkThatCannotBeOpened(PageCase):
    """The one way this feature could mislead, which app.js calls out in a comment of its own."""

    def view(self):
        return self.finished(dump(HARNESS, "#p=NOTAGENE&a=X99999&e=inhibition"))

    def test_it_shows_nothing_rather_than_another_protein(self):
        dom = self.view()
        self.assertEqual([], cards(dom), "a failed lookup left assay cards on screen")
        self.assertTrue(hidden(dom, "results"))
        self.assertFalse(hidden(dom, "welcome"))

    def test_it_says_which_name_failed_and_leaves_it_ready_to_retry(self):
        dom = self.view()
        self.assertIn("which could not be loaded", text_of(dom))
        self.assertEqual("NOTAGENE", answers(dump(HARNESS, "#p=NOTAGENE&a=X99999&e=inhibition",
                                                  read_props="#prot@value"), "read")["#prot@value"])

    def test_a_junk_fragment_is_survived(self):
        dom = self.finished(dump(HARNESS, "#=&&&p&%ZZ=1&e=%E0%A4%A"))
        self.assertFalse(hidden(dom, "welcome"))
        self.assertEqual([], cards(dom))

    def test_unknown_choices_in_a_link_are_dropped_and_the_rest_is_kept(self):
        """An old link naming a retired category loses that choice, not the whole view."""
        dom = self.finished(dump(
            HARNESS, "#p=BRD4&a=O60885&e=inhibition&c=bogus&o=bogus&pl=777&sc=nonsense"))
        self.assertGreater(len(cards(dom)), 0, "the recognised part of the link was thrown away too")
        self.assertIn("Bromodomain-containing protein 4", dom)


class TestTheProvenanceLineIsComputed(PageCase):
    """The header share and the definition are built from meta.label_paths at run time.

    tests/test_label_paths.py checks that the code to do it is in the file. This checks the number
    the browser actually printed, against the block it was supposed to read.
    """

    def test_the_header_quotes_the_published_share(self):
        dom = dump(HARNESS)
        meta = json.loads(read(os.path.join(DOCS, "assay_db.json")))["meta"]["label_paths"]
        if not meta:
            self.skipTest("this build published no label_paths block")
        axis = meta["axes"]["function"]
        want = int(math.floor(100.0 * axis["inferred_only"] / axis["labeled"] + 0.5))
        line = re.search(r'<div class="dbdate">(.*?)</div>', dom, re.S)
        self.assertIsNotNone(line, "the header line is missing")
        self.assertIn("%d%% of campaign functions inferred from the protein" % want, line.group(1))

    def test_the_definition_is_on_the_page_with_its_counts(self):
        dom = dump(HARNESS)
        meta = json.loads(read(os.path.join(DOCS, "assay_db.json")))["meta"]["label_paths"]
        if not meta:
            self.skipTest("this build published no label_paths block")
        found = re.search(r"<dt>How a campaign gets a function label</dt>\s*<dd[^>]*>(.*?)</dd>",
                          dom, re.S)
        self.assertIsNotNone(found, "the definition was not rendered")
        said = text_of(found.group(1))
        self.assertIn("{:,}".format(meta["axes"]["function"]["labeled"]), said)
        self.assertIn("{:,}".format(meta["campaigns"]), said)


def browse_section(dom):
    """The browse list's own markup, so a test cannot accidentally assert on the rest of the page."""
    start = dom.find('<section id="browse"')
    if start < 0:
        raise AssertionError("there is no browse section in the page")
    end = dom.find("</section>", start)
    return dom[start:end if end > 0 else len(dom)]


def browse_body(dom):
    """Just the listed rows, without the heading and the banner.

    The banner is where the view explains what it is NOT showing ("no occurrence percentages"), so a
    test for an absent word has to look at the rows alone or it finds the explanation.
    """
    section = browse_section(dom)
    start = section.find('<div id="browsebody"')
    if start < 0:
        raise AssertionError("the browse section has no body")
    return section[start:]


def browse_rows(dom):
    """The entry ids listed in the browse view, in render order."""
    return re.findall(r'<details class="brow" id="b-([A-Za-z0-9]+)"', browse_section(dom))


class TestTheWholePlaybookView(PageCase):
    """Browsing the playbook with no protein chosen.

    The risk this view carries is presentational and is named in the plan item itself: a list of 128
    entries with no usage numbers must not look like a result that came back empty. So the tests
    below check what it does NOT show as carefully as what it does -- no cards, no meters, no
    percentages -- and that it cannot be on screen at the same time as a real recommendation.
    """

    @classmethod
    def entries(cls):
        return json.loads(read(os.path.join(DOCS, "assay_db.json")))["assays"]

    def test_the_welcome_panel_offers_it_and_the_click_opens_it(self):
        dom = self.finished(dump(HARNESS, drive="#browseopen",
                                 probe="#browse .brow;.welcome #browseopen"))
        self.assertTrue(answers(dom, "probe")[".welcome #browseopen"],
                        "the button is not on the welcome panel")
        self.assertTrue(answers(dom, "probe")["#browse .brow"], "no rows were rendered")
        self.assertFalse(hidden(dom, "browse"))
        self.assertTrue(hidden(dom, "welcome"), "the welcome panel is still showing underneath")
        self.assertTrue(hidden(dom, "results"))

    def test_it_lists_every_entry_in_the_database_exactly_once(self):
        dom = self.finished(dump(HARNESS, drive="#browseopen"))
        listed = browse_rows(dom)
        want = sorted(a["entry_id"] for a in self.entries())
        self.assertEqual(want, sorted(listed))
        self.assertEqual(len(listed), len(set(listed)), "an entry is listed twice")

    def test_it_says_it_is_not_a_recommendation(self):
        dom = self.finished(dump(HARNESS, drive="#browseopen"))
        said = text_of(browse_section(dom))
        self.assertIn("not a recommendation", said)
        self.assertIn("Look up a target", said)
        self.assertIn("%d assay types" % len(self.entries()), said)

    def test_it_shows_no_cards_no_meters_and_no_percentages(self):
        """Everything a card says about fit answers "for this protein", and there is no protein.

        Asserted on the rows, not the whole section: the banner's job is to say that occurrence
        percentages are missing, so it contains the word this test is looking for the absence of.
        """
        body = browse_body(self.finished(dump(HARNESS, drive="#browseopen")))
        self.assertNotIn('class="card', body)
        self.assertNotIn('class="meter', body)
        self.assertNotIn("occurrence", body.lower())
        self.assertNotIn("not typical for your plate format", body)
        self.assertNotRegex(text_of(body), r"\d%",
                            "a percentage reached a view that has no protein to compute one from")

    def test_the_groups_are_the_three_stages_and_add_up(self):
        dom = self.finished(dump(HARNESS, drive="#browseopen"))
        section = browse_section(dom)
        counts = [int(n) for n in re.findall(r"<h3>[^<(]+\((\d+)\)</h3>", section)]
        self.assertEqual(3, len(counts), "expected one group per stage")
        self.assertEqual(len(self.entries()), sum(counts),
                         "the group counts do not add up to the database")

    def test_hts_suitability_is_shown_only_where_it_was_measured(self):
        """It is counted per assay type from public deposits, so it is honest with no protein --
        but only for the entries that have enough records to carry a level."""
        db = json.loads(read(os.path.join(DOCS, "assay_db.json")))
        measured = len(db["screening_stats"])
        section = browse_section(self.finished(dump(HARNESS, drive="#browseopen")))
        self.assertEqual(len(db["assays"]) - measured,
                         len(re.findall(r"<span>HTS not measured</span>", section)))
        self.assertIn("%d of %d entries" % (measured, len(db["assays"])), text_of(section))

    def test_a_link_opens_it_directly_and_the_address_says_so(self):
        dom = self.finished(dump(HARNESS, fragment="#b=1"))
        self.assertFalse(hidden(dom, "browse"))
        self.assertTrue(browse_rows(dom))
        self.assertIn("b=1", field(dom, "hash"))

    def test_choosing_a_protein_closes_it(self):
        """A link that names both must show the recommendations, not the catalogue beside them."""
        dom = self.finished(dump(HARNESS, fragment="#b=1&p=BRD4&a=O60885&e=inhibition"))
        self.assertTrue(hidden(dom, "browse"),
                        "the catalogue is on screen next to a real result")
        self.assertFalse(hidden(dom, "results"))
        self.assertTrue(cards(dom), "no cards were rendered for BRD4")
        self.assertNotIn("b=1", field(dom, "hash"),
                         "the address still says browse, so copying this link would open the wrong view")

    def test_the_back_button_returns_to_the_welcome_panel(self):
        dom = self.finished(dump(HARNESS, drive="#browseopen;#browseclose"))
        self.assertTrue(hidden(dom, "browse"))
        self.assertFalse(hidden(dom, "welcome"))
        self.assertEqual("", field(dom, "hash"))

    def test_a_row_expands_to_the_entry_s_own_facts(self):
        dom = self.finished(dump(HARNESS, drive="#browseopen;#b-K1 > summary",
                                 read_props="#b-K1@open"))
        self.assertEqual("true", answers(dom, "read")["#b-K1@open"])
        body = re.search(r'<details class="brow" id="b-K1".*?</details>',
                         browse_section(dom), re.S)
        self.assertIsNotNone(body)
        said = text_of(body.group(0))
        for label in ("Measures", "Why use it", "Readouts", "Applies to"):
            with self.subTest(field=label):
                self.assertIn(label, said)
        k1 = [a for a in self.entries() if a["entry_id"] == "K1"][0]
        self.assertIn(k1["readouts"][0][:30], said)

    def test_nothing_renders_as_undefined(self):
        section = browse_section(self.finished(dump(HARNESS, drive="#browseopen")))
        said = text_of(section)
        for bad in ("undefined", "NaN", "[object Object]"):
            with self.subTest(token=bad):
                self.assertNotIn(bad, said)


# ----------------------------------------------------------- methods the playbook does not describe

def gap_note(dom):
    """The block listing methods no entry on screen names, or "" when the page shows none."""
    found = re.search(r'<details class="papers gaps".*?</details>', dom, re.S)
    return found.group(0) if found else ""


def gap_items(dom):
    """[(method name, the campaign count shown beside it)] from the note."""
    out = []
    for li in re.findall(r"<li>(.*?)</li>", gap_note(dom), re.S):
        found = re.match(r'\s*(.*?)\s*<span class="meta">([\d,]+)\s+campaign', li, re.S)
        if found:
            out.append((found.group(1).replace("&amp;", "&").strip(),
                        int(found.group(2).replace(",", ""))))
    return out


def gap_methods(dom):
    return [name for name, _ in gap_items(dom)]


def published_db():
    with io.open(os.path.join(DOCS, "assay_db.json"), encoding="utf-8") as handle:
        return json.load(handle)


def published_gaps(class_id):
    """What data/class_readouts.csv published for a class, as the page receives it."""
    return {g["technology"]: g for g in (published_db()["class_readouts"] or {}).get(class_id, [])}


# The classes these two demo proteins actually hold. Spelled out because getting one wrong makes a
# check pass against the generic entries alone and prove far less than it looks like it proves.
BRD4_CLASSES = ["epigenetic_reader"]
HDAC1_CLASSES = ["epigenetic_deacetylase"]


class TestMethodsThePlaybookDoesNotDescribe(PageCase):
    """The page says which methods campaigns used for the target's class that no entry here names.

    The published table carries counts and no verdict; coverage is decided in the page, against the
    entries it offers for the protein on screen. These tests are mostly about that decision being
    made correctly and stated honestly, because the claim "we do not have this" is one a reader will
    believe without being able to check it.
    """

    def hdac1(self):
        return self.finished(dump(HARNESS, "#p=HDAC1&a=Q13547&e=inhibition"))

    def brd4(self):
        return self.finished(dump(HARNESS, "#p=BRD4&a=O60885&e=inhibition"))

    def test_it_appears_and_names_methods(self):
        got = gap_methods(self.hdac1())
        self.assertTrue(got, "no gap note rendered for HDAC1")
        self.assertIn("Radiometric", got)

    def test_a_method_an_entry_on_screen_names_is_not_called_missing(self):
        """E4 and E9 both name TR-FRET, and they are offered for BRD4. Nothing in the epigenetic
        eraser entries names it, so HDAC1 sees it listed. Same published row, opposite answers:
        this is the reason coverage is decided here rather than stored in the table."""
        self.assertIn("TR-FRET / HTRF", published_gaps(BRD4_CLASSES[0]))
        self.assertNotIn("TR-FRET / HTRF", gap_methods(self.brd4()))
        self.assertIn("TR-FRET / HTRF", gap_methods(self.hdac1()))

    def test_every_method_it_names_really_is_named_by_no_entry_offered(self):
        """The claim, checked against the published playbook rather than against the page's own
        working: for each listed method, no entry of the protein's classes names it."""
        db = published_db()
        pats = {label: re.compile(p, re.I) for label, p in db["readout_labels"]}
        for classes, dom in ((HDAC1_CLASSES, self.hdac1()), (BRD4_CLASSES, self.brd4())):
            offered = [a for a in db["assays"] if set(a["classes"]) & (set(classes) | {"generic"})]
            # A wrong class id would leave only the generic entries here and make the loop below
            # prove almost nothing, so the fixture is checked before it is used.
            self.assertGreater(len(offered), 8, classes)
            self.assertTrue(gap_methods(dom), classes)
            for name in gap_methods(dom):
                self.assertIn(name, pats, "the page named a method with no published pattern")
                hit = [a["entry_id"] for a in offered for item in a["readouts"]
                       if pats[name].search(item)]
                self.assertEqual([], hit, "%s is listed as missing but %s names it" % (name, hit))

    def test_a_method_no_entry_names_is_the_only_kind_it_lists(self):
        """The other direction: every published method the note leaves out is one an entry does
        name. Without this, a note that simply listed nothing would pass the test above."""
        db = published_db()
        pats = {label: re.compile(p, re.I) for label, p in db["readout_labels"]}
        offered = [a for a in db["assays"]
                   if set(a["classes"]) & (set(HDAC1_CLASSES) | {"generic"})]
        shown = set(gap_methods(self.hdac1()))
        left_out = set(published_gaps(HDAC1_CLASSES[0])) - shown
        self.assertTrue(left_out, "nothing was left out, so this proves nothing")
        for name in left_out:
            hit = [a["entry_id"] for a in offered if any(pats[name].search(i) for i in a["readouts"])]
            self.assertTrue(hit, "%s is not listed as missing, but no entry names it" % name)

    def test_the_count_is_the_sole_label_one_not_the_bigger_number(self):
        """`campaigns` counts every campaign that used the method, including ones already on the page
        under another readout. Quoting it would overstate the gap, often by several times."""
        published = published_gaps(HDAC1_CLASSES[0])
        checked = 0
        for name, shown in gap_items(self.hdac1()):
            self.assertIn(name, published)
            checked += 1
            self.assertEqual(published[name]["sole"], shown)
            self.assertLessEqual(shown, published[name]["campaigns"])
        self.assertGreater(checked, 0, "no listed method could be matched to the published table")
        self.assertTrue(any(published[n]["campaigns"] > published[n]["sole"]
                            for n, _ in gap_items(self.hdac1())),
                        "no listed method has a larger campaign count, so this proves nothing")

    def test_it_says_what_the_list_is_and_is_not(self):
        said = text_of(gap_note(self.hdac1()))
        self.assertIn("not a recommendation", said)
        self.assertIn("no entry has been written for it", said)

    def test_it_starts_closed_so_it_cannot_crowd_the_recommendations(self):
        note = gap_note(self.hdac1())
        self.assertTrue(note)
        self.assertNotRegex(note[:60], r"<details[^>]*\sopen")

    def test_the_catalogue_view_shows_no_such_note(self):
        """No protein is chosen there, so there is no class to be missing anything from."""
        self.assertEqual("", gap_note(self.finished(dump(HARNESS, drive="#browseopen"))))

    def test_nothing_renders_as_undefined(self):
        said = text_of(gap_note(self.hdac1()))
        for bad in ("undefined", "NaN", "[object Object]"):
            with self.subTest(token=bad):
                self.assertNotIn(bad, said)


if __name__ == "__main__":
    unittest.main()
