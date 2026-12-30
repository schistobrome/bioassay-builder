# BioAssay Builder

App that scientists can use to simplify strategy for choosing which assays (biochemistry, biophysics, functional) to develop for a target protein and desired effect (e.g. inhibition, activation) that sources data from UniProt and PubChem Bioassay.

> [!NOTE]
> Work in progress! Project using Claude and public data to make assay selection easy and clear

[https://schistobrome.github.io/bioassay-builder/](https://schistobrome.github.io/bioassay-builder/)

The data lives in plain tables (CSV files) in `data/`. A script checks them and builds one file, `docs/assay_db.json`, which the website reads.

| File | Item |
|---|---|
| `data/assays.csv` | one assay type (a generic method) |
| `data/kits.csv` | one commercial kit or service |
| `data/usage_stats.csv` | how often assay is used in one scope (gene or function class) |
| `data/screening_stats.csv` | one assay type's measured HTS suitability, counted from public screening deposits |
| `data/citations.csv` | a paper or study supporting assay or mechanism |
| `data/function_classes.csv` | a protein functional domain or class |
| `data/readout_labels.csv` | one readout technology: the words that name it in `assays.csv` readouts (one row per technology term in `scripts/term_table.csv`) |
| `data/probes.csv` | one chemical probe and one of its targets, from the Chemical Probes Portal |
| `data/config.json` | settings (weights, thresholds) and the attribution the page renders |

Lists inside a cell are separated by `;`. Levels are exactly: very_low, low, moderate, high, very_high.

Four of these tables are generated rather than curated, and are rewritten wholesale by a script
instead of being reviewed row by row: `usage_stats.csv` and `condition_stats.csv` (by
`scripts/build_database.py`), `probes.csv` (by `scripts/probes_from_portal.py`) and
`screening_stats.csv` (by `scripts/screening_from_pubchem.py`). Curated claims still reach
`assays.csv` and `kits.csv` only through a `review/NN_*` chunk the owner applies.

One section of `docs/assay_db.json` does not come from `data/`. The build also reads the paper
crawl's own logs (`crawl/evidence.csv` and `crawl/paper_links.csv`) and publishes, per gene, the
open-access papers an assay record was read out of, with a link to each. The page shows them under
"Papers read for GENE" beside that protein. That is provenance: it changes no recommendation,
rating or percentage, and no quoted text is published. See
[docs/PAPER_CRAWL.md](docs/PAPER_CRAWL.md).

Every view on the page is a link. The address bar always holds what is on screen — the protein and
its accession, the construct range, the direction, and any filter, plate format, instrument,
ordering or plan item changed from its default — so a result can be sent to a colleague as a URL
rather than a screenshot. `.../bioassay-builder/#p=EGFR&a=P00533&r=712-979&e=inhibition` opens EGFR's
kinase domain with inhibition chosen. Defaults are left out, the protein is identified by its
accession so a link cannot drift onto another gene with the same synonym, and opening one looks the
protein up again, so the recommendations are recomputed from the current database rather than frozen
at the time the link was made. Nothing is stored on a server: the part after `#` is never sent to
one. Pinned by [tests/test_share_links.py](tests/test_share_links.py).

## Data sources and attribution

This project is built on public resources. Please cite them, not us, when their data informs your work.

### The Chemical Probes Portal

[www.chemicalprobes.org](https://www.chemicalprobes.org)

An expert review-based public resource for assessing, selecting and using chemical probes. It
provides per-target probe recommendations with expert ratings for use in cells and in organisms,
the mechanism of action, potency and the assay it was measured in, and a recommended control
compound — together with a curated list of compounds judged *unsuitable* as probes. We use it to
name a real reference and control compound for the protein a user looks up, in place of a generic
"control inhibitor".

**Licence.** The Portal's site footer licenses the resource under
[CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/), and its FAQ states that the whole
database may be downloaded. No page on the site sets out redistribution terms in prose, so the
footer licence is what we rely on. Share-alike means a dataset derived from it inherits BY-SA; this
project already carries ChEMBL data under CC BY-SA 3.0, so that is not a new condition here. The
Portal's `/terms-of-use` and `/about` pages return 404 as of 2026-12-01.

Please cite the Portal's current paper, which is what its home page asks for:

- Sarper M, Sanfelice D, et al. *The Chemical Probes Portal—2026: expanding and enhancing this
  expert review-based public resource to sustain chemical probe selection and application in
  bioscience.* Nucleic Acids Research, 2026; gkag1180.
  [doi:10.1093/nar/gkag1180](https://doi.org/10.1093/nar/gkag1180)

Earlier Portal papers, which its FAQ and cite-us page still list:

- Sanfelice D, et al. *The Chemical Probes Portal – 2024.* Nucleic Acids Research, 2025;
  53(D1):D1663–D1669. [doi:10.1093/nar/gkae1062](https://doi.org/10.1093/nar/gkae1062)
- Antolin AA, et al. *The Chemical Probes Portal: an expert review-based public resource to empower
  chemical probe assessment, selection and use.* Nucleic Acids Research, 2023; 51(D1):D1492–D1502.
  [doi:10.1093/nar/gkac909](https://doi.org/10.1093/nar/gkac909)
- Arrowsmith C, et al. *The promise and peril of chemical probes.* Nature Chemical Biology, 2015;
  11(8):536–541. [doi:10.1038/nchembio.1867](https://doi.org/10.1038/nchembio.1867)

**How it reaches the app.** The export is kept under `data/public/chemical_probes_portal/`
(gitignored, like every other `data/public/` source), so each machine needs its own copy.
`py scripts\probes_from_portal.py` converts it to `data/probes.csv`, one row per probe-target pair,
and `tools/build_db.py` publishes it as the `probes` section of `docs/assay_db.json`. The page shows
it under "Chemical probes for GENE" beside that protein, filtered to the effect direction the user
chose, with the credit and licence rendered in the block itself — which is where someone reading an
expert rating needs to be told whose rating it is. Ratings, mechanisms, potencies and control
compounds are the Portal's; they change no recommendation, assay rating or percentage of ours.
Without the export the build still works and the page simply shows no probes.

### Bioactivity and literature sources

Licence and citation lines below were read from each resource's own pages, or from NCBI's
E-utilities, on **2026-11-30**. Two licences could not be retrieved and are marked as such rather
than guessed — check those before redistributing their data.

#### ChEMBL

[www.ebi.ac.uk/chembl](https://www.ebi.ac.uk/chembl/) — assay descriptions and campaign records
behind the usage statistics.

**Licence: CC BY-SA 3.0 Unported.** "The ChEMBL data is made available on a Creative Commons
Attribution-Share Alike 3.0 Unported License"
([ChEMBL interface documentation, Data Licensing](https://chembl.gitbook.io/chembl-interface-documentation/about)).
Share-alike applies, so a derived dataset carries the same obligation. Access to the web interface is
additionally covered by [EMBL-EBI's Terms of Use](https://www.ebi.ac.uk/about/terms-of-use/).

Please cite:

- Zdrazil B, Felix E, Hunter F, Manners EJ, Blackshaw J, Corbett S, de Veij M, Ioannidis H,
  Mendez Lopez D, Mosquera JF, Magarinos MP, Bosc N, Arcila R, Kizilören T, Gaulton A, Bento AP,
  Adasme MF, Monecke P, Landrum GA, Leach AR. *The ChEMBL Database in 2023: a drug discovery
  platform spanning multiple bioactivity data types and time periods.* Nucleic Acids Research, 2024;
  52(D1):D1180–D1192. [doi:10.1093/nar/gkad1004](https://doi.org/10.1093/nar/gkad1004)
  (ChEMBL's own page still shows this as the ahead-of-print `gkad1004`; the pagination above is the
  final record.)
- To reference a specific release, ChEMBL asks for the release DOI from its
  [Downloads page](https://chembl.gitbook.io/chembl-interface-documentation/downloads) — currently
  CHEMBL37, [doi:10.6019/CHEMBL.database.37](https://doi.org/10.6019/CHEMBL.database.37)

#### PubChem BioAssay

[pubchem.ncbi.nlm.nih.gov](https://pubchem.ncbi.nlm.nih.gov/) — assay descriptions and campaign
records.

**Licence: no single licence; depositor-dependent.** PubChem is named in
[NCBI's Policies and Disclaimers](https://www.ncbi.nlm.nih.gov/home/about/policies/) among resources
that "incorporate material contributed or licensed by individuals, companies, or organizations that
may be protected by U.S. and foreign copyright laws", and "All persons reproducing, redistributing,
or making commercial use of this information are expected to adhere to the terms and conditions
asserted by the copyright holder." Material created by or for the US government is public domain,
with acknowledgment of NLM requested. **BioAssay records are deposited by third parties, so no
blanket reuse right should be assumed.**

Please cite:

- Kim S, Chen J, Cheng T, Gindulyte A, He J, He S, Li Q, Shoemaker BA, Thiessen PA, Yu B,
  Zaslavsky L, Zhang J, Bolton EE. *PubChem 2027 update.* Nucleic Acids Research, 2026; online ahead
  of print. [doi:10.1093/nar/gkag1164](https://doi.org/10.1093/nar/gkag1164)

When scripting against NCBI, their policies page asks for no more than 3 requests per second, bulk
work off-peak, and the `tool` parameter set — see `scripts/download_bulk.py` and `pubchem_local.py`,
which prefer the bulk FTP files over the API for exactly this reason.

#### Europe PMC

[europepmc.org](https://europepmc.org/) — open-access papers for the literature evidence tier,
queried through the EMBL-EBI REST API at `https://www.ebi.ac.uk/europepmc/webservices/rest`.

**Licence: per article, not per database.** From the
[open access subset page](https://europepmc.org/downloads/openaccess), articles in the subset "are
still protected by copyright, but are made available under a Creative Commons license, or similar,
that generally allows more liberal redistribution and reuse than a traditional copyrighted work."
The line that matters most for reuse: "Please refer to the license statement in each article for
specific terms of use. The license terms are not identical for all articles in this subset." The
same page warns that "The majority of the full text articles in Europe PMC are subject to
traditional copyright restrictions and are not part of this subset", so only the open-access subset
is safe to mine — which is what `scripts/fetch_papers.py` restricts itself to.

The pipeline records each paper's licence in the `license` field. Across the 516 paper records
fetched so far: 347 CC BY, 120 CC BY-NC-ND, 45 CC BY-NC, 2 CC0, 1 CC BY-ND. The NC and ND terms
matter, because `crawl/evidence.csv` stores verbatim quotes from methods sections — see
[TODO.md](TODO.md) item 1.8.

Every crawl row that names a paper also carries a link to it —
`https://europepmc.org/articles/<PMCID>`, the form Europe PMC's API reports for a PMC record — and
`crawl/paper_links.csv` is the lookup from PMCID to link, DOI, journal, year and licence. Linking
to a paper carries no licence condition, so the link is the part of the evidence trail that is
always safe to publish; the quote is what item 1.8 is about.

The subset page states no attribution requirement of its own; attribution follows from each
article's licence. Europe PMC's site-wide `/Copyright` page returned HTTP 403 to our automated
request on 2026-11-30, so everything quoted here comes from the subset page.

Please cite:

- Jeffryes M, Bhatnagar R, Chandrasekaran U, Faulk L, Hassan I, Lewis-Ayling C, Mansurova M,
  Mubashar SI, Nijjer D, Palanisamy MJ, Poluru J, Roddie R, Rufai AM, Selim M, Shafique Z,
  Tirunagari S, Venkatesan A, Xing L, Parkinson H, Harrison M. *Europe PMC in 2026.* Nucleic Acids
  Research, 2026; online ahead of print.
  [doi:10.1093/nar/gkag1168](https://doi.org/10.1093/nar/gkag1168)
- Europe PMC Consortium. *Europe PMC: a full-text literature database for the life sciences and
  platform for innovation.* Nucleic Acids Research, 2015; 43(D1):D1042–D1048.
  [doi:10.1093/nar/gku1061](https://doi.org/10.1093/nar/gku1061)

#### BindingDB

[www.bindingdb.org](https://www.bindingdb.org/) — additional campaign records (optional pipeline
step 3).

**Licence: dual, depending on who curated the record.** From BindingDB's Info page: "Data imported
from ChEMBL are provided under their Creative Commons Attribution-Share Alike 3.0 Unported License.
All data curated by BindingDB staff are provided under the Creative Commons Attribution 4.0
License." So **CC BY 4.0** for BindingDB's own curation, and **CC BY-SA 3.0** for the ChEMBL-derived
subset, which carries the share-alike obligation with it.

Worth knowing when counting campaigns: BindingDB is partly a mirror of our other two sources. Its
Info page says the collection includes "data extracted from the literature and patents by the
BindingDB project, selected PubChem confirmatory BioAssays, and ChEMBL entries for which a well
defined protein target (`TARGET_TYPE='PROTEIN'`) is provided." Those records are therefore not
independent of the ChEMBL and PubChem campaigns, which is why `scripts/build_database.py`
deduplicates campaigns across sources before counting them.

> [!NOTE]
> `bindingdb.org` was unreachable from our network on 2026-11-30 — every page failed with an expired
> TLS certificate. Pipeline step 3 reads local TSV files, so it is unaffected, but downloading a
> fresh copy will fail until the certificate is renewed.

Please cite:

- Liu T, Hwang L, Burley SK, Nitsche CI, Southan C, Walters WP, Gilson MK. *BindingDB in 2024: a
  FAIR knowledgebase of protein-small molecule binding data.* Nucleic Acids Research, 2025;
  53(D1):D1633–D1644. [doi:10.1093/nar/gkae1075](https://doi.org/10.1093/nar/gkae1075)
- Gilson MK, Liu T, Baitaluk M, Nicola G, Hwang L, Chong J. *BindingDB in 2015: A public database
  for medicinal chemistry, computational chemistry and systems pharmacology.* Nucleic Acids
  Research, 2016; 44(D1):D1045–D1053.
  [doi:10.1093/nar/gkv1072](https://doi.org/10.1093/nar/gkv1072)

### Also used

Terms for these two have not been checked in this round.

| Source | Used for |
|---|---|
| [UniProt](https://www.uniprot.org/) | protein entries, EC numbers, keywords, GO function terms and domain annotations; looked up live by the website |
| [NIH Assay Guidance Manual](https://www.ncbi.nlm.nih.gov/books/NBK53196/) | assay quality targets, DMSO guidance and the compound-interference wording, cited per chapter in the app |

Vendor kit listings in `data/kits.csv` were read from vendor web pages on the date recorded in each
row. Confirm readout, format and availability on the datasheet before ordering.

## Helpers (`scripts`)
- `scripts/find_literature.py "BRD4 AlphaScreen"` finds papers (Europe PMC) and writes candidates to consider adding to data files
- `scripts/fetch_citations.py` fills titles, years and journals for the DOIs you put in `assays.csv`
- `scripts/usage_from_m2.py EGFR --m2-dir <folder>` turns labeled campaigns sourced from `m2_label.py` into usage-share rows
- `scripts/m*` staged sourcing and munging of unstructured/structured data from UniProt, CHEMBL, and PubChem BioAssay

## Running the data pipeline (Windows PowerShell)

Every step can be stopped (Ctrl+C) and rerun: finished work is skipped. `build_cache/`, `build_output/` and
`data/public/` are large and can be regenerated, so never commit them.

Every step below runs on a plain Python install with nothing added: the pipeline and the site build use
the standard library only. `requirements.txt` lists the exceptions — `pytest` to run the tests, plus two
optional extras it describes but leaves commented out. CI runs on 3.12.

| Step | Command | Reads | Writes |
|---|---|---|---|
| 1. PubChem bulk (optional, faster than the API) | `py scripts\download_bulk.py --url https://ftp.ncbi.nlm.nih.gov/pubchem/Bioassay/Extras/ --dest data\public\pubchem\Extras --only bioassays.tsv.gz,RevokedAids.gz` then `py scripts\pubchem_plan.py`, the download command it prints, then `py scripts\pubchem_local.py` | `data\public\pubchem\` | `build_cache\pubchem_bulk\` |
| 2. Fetch, label, summarize | `py scripts\build_database.py --max-minutes 240` (add `--pubchem-local` after step 1) | UniProt, ChEMBL, PubChem (internet or step 1), `data\function_classes.csv`, `scripts\term_table.csv` | `build_cache\state\`, `m1_data\`, `m2_data\`, `summary\` |
| 3. BindingDB (optional) | `py scripts\bindingdb_label.py --folder data\public\bindingdb` | BindingDB TSVs, `build_cache\m2_data\` | `build_cache\summary_bdb\` |
| 4. Plate formats and conditions | `py scripts\plate_formats.py` and `py scripts\conditions.py` | `build_cache\m1_data\` | `build_cache\plates\`, `build_cache\conditions\` |
| 5. Aggregate and merge | `py scripts\build_database.py --aggregate-only --merge --replace-m2` | everything in `build_cache\`, `data\assays.csv` | `build_output\*.csv`, `data\usage_stats.csv`, `data\condition_stats.csv` (a backup goes to `data\backup\`) |
| 5b. Chemical probes (optional) | `py scripts\probes_from_portal.py` | `data\public\chemical_probes_portal\ChemicalProbesPortal-*.csv`, `build_cache\m1_data\` | `data\probes.csv` |
| 5c. HTS suitability | `py scripts\screening_from_pubchem.py` | `build_cache\m1_data\pubchem_raw\`, `build_cache\m2_data\`, `data\assays.csv`, `data\readout_labels.csv`, `data\usage_stats.csv` | `data\screening_stats.csv` |
| 5d. Label provenance | `py tools\label_paths.py` | `build_cache\m2_data\`, `data\usage_stats.csv` | `data\label_paths.csv` |
| 5e. Methods per class | `py tools\class_readouts.py` | `build_cache\summary\`, `data\function_classes.csv`, `data\readout_labels.csv`, `data\usage_stats.csv` | `data\class_readouts.csv` |
| 6. Website data | `py tools\build_db.py` | `data\*.csv`, `data\config.json`, `crawl\` | `docs\assay_db.json` and `docs\usage\` |
| 7. Checks (optional) | `py scripts\equipment_scan.py`, `py tools\audit_gaps.py`, `py -m unittest discover -s tests` | `build_cache\`, `build_output\`, `data\` | `build_output\equipment_*.csv`, `build_output\audit\` |

`scripts\build_pipeline.py` is an older name for step 2 and translates old options.

**Run step 5d after every relabel.** The occurrence percentages are shares of campaigns "whose
function the app could identify", and a label reaches a campaign by one of four routes. Two of them
never read the assay: when no synonym matches the text, `scripts\m2_label.py` takes the label from
the domains UniProt annotates on the protein, or from its EC number. That is how **71,910 of the
204,199 labeled campaigns** got every function label they carry — about a third of the denominator
behind every percentage on the site. `py tools\label_paths.py` counts the campaigns per route into
`data\label_paths.csv`, `tools\build_db.py` publishes them as `meta.label_paths`, and the page
states the share in its header line and explains the routes under Definitions. The table is stamped
with the `method_version` the labels carry, read off `data\usage_stats.csv`; **the build fails if
that stamp disagrees with the rows**, so provenance for a previous relabel cannot ship. The file is
measured from `build_cache\m2_data\`, so a clone cannot regenerate it — it is committed instead, and
a build without it publishes nothing rather than guessing. `--check` prints the counts and writes
nothing, exiting 2 when the committed file is out of date. One result worth knowing: the fourth
route, a sentence-meaning model, has labeled nothing, because the two optional packages in
`requirements.txt` have never been installed for a build.

**The site says which methods it does not describe.** 128 entries do not cover everything public
campaigns did, and an assay that is not in the playbook is indistinguishable, to a reader, from one
nobody uses. Step 5e writes `data\class_readouts.csv`: per function class and technology, how many
campaigns used it. The site shows, under the protein's header, the methods none of the entries on
screen names.

**That file carries counts and no verdict, which is the point.** Whether the playbook covers a method
is decided at build and render time, by matching `data\readout_labels.csv` patterns against the
readouts of the entries actually offered for the protein. Coverage depends on who is looking — a
protein in two classes is shown both classes' entries, so a method either of them names is already
there — and a stored verdict would be wrong the moment somebody adds a readout to `data\assays.csv`,
in a file no clone can re-measure. Add a readout and the method stops being listed on the next build,
with nothing else to do. TR-FRET is the worked example: BRD4 does not see it listed, because E4 and
E9 name it, and HDAC1 does, because none of its twelve offered entries do.

**The number quoted is `n_campaigns_sole_label`.** A campaign's text commonly yields three technology
labels at once ("scintillation proximity" gives Radiometric, SPA and Radioligand binding together),
and if the playbook lists any one of them the campaign is already on the page. The sole-label count
takes only campaigns that named a single method, which no readout can be showing — so the figure
cannot be inflated by coverage decided elsewhere. `n_campaigns` sits beside it for the curator.
Rows need 10 sole-label campaigns to be written at all; that keeps 382 rows over 37 classes.

**The curator's version of the same question** is `build_output\readout_suggestions.csv`, below.

**The readout gap queue counts what a visitor would miss, not what a class omits.** Step 5 writes
`build_output\readout_suggestions.csv`: technologies campaigns demonstrably used for a function class
that no playbook entry for that class lists. There are **1,187** of those, and most of them are not
work. Nobody looks at a class: they look at a protein, and the page shows them the entries of every
class that protein holds. So each row also carries the split, counted in protein-campaigns:
`shown_via_another_class` (another class the protein holds lists this technology),
`riding_with_a_covered_label` (no class lists it, but the same campaign used a second readout that is
listed, so the campaign is already on the page under that one), and `this_label_alone` — the residue.
Across the whole file that residue is **723 rows and 8,475 protein-campaigns**, and the build log
prints both numbers. The last two columns name the classes and the readouts doing the covering, so a
row can be checked rather than believed. `tools\audit_gaps.py` carries the same pair per class as
`readout_suggestions_not_in_playbook` and `readout_suggestions_a_visitor_would_miss`.

Three cautions. The split is in **protein-campaigns** and `n_campaigns` beside it is in campaigns: one
campaign run against forty kinases is one campaign and forty protein-campaigns, and it is the protein
a visitor arrives with. The rows **cannot be summed** — a campaign labelled with two functions makes
two rows and is counted in both, which is why the log's figure is counted per class and technology
instead. And a technology with no `data\readout_labels.csv` row counts as covering nothing, so a
campaign riding with one of those is filed under `this_label_alone`: that overstates the residue
rather than hiding it, which is the safe direction for a work queue.

**Before you commit, run one command.** `py tools\publish_check.py` does step 6 and step 7 together
and tells you what to commit. It builds `data\` into a temporary folder and compares it with `docs\`
byte for byte; if they already match it writes nothing, since a rebuild would only restamp
`meta.built_on` and leave a diff to explain. If they differ it rebuilds `docs\` properly, runs the
tests, then lists what is waiting in the working tree, split into the data tables, the published
database and everything else — because **`data\` and `docs\` have to go in the same commit**. Add
`--check` to change nothing and only be told whether `docs\` is stale (exit 2 if it is), `--no-tests`
to skip the slow part, or `--git PATH` if `git` is not on your PATH. A build warning counts as a
failure here even though `build_db.py` carries on, because the suite asserts the committed tables
build with none. It also checks that `data\screening_stats.csv` was measured from the tables as they
now stand — see below — since that is the one table in `data\` no build regenerates. It never commits
anything and never touches `data\`. Give it time: about 40 seconds
for the comparison and about two minutes with the tests — the build takes 8 seconds and reading the
6,408 files back takes most of the rest, which on-access virus scanning accounts for.

**The page is tested by being run, not by being read.**
[tests/test_page_runs.py](tests/test_page_runs.py) serves `docs\` over a local HTTP server, opens it
in headless Chrome, drives it, and asserts on what came out. Everything else that touches
`docs\app.js` reads it as a string, which cannot tell whether the page still works: a test that greps
for `_lpNote()` passes against a file where the only remaining `_lpNote()` is the declaration
`function _lpNote(){`, and it passes just as well when the code is there and throws on line one.
Views are set through share links, because every choice the page can hold is already in the URL
fragment; the two things a link cannot reach — opening a card's details and adding to a plan — are
clicked by a driver script added to a copy of the page at `/__pagetest__.html`, which the suite pins
as `index.html` plus that script and nothing else. UniProt is made unreachable with Chrome's host
resolver, so lookups fall into the offline path the page already has and resolve the three proteins in
`docs\demo_proteins.json` — no outbound traffic, no flake, and that path gets exercised too. You need
a Chrome or Chromium on the PATH (or `$CHROME` set); without one the 43 tests skip, except in CI,
where `PAGE_TESTS_REQUIRE_BROWSER=1` makes a missing browser a failure rather than a quiet gap. They
add about 20 seconds. **A change to `docs\app.js` should be checked against these before anything
else**, because the source-reading tests will happily stay green through a page that no longer loads.

**If something fails**
- *Network errors or "STOPPED: the connection kept failing":* rerun the same command later. Downloads are cached in small pieces, so nothing is lost.
- *Proteins "parked":* they were too big for the first pass. Rerun with `--heavy-minutes 90`. `py scripts\build_database.py --status` lists them, and so does `build_output\parked_proteins.csv`.
- *"quarantined" (failed 3 runs):* `py scripts\build_database.py --retry-quarantined`.
- *You edited `scripts\term_table.csv`:* the next run relabels without downloading. A new technology term also needs a row in `data\readout_labels.csv`; `tools\build_db.py` warns until it has one, and refuses to build once the relabel puts that label into the usage data.
- *`data\usage_stats.csv` looks wrong after a merge:* copy the newest file from `data\backup\` back over it.
- *`tools\build_db.py` says "Not built":* it lists each ERROR row. Fix that row in `data\` and rerun.
- *`'...' is not an http:// or https:// URL`:* only `http://` and `https://` links are published. The
  page escapes every link it writes, but escaping a `javascript:` URL still leaves a working
  `javascript:` link, so the scheme is settled at build time instead. In a hand-curated table
  (`assays.csv`, `kits.csv`, `citations.csv`, `config.json`) this stops the build, because it is a
  typo to fix. In a generated or crawled input it is a warning and the link is left out, since nobody
  reviews those row by row. Pinned by [tests/test_url_schemes.py](tests/test_url_schemes.py).
- *A test says `docs\assay_db.json` or `docs\usage\` is not what `data\` builds:* step 6 has not been run
  since the last edit. Run `py tools\build_db.py` and commit **both** the file and the folder. `docs\`
  is what GitHub Pages serves, so what is committed there is the database visitors get; CI compares
  it with a fresh build and fails if they differ. It rebuilds with `--built-on` set to the committed
  file's own date, since `meta.built_on` is otherwise the one field that differs between two builds
  of identical data.

**The page is three files.** `docs\index.html` is the markup, `docs\app.css` the styles and
`docs\app.js` the behaviour. They were one 1,426-line file until 18 December 2026; the split moved
the bytes and changed nothing else. The order the browser loads them in is load-bearing and matches
the order the single file had: the stylesheet is linked in the head, and `app.js` is the last thing
in the body with **no `defer`, no `async` and no `type="module"`** — exactly where the inline script
sat, so the elements it looks up by id already exist when it runs. `app.js` fetches the database
itself, so nothing in the markup has to sequence the data load. Pinned by
[tests/test_page_files.py](tests/test_page_files.py), which also keeps CSS and inline scripts from
drifting back into the markup. Four tests and `tools\audit_gaps.py` read `app.js` as text to check
the page's rules against the Python that has to agree with them; if you move a function out of it,
expect those to tell you.

**The page talks to nobody but this site.** The three typefaces — IBM Plex Sans, IBM Plex Mono and
Fraunces — are served from `docs\fonts\` rather than from `fonts.googleapis.com`. Until 21 December
2026 that stylesheet link was the only third-party request the page made, so every visitor's IP
address reached Google before the first paint, and a block or an outage would have changed how the
page looks. The `@font-face` blocks at the top of `docs\app.css` are Google's own declarations with
the URL rewritten, so the family, weight, display strategy and unicode-range the browser is told
about are unchanged. Nine files, 273 KB: IBM Plex Mono has one per weight, while Sans and Fraunces
are variable fonts whose single file per subset serves every weight declared against it. Four of
Google's seven subsets were dropped after mapping every character in the 6,412 published files
against their ranges — nothing falls in cyrillic, cyrillic-ext or vietnamese, and symbols2 covers
box-drawing characters only. Greek is kept and is needed (α, β, γ, Δ, κ, θ, µ appear 138 times).
`docs\fonts\OFL.txt` carries both copyright notices and the licence, as the SIL Open Font Licence
requires. [tests/test_fonts.py](tests/test_fonts.py) resolves every `src`, refuses any off-site
`<link>` or `@import`, and **re-checks that the kept subsets still cover the published data**, so
later data bringing in a new script fails a test rather than rendering in a system font on somebody's
screen. Five characters are in no Google subset at all — ↗, ⚠, ≥, ≤ and ∼ — and fell back to a system
font before this change as they do now.

**One rule, written twice.** `classifyProtein()` in `docs\app.js` and `classify()` in
`scripts\m4_recommend.py` decide which function classes a protein belongs to, and that decides which
assays are recommended and which usage shards are fetched. They are the same rule in two languages,
so the two drifting apart would mean the page recommending one thing while every number behind it was
computed for another. [tests/test_page_classifier.py](tests/test_page_classifier.py) runs both over
55 fixture proteins — reaching 38 of the 39 classes — and checks they agree on the classes, on the
construct spans each one rests on, and on the reason shown to the reader. The two sides are fed the
table by different routes on purpose: the pipeline splits the cells of `data\function_classes.csv`
itself, while the page reads the pre-split lists `tools\build_db.py` published, so a failure there
catches a build mistake as well as a rule change. Two differences are deliberate and are pinned as
such: only the pipeline understands `--modality`, and only the pipeline reads `needs_domain`
case-sensitively. Note that the exclude pass walks the table and deletes as it goes, so **the order
of the rows in `function_classes.csv` changes the answer** — the published order has to match it.

**Fifteen cards can never show an occurrence share.** The percentages are produced by matching an
entry's `evidence_labels` against the function a campaign record names, so an entry with no label has
no usage row for any protein — measured across all 174,175 rows of `data\usage_stats.csv`: every one
of the 109 entries with a row carries labels, and not one of the 19 without a row carries any. Eleven
of the fifteen are counterscreens or selectivity panels, which follows, since a counterscreen is
defined by what it rules out; the other four characterise how a compound works rather than what it
acts on (ATP competition, a mutant panel, an X-ray structure, mechanism of inhibition). Those cards
now say so. They used to read "no campaign data yet", which looks like a hole in the database when no
campaign anyone could add would fill it. Four entries — T1, T2, U3 and U4 — do carry labels and still
match nothing, and they keep the "yet", because for them it is a gap in the data worth noticing.
[tests/test_uncountable_cards.py](tests/test_uncountable_cards.py) pins the rule the page relies on,
the fifteen by name, and the order of the two branches — all fifteen have no usage row either, so
testing "no row" first would make the new branch dead code and silently restore the old wording.

**The evidence behind a page, said once.** Under the protein's name the page prints one line: how
many public screening campaigns the database holds for that protein and that direction, how many of
those stated enough for the app to identify the assay, and how many experimental conditions were
reported for the protein itself rather than for its function class. Every caution on a card is
computed from those numbers already — the line says them out loud so a reader can judge the page
before reading any card. The second number is the one that matters, because every occurrence
percentage on the page is a share of it; below `MINC` (5) the line says so and the cards fall back to
the function class. The two campaign counts are properties of the protein, not of an assay entry:
every entry-level row in a gene shard carries the same pair, which
[tests/test_evidence_line.py](tests/test_evidence_line.py) checks over all 4,794 published gene
shards. Conditions are counted as distinct parameters, not as rows — BRD4 has 28 condition rows
across 9 parameters, so counting rows would overstate the bench detail threefold. Three states are
kept apart on purpose: no shard in the index (the database holds no campaign for this protein), a
shard whose fetch was rejected (the line stays silent, because the banner above it already says what
happened and a zero would read as a fact), and numbers.

**How the site loads its data.** `docs\assay_db.json` (about 0.5 MB) holds the assay rows, kits,
configuration, conditions, HTS suitability, papers and probes, and is fetched when the page opens. The usage table is
not in it: its 113,000 rows are written one file per scope under `docs\usage\gene\<GENE>.json` and
`docs\usage\class\<class_id>.json`, and the page fetches only the scopes it reads once a protein has
been looked up — that protein's own file plus the one to three function classes it matched, a few
tens of KB. `assay_db.json` carries a `usage_index` listing which scopes exist, so a protein with no
campaign data costs no request at all. Both schemas are in `schema\`.

## What "how standard" means
For one gene or function class: of the unique HTS campaigns whose assay type could be determined, the share that used each assay.
Shares do not add to 100% because one campaign can use several assays. The score mixes campaign share and literature share
using the weights in `data/config.json`. Rows with fewer than 10 classifiable campaigns are flagged low confidence.
Public assay text is often too sparse to determine technology, so always show "based on k of N campaigns".

## What "HTS suitability" means

It is measured, not rated. Until 2 December 2026 the meter showed `assays.csv`'s
`screening_suitability`: a five-level curator judgment whose only definition anywhere in the
repository was the one-line gloss on the page. `scripts/screening_from_pubchem.py` now counts, for
each of an assay's readouts, how many individual public assay records ran that readout **as a
primary screen** — PubChem's own `activity_outcome_method` says `screening`, or the record's name
says uHTS or qHTS, or its own text puts it in a 1536-well plate. An assay's readouts contribute in
proportion to how often campaigns actually used each one, so the level describes the assay as it is
run rather than as it could in principle be run. The five levels are floors on that count, set in
`data/config.json` under `screening.levels`, and the card prints the evidence as "k of N records
were screens".

Three design points, each the result of measuring the alternative and discarding it; the script's
docstring has the numbers:

- **Per assay record, not per campaign.** A campaign is one paper, patent or deposit and holds
  several assays, so a paper screening at 1536-well would credit 1536-well to its own ITC follow-up.
  Measured that way, crystallography came out at "95% dense plates".
- **A count, not a share.** A share punishes a readout that is also used for confirmation: TR-FRET
  scored 27% against thermal shift's 58%, while having 112 screening records to its 26.
- **Weighted by use, not by the best readout available.** Taking an assay's best readout put 63 of
  101 entries at `very_high` and made GPCR6, which is radioligand binding on membranes, inherit
  TR-FRET's score.

An assay with fewer than `screening.min_records` matching records gets no level, and the card says
there is not enough screening data. That is deliberate: falling back to the curator rating would
undo the point of the change. It affects 12 of 113 entries, either because their readouts match no
row in `data/readout_labels.csv` or because every readout they name is too thinly deposited.

**The levels go stale quietly, so every row records what produced it.** Nothing re-runs step 5c: the
script is run by hand, while the three tables it reads from `data\` are edited by work that has no
reason to think about it. On 26 December 2026 the first regeneration since 11 December carried
fifteen days of drift with it — twenty-nine entries changed and E6's published level moved
`moderate` → `low`, having been one run away from it since 14 December. Each row now carries
`inputs_digest`, a hash of what the run read out of `data\`;
[tests/test_screening_freshness.py](tests/test_screening_freshness.py) recomputes it and fails when
it no longer matches, and `publish_check` reports it before a commit. The digest covers the inputs
*as consumed* — an entry's technology labels rather than its row — so an edit that cannot change a
level, such as a note or a status, does not raise a false alarm. It does **not** cover
`build_cache\`, which is not committed: a cache refresh still needs the script re-run by hand, and
nothing will say so.

**Known limit.** The deposits are mostly from the NIH MLSCN and MLPCN screening networks of roughly
2004 to 2012, so a readout that became routine later is under-counted — mobility shift (Caliper) has
126 records and one screening record. Absence of evidence here is weaker than presence.

`biological_relevance` was dropped from the page on the same day, and from the ordering with it. It
was a curator rating with no rubric, every entry sat in the top three levels, and it carried 40% of
the default sort — so the page was ordering assays by a number the reader could not see. Both
columns are still required in `data/assays.csv`, and `tools/build_db.py` still refuses to build when
either is blank, so a review chunk cannot slip in an unrated entry; neither is published any more.