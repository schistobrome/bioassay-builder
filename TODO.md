# TODO

Open work on Assay Builder, written so a thread can be resumed cold. Each item says what it is,
why it matters, which files it touches, what state it is in, and the next concrete action.

Last reviewed: 2026-12-01. Last commit at that point: `6b8b7c7` "Chemical probes update", which
carried the paper link-outs, the mined-papers section and the chemical-probes feature together.
Working tree **not** clean since: the user-visible defect fixes (3.2, 3.3, 3.4, 3.6) and the CI guard
(3.5) are uncommitted. See section 6.

**Conventions.** Findings reach `data/assays.csv` and `data/kits.csv` only through a `review/NN_*`
chunk applied with `py tools\apply_review.py <chunk> --apply` — never by editing those two files by
hand. Generated tables (`usage_stats.csv`, `condition_stats.csv` and `probes.csv`) are written by
scripts instead and are not reviewed row by row. "Needs the owner" means a judgement call nobody
else can make; "engineering" means it can be built once agreed.

Verify the current state at any time with:

```powershell
py scripts\probes_from_portal.py                        # only if the Portal export is on this machine
py tools\build_db.py                                    # must print 0 warnings
py -m pytest tests -q                                   # 215 tests as of 2026-12-01
py -I -c "import csv;A=list(csv.DictReader(open('data/assays.csv',newline='',encoding='utf-8-sig')));print(len(A),'rows,',sum('draft' in a['status'].lower() for a in A),'draft')"
```

`tests/test_published_file.py` rebuilds the database and compares it with the committed
`docs/assay_db.json`, so a failure there usually just means `py tools\build_db.py` has not been run
since the last data edit. CI runs the same comparison.

**The build must stay reproducible across machines**, or that comparison can never pass on both.
`build_db.cell()` normalises line endings for exactly this reason — see 3.5. Anything new that reads
a table must go through `build_db.read()`.

---

## 1. Chemical probes / tool compounds — **shipped 2026-12-01, items 1.5-1.8 left**

**Done on 2026-12-01.** 1.1, 1.2, 1.3 and 1.4 are built, tested and in the page. The owner chose to
copy the fields and carry the attribution on the page rather than link only.

- `scripts/probes_from_portal.py` → `data/probes.csv`, 1,699 rows (1,435 probe-target pairs plus the
  264 untargeted unsuitable compounds). Every trap listed in 1.2 is handled and has a test.
- `tools/build_db.py probes()` publishes the `probes` section, schema **0.4 → 0.5**: 1,027 probes
  across 686 proteins, 660 of which the app already has campaign data for.
- `docs/index.html toolCompounds()` renders "Chemical probes for GENE" in the protein panel, above
  the papers block, filtered to the chosen effect, with the licence and citation in the block.
- `data/config.json` gained an `attribution` list; the page reads the entry whose `covers` is
  `probes`. Documented in the schema so another source can be added the same way.
- 48 tests in `tests/test_probes.py` (192 in the suite). Verified in headless Chrome over six
  scenarios: JAK2, BRD4 under inhibition and under degradation, MDM2, ABCB1 (no block), and HDAC1
  under activation (the "none for this direction" note).

Three things found that the plan below had wrong, all corrected in the code:

- **`Reference (PMID)` contains no PMIDs.** 803 cells are http URLs, about 227 are `www.doi.org/10...`
  in mixed case, and most filled cells hold *several* references separated by comma-space. Five
  carry a typo in the host (`www.doi/org/`, `www.di.org/`, `www.doi.org10.1038/`, and one that drops
  the `10.` from the DOI). All now normalise to links.
- **The target lists line up positionally with the accessions**, on all 1,027 targeted rows, so each
  accession keeps its own target name, class and subclass. 1.2 said to take the distinct values,
  which would have labelled FLT3 as CSF1R.
- **`Potency assay` is free prose, not a technology name** — up to 992 characters, 701 pairs over 80,
  123 containing a newline. This matters for 1.7 below, which assumed these name technologies.

### 1. Original plan (kept for the items still open)

Source file, already downloaded: `data/public/chemical_probes_portal/ChemicalProbesPortal-11_20_2026.csv`
(646 KB, from the Chemical Probes Portal, retrieved 2026-11-20). `data/public/` is gitignored, so the
file is local only and the converter must tolerate its absence.

**Why this is worth doing.** Every assay row's `reagents` currently ends with a generic "control
inhibitor" or "reference inhibitor". This file turns that into a named, expert-rated compound for the
specific protein the user looked up. Measured overlap with what the app already knows:

| Fact | Value |
|---|---|
| Rows in file | 1,292 (1,291 real; row 1 is a "Please cite" banner that must be skipped) |
| Suitable probes | 1,027 |
| Flagged **unsuitable** | 264 (these carry **no** target, so they can only be matched by name / ChEMBL ID) |
| Probe-target pairs | 1,435 (one probe can list up to 5 UniProt accessions) |
| Distinct target accessions | 686 → 676 resolved to gene symbols from `build_cache/m1_data/uniprot_*.json` |
| Of those genes, already have campaign data in the app | **660** |
| Probes rated ≥ 3.5 in cells | 376 |
| Have a named control compound (usually the inactive analogue) | 407 |

### 1.1 Attribution and licence — **settled 2026-12-01**
The Portal's site footer licenses the resource under **CC BY-SA 4.0** on every page, and its FAQ
states the whole database may be downloaded. No page sets out redistribution terms in prose, and
`/terms-of-use` and `/about` both return 404, so the footer licence is what the project relies on.
Share-alike means a derived dataset inherits BY-SA; the project already carries ChEMBL data under
CC BY-SA 3.0, so this adds no new condition.

The citation the Portal's home page now asks for is the 2026 paper, Sarper & Sanfelice et al,
*Nucleic Acids Research* 2026, [doi:10.1093/nar/gkag1180](https://doi.org/10.1093/nar/gkag1180).
Its own `/info/cite-us` page is out of date and still names the 2024 one. All three Portal DOIs were
checked and resolve. `README.md` lists the current paper first and the earlier ones after it.

The credit is now rendered in the probes block itself, not only in the README, from
`data/config.json` → `attribution`. **SMILES is deliberately not published**: the app has no
compound input or structure rendering, so it would be redistribution with no use. The InChI key and
ChEMBL ID are carried as cross-references.

### 1.2 Write the converter — **done 2026-12-01**
New script `scripts/probes_from_portal.py` → `data/probes.csv`, following the pattern of
`scripts/usage_from_m2.py` (generated table, not reviewed). Shape, one row per probe-target pair:
`probe_id, probe_name, gene, accession, mechanism, rating_cell, rating_organism, n_ratings,
unsuitable, control_compound, potency, potency_assay, potency_cells, potency_assay_cells, pains,
toxicophore, chembl_id, inchikey, pmid, url, retrieved_on, source`.

Known data traps, all confirmed by inspection — handle each explicitly:
- **Skip row 1**, the citation banner (`Probe name` contains "Please cite").
- **`Uniprot ID` is a comma-separated list** on 273 rows; split it, and emit one row per accession.
- **A rating of `0.0` means unrated, not bad.** 417 rows are 0.0 in cells and 686 in organism, and
  409 have `Number of Ratings` = 0. Store these as blank, never as a zero score, or the app will
  display an expert-reviewed probe as rock bottom.
- **`Potency value` is free text** — `16 ± 11 nM`, `0.5 nM, 0.6 nM, 1 nM, 1.3 nM`. Do not parse it
  into a number in the first pass; carry the string and display it verbatim.
- **`Target class` repeats per target** (`Kinase, Kinase, Kinase`); take the distinct values.
- **Accession → gene** comes from the cached UniProt entries; 10 of 686 do not resolve. Either fetch
  them or leave `gene` blank and match on accession.
- Unsuitable rows have no target, so they cannot be shown per protein. Keep them in the table with
  `unsuitable=yes` for 1.6, or leave them out of the first pass.

### 1.3 Publish and render a reference compound per target — **done 2026-12-01**
`tools/build_db.py` reads `data/probes.csv` and emits a `probes` section (1,435 rows is small next to
the 113,054 usage rows, so shipping all of it is fine). In `docs/index.html`, show it in the protein
summary block, not per assay card: the best-rated suitable probe or two for that gene, with rating,
mechanism, potency as given, and a link to the portal page. Explicitly label unrated probes as
unrated. Add a Definitions entry explaining the 0-4 rating scale and that these are the portal's
expert ratings, not ours.

### 1.4 Tie probes to the `effect` axis the app already has — **done 2026-12-01**
`Mechanism of action` maps onto the three effect choices in step 3:
- inhibition ← Inhibitor (640), Antagonist (100), Covalent Inhibitor (54) → 1,142 pairs
- activation ← Agonist (47), Activator (6) → 66 pairs
- **degradation ← Degrader (PROTAC) (100), Molecular Glue / Molecular Glues (11)** → 143 pairs
- no direction ← Modulator (20), Other (48) → 348 pairs, shown whatever the user picked

The third line was the point: Degradation reached only the three degrader assay rows U3-U5 and had
no compound-level content at all. It now carries 143 probe-target pairs over 98 genes.

The fourth line was not in the original plan. Modulator and Other name a mechanism without a
direction, so filing them under inhibition would assert something the Portal did not; they are shown
under every direction instead.

### 1.5 Negative controls for counterscreens — engineering, after 4.1
584 probe-target pairs name a `Control compound`, which for a chemical probe is normally the
structurally matched inactive analogue. That is exactly what a counterscreen needs, and it pairs
with the counterscreen work in section 4.

Already visible in the probes block as "Inactive analogue". What is left is surfacing it on the
counterscreen cards themselves. **Thinner than it looks:** 258 of the 584 are a bare canSAR
identifier (`canSAR4222526`) rather than a compound name, so only about 326 give a name someone
could order. The block labels those as identifiers rather than passing a number off as a name. If
canSAR has a stable compound URL, linking them would recover the rest — worth one check.

### 1.6 Unsuitable-compound warning — engineering, low priority
264 compounds are flagged unsuitable (JIB-04, AMI-1 and so on). They have no target, so this cannot
be a per-protein warning; it only works if the user names a compound, which the app has no field
for. Park until there is a compound input, or match via `ChEMBL ID` if compound-level data arrives.

### 1.7 Probe potency assays as a third evidence tier — **needs the owner first**
`Potency assay` and `Potency assay (cells)` are filled on 69% and 78% of rows and mention real
technologies: KinomeScan, TR-FRET, SPR, fluorescence polarization, BLI, HTRF, ELISA, BRET, luciferase
reporter, Western, MSD, immunofluorescence. This is a third, expert-curated, per-target evidence
source beside campaigns and papers.

**Harder than this item assumed.** These fields do not *name* a technology, they are free prose that
mentions one: up to 992 characters, 701 pairs over 80, 123 containing a newline, and often a whole
sentence ("IC50=1.1 nM\nPotency was determined with..."). The published section truncates them to
180 characters for display. Using them as evidence means regex label matching over prose, the same
job as `data/readout_labels.csv` but on messier input, so expect a lower match rate than the
campaign labeller gets and a need to report what did not match.

Before building anything, decide the same question that the paper tier raised: should this feed the
displayed occurrence percentages, or stay a separate labelled tier? The standing decision for papers
was that paper shares are never mixed into campaign percentages and are drawn as outlined rather
than filled bars. The default here should be the same, and the free text needs the same label
matching as `data/readout_labels.csv`. Treat as a later phase, not part of the first probe release.

### 1.8 Verbatim paper quotes under NC and ND licences — **needs the owner**
Source licences are now researched and recorded in `README.md` under "Data sources and attribution"
(as of 2026-11-30): ChEMBL **CC BY-SA 3.0** (share-alike, so a derived dataset inherits it);
BindingDB **dual — CC BY 4.0** for its own curation and **CC BY-SA 3.0** for the ChEMBL-derived
subset; PubChem **no blanket licence**, because BioAssay records are third-party deposits; Europe PMC
**per article, not per database**.

The one substantive question left. The pipeline records each Europe PMC paper's licence, and of the
516 records fetched so far **166 are NC (non-commercial) and 121 are ND (no derivatives)**.
`crawl/evidence.csv` stores verbatim methods quotes from those papers, and Europe PMC's own guidance
is to "refer to the license statement in each article for specific terms of use". Decide whether
quotes from ND-licensed papers may appear in anything published. Today `evidence.csv` is local only,
but it feeds review chunks, and a quote that reaches an assay row's `conditions` text would be
published with the site. Options: drop quotes from ND papers, keep them only as local provenance and
never copy them into `data/`, or paraphrase. The `license` field is already there to filter on.

**Narrowed on 2026-11-30.** Every crawl row and every rendered review chunk now carries a link to
the paper (`crawl/paper_links.csv`, and a `url` / `paper_urls` column — see
[docs/PAPER_CRAWL.md](docs/PAPER_CRAWL.md)). A link carries no licence condition, so reviewing a row
no longer depends on the stored quote, and `data/assays.csv` `sources_doi` accepts a bare PMCID,
which the page renders as a Europe PMC link. That removes the need to publish a quote in order to
show where a row came from. What is still undecided is whether the local `evidence.csv` quotes may
be *kept* under ND terms, and whether any quote may be copied into curated text. The cheapest
answer, if the owner wants one: keep quotes local, publish links.

Two loose ends, both minor and neither blocking:
- `europepmc.org/Copyright` returns HTTP 403 to automated requests, so the site-wide terms were read
  only from the open-access subset page. Check in a browser if the site-wide terms ever matter.
- `bindingdb.org` was unreachable on 2026-11-30 (expired TLS certificate). Their licence came from
  the Info text instead. Worth telling them, and re-check before downloading a fresh copy.

---

## 2. Owner decisions outstanding

### 2.1 Review chunk 11 — 47 undecided rows
`review/11_papers_batches_0_4/` (gitignored, local only).

| File | Rows | State |
|---|---|---|
| `term_proposals.csv` | 23 | all undecided |
| `new_entries.csv` | 23 | all undecided; each also needs a real name and both ratings |
| `entry_proposals.csv` | 2 | 1 edited, 1 undecided |
| `readout_labels_rows.csv` | 4 | drafted by Claude, tied to the term decisions |

Of the 23 terms only three move anything measurable — **Manual patch clamp, Microscale
thermophoresis, GloSensor cAMP biosensor**. The other 20 do not appear in campaign text at all and
are a literature-tier decision. Accepting any technology term also needs its row in
`data/readout_labels.csv`; `build_db.py` warns while one is missing and refuses to build once the
relabel puts that label into the usage data. The four drafted rows are ready for that, including a
narrowed `Automated patch clamp` pattern that stops it swallowing manual descriptions.

Apply with `py tools\apply_review.py review\11_papers_batches_0_4 --apply`, then re-run the m2
relabel, then `py tools\build_db.py`.

### 2.2 Unqualified "patch clamp" — about 2,800 campaigns
They say only "by patch clamp assay" and currently resolve to `Automated patch clamp`. Should an
unqualified mention be called automated at all? This is the largest patch-clamp group and only the
owner can decide. Separate from 2.1, which fixes the ~310 campaigns that *do* say manual.

### 2.3 The draft backlog — 81 of 113 assay rows
Every row still reads "draft by Claude; needs expert review", no row has a `reviewer` recorded, 41
have no DOI and 70 no curated `plate_formats`. The site discloses the draft count in its header, so
users see this. Includes the three rows added on 2026-11-20 (**LK1, OX1, LY1**) whose ratings are
Claude's. LY1 is the one to look at first: its biological relevance is rated only *moderate* because
the standard carbonic-anhydrase plate assay measures a surrogate esterase activity rather than CO2
hydration — a debatable call.

### 2.4 Fourteen alias collisions, 40 papers lost
`crawl/alias_issues.csv`. Some need a decision rather than a fix: INHA needs a species gate in the
query, not an alias change; RPS15's ten papers were all RIG-I studies where RPS15 was never assayed;
4 of 9 BLM papers are about bleomycin, not Bloom helicase. Note `papers_lost` is recomputed by
`paper_crawl.py alias` and resets to 0, so the facts live in the `note` column.

### 2.5 Older review chunks never applied
`review/01_ion_channel` through `review/08_literature`, plus `09_papers_batches_0_3` and
`10_literature_batches_0_3`. The largest are `07_agm_quality_ppi/entry_proposals.csv` (78 KB) and
`10_literature_batches_0_3/literature_proposals.csv` (45 KB). Decide whether these are still wanted
before spending time on them — some may be superseded.

### 2.6 About 105 uncatalogued technology terms from the crawl
`crawl/term_catalog.csv`. Roughly 20 appear in two or more papers: Thallium flux, DARTS,
PRESTO-Tango, activity-based probe labelling, Echo-MS, MST, PLA, FRAP, BiFC, ICE/DUST, O-GlcNAc
transferase activity, coupled-enzyme metabolite detection. Same kind of call as 2.1, and probably
the highest-value curation left.

---

## 3. Known defects and limits in the app

Ordered worst first. Items 3.1-3.5 came out of the code review on 2026-11-19; 3.6-3.7 were found
while building other things. **3.2 to 3.6 were fixed on 2026-12-01** and are kept here with what was
actually wrong, because each explains a decision in the current code. What is still open in this
section is **3.1** (the structural one), **3.7** and **3.8**.

### 3.1 The page ships 113,054 usage rows to show about ten
`docs/assay_db.json` is 12.8 MB (0.93 MB gzipped, so the download is tolerable). The cost is
`expandUsage()` turning every row into an object with five nested objects before anything is
interactive. There are 4,763 gene scopes, median 10 rows each; a visitor reads 10-250 of them. This
is the one structural problem in the app and it worsens as the literature tier fills. Fix: shard the
usage table per gene and fetch one shard after lookup. Deserves its own session.

### 3.2 The input box looked alive before it worked — **fixed 2026-12-01**
Both controls now carry `disabled` in the static HTML with the note "Loading the assay database…",
and `lookup()`'s own line enables them and writes the real hint. The lookup box sits in
`<aside class="rail">`, not in `<main>`, so it survives the "Could not load the database" path; that
branch now says the lookup is unavailable instead of leaving "Loading…" on screen for ever.

### 3.3 The function-occurrence meter misstated its denominator — **fixed 2026-12-01**
`stdMeter()` printed `standardness.score`, the weighted campaign + literature blend, against the
campaign count alone. It now leads with the campaign share against the campaign count and names the
paper share with the paper count after it ("87% of 961 campaigns, and 75% of 40 papers"), falling
back to papers only where there is no campaign data, drawn with the outlined `.sbar i.lit` bar the
readout rows already use. Meter and Show-details now agree by construction.

### 3.4 `readShare()` was not updated when the paper tier was added — **fixed 2026-12-01**
It now ranks by `rShare`, the same campaign-first, paper-fallback measure `rankedReadouts` sorts by
and `rPct` prints. This matters for the 30 of 323 curated readout texts that name two or more labels
(`ADP-Glo luminescence` names both that label and `Luminescent Glo assay`; `ELISA, HTRF or LC-MS`
names three): comparing `campaigns.share` directly made a paper-only row — share `null`, which
coerces to 0 — lose to any row with even a 2% campaign share.

### 3.5 CI checked the tables but guarded neither the artefact nor the tests — **fixed 2026-12-01**
`.github/workflows/pages.yml` now installs pytest, runs the suite, and rebuilds the database to
compare against the committed `docs/assay_db.json`, naming the sections that differ. `build_db.py`
gained `--built-on YYYY-MM-DD` for that comparison, because `meta.built_on` is otherwise the one
field that changes between two builds of identical data. `tests/test_published_file.py` runs the
same check locally and also pins that the build is reproducible and warning-free.

**The first push failed this check, and it was right to.** The build was not reproducible across
machines: a quoted CSV field may span lines, and three paper titles in `citations.csv` do (they came
from the citation fetch with newlines inside them). Git stores LF and hands a Windows checkout CRLF,
so those cells parsed as `a\r\nb` here and `a\nb` on the runner — which is why the two sections it
named were `assays` and `citations`, the citation titles reaching `assays` through the DOI join. So
the published file depended on who built it, and had done since those citations were added.

`build_db.cell()` now normalises line endings for every cell of every table, which is the only
reader in the file. Two tests pin it: no published string may contain a carriage return, and every
`data/*.csv` must parse identically from an LF and a CRLF copy (that one fails loudly if no field
spans lines any more, rather than passing while proving nothing). Verified by rebuilding from an
LF-converted copy of the whole tree and matching the committed file exactly.

Not done, and an alternative if this recurs for a file type `read()` does not cover: a
`.gitattributes` marking the data tables `-text`, so git stops rewriting their line endings at all.

### 3.6 Gene symbols that are another protein's alias resolved wrongly — **fixed 2026-12-01**
Far worse than this item recorded. `gene_exact:` matches a protein's **synonyms** as well as its
primary gene name, and UniProt's relevance order does not put the protein actually called that
first, so taking `size=1` returned the wrong protein for **12 of 20** symbols checked against the
live API:

| typed | loaded | should be |
|---|---|---|
| `HTT` | P31645 (SLC6A4, the serotonin transporter) | P42858 huntingtin |
| `KLK3` | P03952 (KLKB1, plasma kallikrein) | P07288 PSA |
| `ATR` | P20848 (SERPINA2) | Q13535 ATR kinase |
| `GCK` | Q12851 (MAP4K2) | P35557 hexokinase-4 |
| `ALB` | Q8TES7 | P02768 albumin |
| plus `CAD`, `BAP1`, `DAO`, `MST1`, `CCR4`, `HDAC7`, `MCM2` | | |

A scan of the 5,852 cached UniProt entries found **97** symbols that are one human protein's primary
name and another's synonym; the app has campaign data for **80** of them. The user was told nothing
and got a full set of confident recommendations for a protein they had not asked for.

All three lookups — `docs/index.html resolveAccession()`, `scripts/m4_recommend.py` and
`scripts/probe_ligand_sources.py` — now request `fields=accession,gene_primary` with `size=10` and
prefer the entry whose primary gene name is the symbol typed, falling back to the first result only
where the symbol is nobody's primary name, which is what a retired alias looks like. The page also
says so: looking up `HER2` reports "Loaded ERBB2 (P04626) from UniProt; 'HER2' is a synonym of it,
not its own primary gene name." `probe_ligand_sources` writes its search cache under a new name so
answers saved the old way are not reused. 15 tests in `tests/test_gene_lookup.py`.

Left alone: `SHORTCUTS = {"WRN": ..., "EGFR": ...}` in `m4_recommend.py` was a hand-patched
workaround for this and is now redundant — both resolve correctly without it.

### 3.7 PPI assays still over-fire on non-enzymes
The Step 4 rule added on 2026-11-20 suppresses `ppi_domain` only when an enzyme class also matched.
ADRB2 still gets a PPI primary from a 4-residue "PDZ-binding" motif. Likely fix: stop `ppi_domain`
matching short motifs, which changes that class's matching and so needs agreement first.

### 3.8 Smaller things
- **ENZ2** is the only row of 113 whose card claims "No special instrument beyond basic lab
  equipment" when it should not; its three readouts match no instrument pattern.
- **Plan drawer**: `S.plan` survives a protein change but the exported text is headed with the *new*
  protein. `setProt` contains `S.plan=new Set([...S.plan])`, a no-op copy that looks like an
  abandoned decision about whether the plan should survive.
- **`pf.list.join(" · ")`** reaches the DOM unescaped in two places; every other interpolation goes
  through `esc()`.
- **`build_db.py`** validates only the first value of a `role` cell, so `"primary or nonsense"`
  passes. The consequence is live: `jsonschema` reports one error against the committed
  `docs/assay_db.json`, `['assays', 26, 'role']`, because that row reads `primary or confirmation`
  and the schema enumerates the three single values. Either the schema should allow compound roles
  or that row should be split — a judgement about what the compound role was meant to mean, so it
  was left alone.
- **`NOTES.md`** is a stale roadmap from the paper-crawl work, is public, and contains mojibake
  (`batches 0â€“3`). Delete it or fix the encoding; this file supersedes it.
- **Repo weight**: `docs/assay_db.json` is a built artefact committed on every data change, and ten
  such commits account for most of the repo's ~37 MB of loose objects. Decide whether it belongs in
  version control or should be built by CI.

---

## 4. Counterscreens

### 4.1 Part B: 21 of 38 classes have no counterscreen of their own
They fall back to the generic readout-interference row G6. The audit below is the specification; the
rows still need writing, with reviewer ratings per 2.3.

Missing: `receptor_ectodomain`, `abc_transporter`, `solute_carrier`, `epigenetic_writer`,
`epigenetic_demethylase`, `ppi_domain`, `e3_ligase`, `dub`, `nuclear_receptor`, `rna_binding`,
`autophagy`, `small_gtpase`, `cytochrome_p450`, `histone_acetyltransferase`,
`nucleic_acid_methyltransferase`, `chromatin_reader`, `atpase`, `transcription_factor`,
`secreted_ligand`, `protein_aggregation`.

Covered today by: K6, H5, DNA1, N3, P3, Ph3, Ph4, GPCR7, IC5, U5, E7, E9, PR4, PDE2, ENZ4. Two
patterns recur and are the templates to follow — a family or isoform selectivity panel, and a
target-independent control such as GPCR7's parental cell line.

Note: two attempts to draft this text in the 2026-11-20 session were stopped by a safety classifier
before completing. If it happens again, this is curation work that belongs with a domain expert
anyway. Part A (the liability-screen pointer line) is done and shipped.

---

## 5. Pipeline work not run

- **`--all` m2b run** to close the `other_gene` undercount. Not requested, never run.
- **Re-run the aggregate step** so the three new rows get campaign numbers: LK1, OX1 and LY1 will
  show "no campaign data yet" until
  `py scripts\build_database.py --aggregate-only --merge --replace-m2` runs. It rewrites
  `data/usage_stats.csv`, with a backup to `data/backup/`, so it was deliberately not run on
  2026-11-20.
- **Further crawl batches**: recommended against. A 20-protein sample showed the marginal yield of
  batch 4 was +0 entry proposals, +1 new entry, +5 term proposals against the 0-3 baseline. Fix the
  systemic issues (2.1, 2.6) before harvesting more.
- **`crawl/worklists/*.log`** (50 KB) could be gitignored.

---

## 6. Done recently, for context

Not yet committed (2026-12-01):

- **The defects a user could see, and a CI guard (3.2 to 3.6).** A gene symbol now loads the protein
  it names rather than one that lists it as a synonym — 12 of 20 symbols tested were wrong, `HTT`
  gave the serotonin transporter — and the page says when the symbol typed is only a synonym. The
  lookup box no longer accepts typing and clicks before the script that gives it behaviour has run.
  The function-occurrence meter states what its percentage is of, instead of printing a
  campaign + paper blend against the campaign count. `readShare()` ranks by the same measure the
  display uses, so a paper-only readout can win its slot. CI runs the tests and checks that the
  committed `docs/assay_db.json` is what `data/` builds. 21 new tests (213 in the suite);
  `build_db.py` gained `--built-on`. Verified in headless Chrome over 8 lookup scenarios plus a run
  against a doctored copy of the database that fills `n_literature_*`, which is the only way to
  reach the paper half of the meter and of the readout ranking — every row in `data/` has those
  columns blank, which is what let both bugs sit there unnoticed. See 3.2-3.6.
- **The build is now reproducible across machines.** The new CI check caught a real defect on its
  first run: three citation titles contain newlines, so the published file differed depending on
  whether it was built from a CRLF or an LF checkout. Fixed in `build_db.cell()`; 2 more tests
  (215 in the suite). See 3.5.

Committed in `6b8b7c7` (2026-12-01), which carried all three of the features below:

- **Chemical probes per protein, on the site (2026-12-01).** `docs/assay_db.json` gained a `probes`
  section (schema **0.5**): gene → the Chemical Probes Portal's expert-reviewed probes for it, best
  rated in cells first. 1,027 probes across 686 proteins, 660 of which already have campaign data.
  New `scripts/probes_from_portal.py` converts the Portal export to `data/probes.csv` (a generated
  table, not reviewed), and `docs/index.html` shows them collapsed under "Chemical probes for GENE"
  in the protein panel, filtered to the chosen effect, with the CC BY-SA 4.0 licence and the
  Portal's citation rendered in the block. `data/config.json` gained an `attribution` list for that.
  A probe that cannot be linked, or whose rating is not a number or is off the 0-4 scale, is
  reported as a build warning and shown as unrated rather than published wrong. 48 tests in
  `tests/test_probes.py`; verified in headless Chrome over six scenarios. See section 1.
- **Mined papers per protein, on the site (2026-11-30).** `docs/assay_db.json` gained a `papers` section (schema
  **0.4**): gene → the papers the crawl read an assay record out of, newest first, with title,
  journal, year, PMCID, DOI and a Europe PMC link. 251 papers across 89 proteins, about 90 KB. The
  page shows them collapsed under "Papers read for GENE" in the protein panel, with each assay
  linked to its card when that card is on screen. `low`-confidence records, papers with no link and
  entry ids that no longer exist are dropped and reported as build warnings. This is the first
  thing the crawl publishes without a review chunk, so it is labelled as provenance and changes no
  recommendation, rating or percentage; `docs/PAPER_CRAWL.md` and `README.md` now say so. 20 tests
  in `tests/test_build_db_papers.py`.
- **Link-outs to papers.** `crawl/papers.csv`, `evidence.csv` and `term_occurrences.csv` carry a
  `url`; rendered review chunks and the aggregate candidate files carry `paper_urls`; the new
  `crawl/paper_links.csv` maps all 980 logged PMCIDs to link, DOI, journal, year and licence. The
  link is `https://europepmc.org/articles/<PMCID>`, the form Europe PMC's own API reports, built
  from the PMCID alone so it exists for every row — only 416 of the 980 still have a DOI on disk.
  `sources_doi` in `data/assays.csv` now also accepts a bare PMCID, which the page renders as a
  Europe PMC link rather than labelling it "DOI". 14 tests in `tests/test_paper_links.py`.
- `README.md` gained the data-source licences and citations (Chemical Probes Portal, ChEMBL,
  PubChem BioAssay, Europe PMC, BindingDB); this file was written.

Committed in `cbf335d` (2026-11-20) and the two commits before that:

- `data/readout_labels.csv` is now the single source for readout label → pattern, replacing a list
  hard-coded in the page that was kept in step with `scripts/term_table.csv` by hand (32 ↔ 32, with
  nothing enforcing it). `build_db.py` enforces it; 13 tests cover the check.
- T4 no longer applies to `abc_transporter`; ASMS (G7) is primary only when LC-MS is ticked.
- Cell culture ticked by default; a hint names the instrument that would un-dim the top primary when
  all are dimmed; the page now recognises "plate reader" in a readout.
- PPI assays suppressed on enzymes whose construct covers the catalytic domain (see 3.7 for what is
  left).
- Degradation added as a third effect option, reaching U3-U5 — previously unreachable, because
  `degrader_modality` has an empty matcher row and no protein could ever match it.
- LK1 split out of K1 for lipid kinases; `oxidoreductase` (EC 1) and `lyase` (EC 4) split out of
  `enzyme_other` with rows OX1 and LY1. 263 and 76 cached proteins move, PTGS2 and CA2 among them.
- Counterscreen section names the hERG and CYP liability screens (Part A).

Verification approach worth reusing: the page was driven in headless Chrome over 24 scenarios
(real UniProt lookups, instrument and plate toggles, effect choices), and class changes were replayed
through `m4_recommend.classify` over all 5,848 cached UniProt entries. Both harnesses were written to
the scratchpad and are not in the repo — worth adding as a `tests/` fixture if this becomes routine.

Added to that on 2026-12-01: a runner that serves `docs/` and can **patch the served copy of
`assay_db.json`** before the page loads it — filling `n_literature_*` for one gene, and adding a
readout row with paper evidence only. That is the only way to exercise the paper half of the meter
and of the readout ranking, since every row in `data/` leaves those columns blank, and it is what
turned 3.3 and 3.4 from reasoning into observed behaviour. Also in the scratchpad, also not in the
repo, and the better candidate for a `tests/` fixture than the earlier harnesses.
