# TODO

Open work on Assay Builder, written so a thread can be resumed cold. Each item says what it is,
why it matters, which files it touches, what state it is in, and the next concrete action.

Last reviewed: 2026-12-02. Last commit at that point: `0c2abe5` "Fix commit", after `57efba6` "Fix
gene lookup loading the wrong protein; guard the published database" and `6b8b7c7` "Chemical probes
update". Working tree **not** clean since, with three rounds of work uncommitted: the usage-table
sharding (3.1), the aggregate re-run that gave LK1, OX1 and LY1 their numbers (section 5), and the
grounding of HTS suitability with the removal of biological relevance (3.9). That includes about
4,800 new files under `docs/usage/`. See section 6.

**Conventions.** Findings reach `data/assays.csv` and `data/kits.csv` only through a `review/NN_*`
chunk applied with `py tools\apply_review.py <chunk> --apply` — never by editing those two files by
hand. Generated tables (`usage_stats.csv`, `condition_stats.csv`, `probes.csv` and
`screening_stats.csv`) are written by scripts instead and are not reviewed row by row. "Needs the
owner" means a judgement call nobody else can make; "engineering" means it can be built once agreed.

Verify the current state at any time with:

```powershell
py scripts\probes_from_portal.py                        # only if the Portal export is on this machine
py scripts\screening_from_pubchem.py                    # needs build_cache/; about 3 min
py tools\build_db.py                                    # must print 0 warnings
py -m pytest tests -q                                   # 267 tests as of 2026-12-02 (about 45 s)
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

### 2.1 Review chunk 11 — ~~47~~ **25 undecided rows**
`review/11_papers_batches_0_4/` (gitignored, local only). **Narrowed on 2026-12-10**: 2.6 applied
chunk 13, which superseded this chunk's 23 `term_proposals.csv` rows, and the 4
`readout_labels_rows.csv` rows are now moot — Manual patch clamp, MST and GloSensor are in
`data/readout_labels.csv`, and the narrowed `Automated patch clamp` pattern drafted here was taken
verbatim. **What is left is the 23 `new_entries.csv` rows (each still needing a real name and both
ratings) and the 2 `entry_proposals.csv` rows carrying your notes on K1 and R4.**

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

### 2.2 Unqualified "patch clamp" — about 2,800 campaigns, **still open**
They say only "by patch clamp assay" and currently resolve to `Automated patch clamp`. Should an
unqualified mention be called automated at all? This is the largest patch-clamp group and only the
owner can decide.

**Partly narrowed on 2026-12-10, not answered.** Chunk 13 took the two groups that were measurably
mislabelled: Manual patch clamp (T001) now holds 216 usage rows / 2,424 campaign-uses, and TEVC
(T019) 153 rows / 384 campaign-uses, both suppressing `Automated patch clamp`, which fell 24,768 →
23,337 campaign-uses. What is left in that 23,337 is the genuinely unqualified group, and it is
still called automated. The chunk-19 finding bears on the answer: Molecular Devices' IonWorks and
PatchXpress lead `ion_channel` at 198 campaigns but are no longer sold, so a good share of the
unqualified mentions is historical rather than automated.

### 2.3 The draft backlog — **Track A and seventeen Track B blocks done; 43 drafts left**
**Sheet: `review/24_draft_signoff/SIGNOFF.md`.** Re-measured 2026-12-10, and the old figures here
(81 of 113, 41 without a DOI, 70 without plates) were stale.

The site's header reads *"Curated assay database: no review date recorded yet · data built
2026-12-10 · 96 of 128 entries not yet reviewed"*. Both halves come from this table: `_nDraft` at
`docs/index.html:383` counts `status` matching `/draft/i`, and the missing date is
`meta.last_curated`, empty because **no entry has a `reviewed_on`** — all 128 are blank.

**The backlog is two jobs, and only one is a review:**

- ~~**Track A, 32 entries**~~ **signed off and applied 2026-12-10.** The owner's verdict was "Track A
  all mine, 2026-11-11", so all 32 — K1–K6, H1–H5, DNA1, N1–N3, P1–P3, Ph1–Ph4, R1–R4, G1–G6 — now
  carry `reviewer = Project curator` and `reviewed_on = 2026-11-11`, with `status` rewritten from
  *"reviewer-edited v2 (reviewer and date not recorded)"* to *"reviewer-edited v2; reviewed by the
  project curator 2026-11-11"*. 96 changes, 0 conflicts.
  - **The reviewer value is a role label, not a personal name, by the owner's choice**, because
    `build_db.py:621` publishes it into `docs/assay_db.json` as `review.reviewer` and that file is
    served publicly. The exact string is Claude's first example under the form the owner chose and
    is theirs to change.
  - **The site header changed** from *"Curated assay database: no review date recorded yet"* to
    *"Curated assay database last reviewed 2026-11-11 · data built 2026-12-10 · 96 of 128 entries
    not yet reviewed"*. `meta.last_curated` is the newest `reviewed_on`, so one signed entry was
    enough to fill it; the count clause only goes when the last draft is signed.
  - **Two pieces of now-untrue text were corrected in `docs/index.html`**: the Definitions entry for
    "Draft" said unmarked entries were edited by the reviewer "(name and date not yet recorded)",
    which stopped being true for all 32; and the comment above `_lc` said no row had a `reviewed_on`
    yet. R4's compound `role` was **not** touched, so TODO 3.8 is still open — signing it did not
    settle it.
- **Track B, 96 drafts** across 32 classes. A real review, grouped in the sheet by class with the
  busiest first, so stopping partway is sensible. **Seventeen blocks signed off, 53 entries in all**
  — eleven on 2026-12-10: gpcr (GPCR1–GPCR10) and ion_channel (IC1–IC5); ppi_domain (PPI1–PPI4),
  enzyme_other (ENZ1–ENZ4) and cytochrome_p450 (CYP1–CYP4); receptor_ectodomain (R5), oxidoreductase
  (OX1) and generic (G7); autophagy (AUTO1, AUTO2), nuclear_receptor (NR1–NR4) and abc_transporter
  (T1, T2, T3, T5) — and six on 2026-12-11: solute_carrier (T4), epigenetic_writer (E1, E5, E6,
  E13) and epigenetic_deacetylase (E3, E7, E8), then lipid_kinase (LK1), lyase (LY1) and
  phosphodiesterase (PDE1, PDE2, PDE3). **43 drafts in 15 classes remain**, and **85 of 128
  entries now carry a reviewer and a review date** — the halfway mark passed on 2026-12-11. The
  busiest left are e3_ligase (851 campaigns, 3 entries), epigenetic_reader (820, 2), topoisomerase
  (687, 3), protein_aggregation (624, 3), rna_binding (569, 3) and transcription_factor (569, 3) —
  **17 entries would clear the six busiest left**. Nothing above 900 campaigns is unsigned now, so
  each further block buys less traffic than the one before.
  - **E5 and E6 are multi-class entries, so signing them discounted classes not yet reached.** E5 is
    filed under seven classes (epigenetic_writer, epigenetic_demethylase, epigenetic_deacetylase,
    epigenetic_reader, histone_acetyltransferase, nucleic_acid_methyltransferase, chromatin_reader)
    and E6 under four. The sheet keys each entry to its *first* class, so both came up under
    epigenetic_writer — and the demethylase, reader and acetyltransferase blocks are now smaller
    than their campaign totals suggest. The count of classes holding a draft fell 21 → 18 on eight
    entries for the same reason.
  - `status` for a signed draft reads e.g. *"written by Claude 2026-11-05; reviewed by the project
    curator 2026-12-10"*. **"written by", not "drafted by", on purpose**: `docs/index.html:383`
    tests `/draft/i` on this field, so any wording containing the substring "draft" would keep the
    card's draft pill and keep the entry in the header count. The drafting date is preserved so the
    provenance is not lost.
  - **The header now reads** *"Curated assay database last reviewed 2026-12-10 · data built
    2026-12-11 · 43 of 128 entries not yet reviewed"*. 85 entries carry a `reviewer`, 43 do not.
    Both halves of that line moved for the first time on 2026-12-10; it had read "no review date
    recorded yet · 96 of 128" that morning.
  - **IC3 was signed with its name unresolved.** Chunk 22 left a rename proposal undecided because
    the entry is called *Automated patch clamp* while now listing manual patch clamp and TEVC.
    Signing it ratifies the current name; the undecided row is still in
    `review/22_ic_electrophysiology_readouts`.
  - ~~**Reading the autophagy block turned up a real error in AUTO1**~~ **fixed and applied
    2026-12-11, chunk 25.** AUTO1's `conditions` said "GFP is quenched in acidic autolysosomes while
    mCherry persists, so **the red-to-yellow shift** reports flux" — the first clause right and the
    second its reverse, on the one sentence of the card that gives the direction of the result. Now
    reads "puncta shift from yellow (autophagosome, both fluorophores) to red (autolysosome, mCherry
    only) as flux proceeds, and the red-only fraction is what rises with flux". It was the first
    substantive error the sign-off reading found in 40 entries, which is the argument for reading
    each block rather than stamping it. **AUTO1's `reviewed_on` was bumped to 2026-12-11** on the
    owner's instruction, so the signature covers the corrected text; its `status` date moved with it
    and the drafting date 2026-11-05 is preserved. That makes AUTO1 the first worked example of the
    rule in the next bullet, and it moved `meta.last_curated` — the site header now reads *"last
    reviewed 2026-12-11"*, set by this one entry.
  - ~~**Reading the epigenetic_deacetylase block found E3's "Learn more" button is a broken
    link**~~ **fixed and applied 2026-12-11, chunk 26.** E3's `learn_more_url` held the bare DOI
    `10.1126/sciadv.abi6696`, and `docs/index.html:884` puts the value straight into the button's
    `href`, so with no scheme it resolved against the page's own path on GitHub Pages and 404d —
    a working-looking button that could not work. Now `https://doi.org/10.1126/sciadv.abi6696`.
    **All 41 published `learn_more_url` values are now http(s) URLs**; E3 was the only offender of
    128 rows. The second reading-pass error in 48 entries, after AUTO1. **No date bump was needed**:
    E3 was signed on 2026-12-11 and the fix landed the same day, so `reviewed_on` already covers the
    corrected value — unlike AUTO1, which was signed the day before its correction. The missing
    build-time guard is logged under 3.8.
  - **CYP1–CYP4 were signed before the EROD/MROD readout edit, which was flagged first.** EROD/MROD
    is 842 campaign-uses and one of the silent labels from 2.6, and the CYP entries are its home
    (2.7's next-steps list names it). Adding it later will therefore edit an already-signed entry.
    That is allowed but worth knowing: **a readout addition to a signed entry should bump its
    `reviewed_on`, or the signature covers text that has since changed.** The same applies to the
    TOP entries if plasmid relaxation and topoisomerase cleavage are added after those are signed.
  - **Twenty-nine of the 53 signed entries have a mechanical gap**: 19 no DOI, 24 no plates, 4 no
    screening row, the lists overlapping. Chunk 27 closed two individual gaps (LK1's plates, PDE2's
    screening row) but neither entry cleared — both still lack a DOI — so the entry count stayed at
    29 while the category counts fell from 25 plates and 5 screening rows. Measured against
    `docs/assay_db.json` and `data/screening_stats.csv` after the build: no DOI — GPCR7, PPI2, PPI3,
    ENZ3, ENZ4, R5, OX1, G7, AUTO2, T1, T2, T3, T5, E6, E13, **LK1, LY1, PDE2, PDE3**; no plate
    formats — GPCR7, GPCR10, PPI3, PPI4, ENZ2, ENZ4, CYP2, CYP3, CYP4, R5, OX1, G7, AUTO1, AUTO2,
    NR4, T1, T2, T5, E5, E13, E7, **LY1, PDE2, PDE3**; no screening row and so no measured HTS
    level — GPCR7, ENZ2, ENZ4, E5. Signing covered the curated prose, which is what only
    the owner can judge; these are fill-in jobs, not re-reviews. GPCR7 is the worst — it misses all
    three and has no kit row, and it is also the one remaining vendor-sourcing gap in 4b. **The
    abc_transporter block is the worst-sourced of them**: none of T1, T2, T3 or T5 has a DOI, though
    all four have a measured level. Of the 13 signed on 2026-12-11 only 5 were complete on all three
    (T4, E1, E3, E8, PDE1), against 3 of 10 the day before. OX1's `rating_notes` cite
    `usage_stats.csv` and `crawl/evidence.csv` rather than a paper, so its sourcing is traceable
    without a DOI; R5, G7 and the T entries have neither.
  - ~~One of those gaps can be closed from the entry's own text~~ **done in chunk 27**: LK1's
    `reagents` line already named "low-volume 384- or 1536-well plates" while its `plate_formats`
    was empty. The remaining 24 plate gaps all need an outside source.
  - **The counterscreen entries are split on whether they carry an evidence label, and nobody has
    decided which is right.** Of 31 counterscreens, 20 carry their parent entry's label and 11 carry
    none — H5, N3, P3, Ph3, Ph4, G6, GPCR7, IC5, U5, PDE2, ENZ4. The consequence is visible: a
    counterscreen with no label shows no campaign usage on its card. Measured 2026-12-11 while
    checking PDE2; it is a design question, not a defect in any one entry. Note that the measured
    HTS level is a *separate* channel — it comes from `readouts` through
    `screening_from_pubchem.py`, not from `evidence_labels` — which is why chunk 27 gave PDE2 a
    level (`high`, 1,293 records) while it still shows no campaign usage.

**It is cheaper than it was, because three things it used to need are now measured** and should not
take review time: HTS suitability is counted from screening deposits (3.9), biological relevance is
gone from the page entirely (3.9), and a missing `plate_formats` no longer invents a claim — the card
says "plate format not known". What is left is the part only the owner can do: whether `measures`,
`readouts`, `conditions`, `reagents`, `rationale`, `role` and `development_priority` are right.

**Completeness** (measured over the original 96; the sheet lists each set by id): 33 were complete on
the mechanical fields — DOI, curated plates, measured level — and so were pure sign-off; 27 had no
DOI; 8 no measured HTS level; 16 no plate formats at all. Re-run the sheet generator for current
figures after a sign-off pass; `SIGNOFF.md` is regenerated from the live data, not hand-maintained.

**R4 is still open.** Its `role` is `primary or confirmation`, the only compound role in the table and
the single `jsonschema` error against the published file (3.8). It was signed with the rest of Track
A on 2026-12-10 but the `role` was left alone, so the error stands: either split the row, pick one
role, or widen the schema.

Claude renders the `entry_proposals.csv` from the marked sheet; per `review/README.md` it never
proposes a `status`, `reviewer` or `reviewed_on` value itself.

**Correction to what this item used to say.** It recommended looking at LY1 first because its
*biological relevance* was rated only moderate. That rating no longer exists anywhere — 3.9 removed
biological relevance from the card, the glossary and the ordering — so the remark is moot. LY1 is
still a draft and still needs review, just not for that reason.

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

### 2.6 The term catalogue — ~~measured 2026-12-03~~ **applied 2026-12-10**
`crawl/term_catalog.csv`, 121 terms, 109 still candidates. Drafted as `review/13_terms_catalog`:
44 proposals, `measured_terms.csv` for all 121, and 39 drafted `data/readout_labels.csv` rows.
**Decided on 2026-12-10 from `review/13_terms_catalog/DECISIONS.md`: 39 accepted, 5 rejected.**

**What was decided.** Tier A all 19, Tier B all 11, Tier C 9 of 10 (T078 rejected: it matches T4
and T5, which already carry `Radiometric`, on the strength of 1 campaign), Tier D all 4 rejected
(0 campaigns each; the catalogue rows stay on disk for a later pass). The nine measured but
unproposed terms (PRESTO-Tango 56 campaigns, NanoBiT 38, ChIP 25, TMRM 19, SNAP-tag 17, lipolysis
14, vanadate-sensitive ATPase 12, cell-surface expression 11, comet assay 9) were **not** promoted,
so accepting any of them later costs a second relabel.

**`suppresses` was the one decision that split.** It was kept on T001 (Manual patch clamp) and T019
(TEVC), where the broad label is factually wrong, and dropped on T067 (SPA), T089 (Z'-LYTE), T081
(malachite green) and T068 (Thioflavin-T), where the broader label is true and merely coarse, so
both labels now ride on the campaign. The result is visible in the numbers and confirms the rule:
`Automated patch clamp` fell 24,768 → 23,337 campaign-uses, while `Radiometric`,
`Fluorogenic / FRET substrate` and `Absorbance / colorimetric` barely moved (+0, +0, +38) despite
SPA, Z'-LYTE and malachite green taking 3,975, 2,547 and 782 campaign-uses beside them.

**Result.** `usage_stats.csv` 118,095 → **122,088 rows**, readout labels **32 → 63** carried by the
data (31 of the 35 accepted technology terms get rows; BiFC, biotinylated RNA pull-down, FLIM-FRET
and PLA get none, all Tier C). No label disappeared. Build **128 assays / 114 kits / 0 warnings**,
312 tests and 690 subtests pass (645 before; the readout-label checks are subtested per row), same
single pre-existing schema error `['assays', 26, 'role']` and all 4,800 shards validate. Of the
4,800 changed shards, **3,999 differ only in the `retrieved_on` / `method_version` stamp and 801
have a real content change**, including all 37 class shards; no scope was gained or lost. Backups
`data\backup\*_20261210_150133.csv` (term table) and the merge's own usage/condition backups.

**Two things this reached that were not the point of the chunk:**

- **HTS suitability (3.9) improved on its own.** `screening_from_pubchem.py` reads
  `data/readout_labels.csv` and the readout rows of `usage_stats.csv`, so it had to be re-run and
  its coverage went **101 → 116 of 128 entries measured**; the unmeasured list fell from 27 to 12.
  AGG1 moved out of "names no readout this file can map" because Thioflavin-T is now a label, though
  it still has too few records to score. Technology labels with any screening record: 55, with 20 or
  more: 31.
- **Fifteen entries now print a percentage beside their own curated readouts**, which is the half of
  the vocabulary that reaches a card rather than only the "Most used" line: AGG1 and AGG3
  (Thioflavin-T, 313 campaigns in `protein_aggregation`), PDE1 (SPA, 107), GPCR1 (GloSensor, 50),
  Ph2 / ATP1 / ATP4 / H1 (malachite green and coupled-enzyme), GPCR4, GPCR6, IC4, E11 (SPA) and TF2
  (GeneBLAzer, 9). Counted by label rather than by entry, **only 6 of the 35 accepted technology
  labels were named by any entry's `readouts` text and 29 were not**, so those 29 showed only in the
  "Most used for GENE" line until an entry's text is edited to name them — an `entry_proposals.csv`
  change, not part of this chunk. **7 and 28 as of 2026-12-10**: see 2.7.

**One edit outside the chunk, forced by accepting T001.** `data/readout_labels.csv`'s
`Automated patch clamp` row carried the note "matches every 'patch clamp'; narrow it when a Manual
patch clamp label exists". Its pattern was replaced with the narrowed one chunk 11 had drafted for
exactly this moment, `^(?!.*\b(manual|conventional)\b).*patch[- ]clamp|qpatch|patchxpress|
syncropatch|ionworks|ionflux|patchliner`. IC3 and IC5 still match it, so no card lost its label.
The table is now 32 → **67 rows**.

### 2.7 Z'-LYTE is on K1's card — **applied 2026-12-10**, 28 silent labels left
`review/21_k1_zlyte_readout`, one `entry_proposals.csv` row, accepted and applied at the owner's
request. Z'-LYTE was the largest of the 29 labels 2.6 left silent: 371 usage rows and 2,547
campaign-uses, and **348 of 5,520 classifiable `protein_kinase` inhibition campaigns (6.3%)** for
K1, which ranks it ahead of Kinase-Glo luminescence (4.9%) and fluorescence polarization (4.6%),
both already on that card. K1's `readouts` now reads `... TR-FRET / HTRF; Z'-LYTE coupled-protease
peptide assay; mobility shift ...`. No aggregate run (usage rows come from `evidence_labels`, which
is untouched); `screening_stats.csv` was re-run because it maps readouts to labels, and **no entry's
level moved** — K1 stays `high` with 9 mappable readouts instead of 8. 128 assays / 114 kits / 0
warnings, 312 tests and 690 subtests pass, same single schema error.

**A general trap found doing it, which applies to the other 28.** The term's own name cannot be used
as the readout text. "Z'-LYTE coupled-protease **FRET** peptide" matches
`Fluorogenic / FRET substrate` as well — `\bfret\b` there is preceded by "protease " and followed by
" peptide", so neither the lookbehind nor the lookahead excludes it — and `readShare` takes the
**best** share of every label an item names, so the card would have printed that label's 35,965
campaign-uses instead of Z'-LYTE's 2,547 and hidden the number the edit exists to show. The wording
was shortened to drop the word FRET and checked against all 67 label patterns. **Check any new
readout phrase against the whole label table before adding it.**

**Where this stands now: 7 of the 35 accepted technology labels are named by an entry and 28 are
not.** Visible: SPA (3,975 campaign-uses, on GPCR4/GPCR6/IC4/PDE1/E11), Thioflavin-T (2,568, on
AGG1/AGG3), **Z'-LYTE (2,547, on K1)**, malachite green (782, on H1/Ph2/GTP6/ATP1/ATP4), GeneBLAzer
(711, on TF2), GloSensor (460, on GPCR1/PDE3), coupled-enzyme (410, on H1/ATP1/ATP4).

Of the 28 silent, **24 carry usage rows and 4 carry none** (FLIM-FRET, BiFC, biotinylated RNA
pull-down, PLA — all Tier C). The 24, largest first by campaign-uses: Manual patch clamp (2,424),
MST (2,027), plasmid DNA relaxation (1,756), EROD/MROD (842), topoisomerase DNA cleavage (578),
activity-based probe labelling (414), TR-FIA/DELFIA (400), TEVC (384), aPTT/PT (148), jump dilution
(130), P450 heme difference spectroscopy (124), HPLC/HPTLC (90), HDX-MS (85), chemoproteomic
pull-down (73), PhosphoSens (70), FRAP (29), MSD electrochemiluminescence (24), co-IP with immunoblot
(18), DARTS (15), HiBiT degradation (8), nanoDSF (8), genetically encoded biosensor (6), TRUPATH (4),
fluorescent substrate uptake (4).

**Manual patch clamp and TEVC were done on 2026-12-10 (2.8); MST on the same day (2.9).** Still
worth doing: **plasmid DNA relaxation plus topoisomerase DNA cleavage** on TOP1/TOP2/TOP3 (1,756 and
578 campaign-uses, both currently folded into `Gel-based (PAGE / EMSA)`), and **EROD/MROD** (842) on
the CYP entries.

### 2.8 Manual patch clamp and TEVC on IC3 and IC5 — **applied 2026-12-10**
`review/22_ic_electrophysiology_readouts`, 2 field changes accepted and **1 left undecided**, at the
owner's request. IC3's readouts gained `Manual whole-cell patch clamp` and `Two-electrode voltage
clamp in oocytes (TEVC)`; IC5's gained both too, with the manual one labelled as the hERG reference
method. 9 of the 35 accepted technology labels are now named by an entry, 26 are not.

**The measured case is strong for IC3 and absent for IC5.** For IC3 in `ion_channel` under
inhibition (1,837 classifiable campaigns), Manual patch clamp is 149 (8.1%), its second readout
behind automated patch clamp at 83.7%; TEVC is 17 (0.9%) at class scope but has 141 gene-scope rows
concentrated on ligand-gated channels (CHRNA7 54, HTR3A 24, SCN5A 24, GRIN2B 18). **IC5 carries zero
rows in `usage_stats.csv`** because its `evidence_labels` is empty, as a counterscreen, so no readout
on that card has ever printed a share and these two do not either — the change there is editorial.

**Two things flagged rather than worked around:**

- **IC3's name is now narrower than its content.** The entry is called *Automated patch clamp*, and
  the two readouts added are exactly the two chunk 13 established are **not** automated patch clamp
  (T001 and T019 both carry `suppresses = Automated patch clamp`). A rename to *Patch clamp and
  voltage clamp electrophysiology* is the chunk's third row, **left undecided** — `apply_review.py`
  skips it while the `decision` cell is blank and reports it as "1 row without a decision".
- **TEVC on IC5 is the weakest of the four additions.** IC5 is the hERG-and-related counterscreen,
  and TEVC's busiest genes are CHRNA7, HTR3A and GRIN2B, not KCNH2 — it is primary characterisation
  of ligand-gated channels in oocytes, not a cardiac-liability method. Added because it was asked
  for, and placed last in the list for that reason.

Also: the Manual and TEVC usage rows exist identically for **IC1 and IC2**, because all three share
`evidence_labels = Ion channel activity`, so the usage data does not single out IC3. IC1 and IC2 keep
showing both labels in their "Most used for GENE" line without naming them, which is right — those
are different experiments.

**The wording trap, second instance, and it bites the other way.** `Manual (conventional) whole-cell
patch clamp` matches **no label at all**: `Manual patch clamp`'s gap `[a-z -]{0,25}` does not admit
brackets, so neither "manual" nor "conventional" connects to "patch clamp", and the narrowed
`Automated patch clamp` pattern excludes any item containing "manual", so that one does not catch it
either. Every wording was checked against all 67 label rows first.

**One visible consequence**: IC5's measured HTS suitability moved **high → moderate**, because the
weighting now includes two methods with almost no screening deposits. For a counterscreen read by
manual electrophysiology that is the more honest level, but it is a change a visitor can see. IC3
stayed `low`.

### 2.8a A latent defect this exposed in `screening_from_pubchem.py` — **fixed 2026-12-10**
`entry_readout_labels` matched each pattern against the **whole** `readouts` field, while the page
splits on `[;|]` and tests each item (`split` in `docs/index.html`). The function's own docstring
claimed it used "the same keyword mapping as the page", and for an unanchored pattern it did.

Accepting T001 in 2.6 made `Automated patch clamp`'s pattern anchored
(`^(?!.*\b(manual|conventional)\b).*patch[- ]clamp|...`), and anchoring means something different
against a joined field than against one item. **The moment IC3 listed a manual rig beside the
automated one, the word "manual" appeared somewhere in the field and the automated label stopped
matching here while still matching on the page.** IC3 lost it, and was scored `very_low` on the 20
records of the readout it had just acquired instead of `low` on 94. The published table said so for
one build.

Fixed by splitting on `[;|]` and testing each item, which is what the docstring always claimed.
After the fix IC3 is back to `low`, basis `Automated patch clamp`, 94 records and 5 screens. **No
other entry's level moved because of the fix** (15 entries' mapped labels changed, all from the
chunk 13/21/22 additions). Pinned by 4 new tests in
`tests/test_screening_stats.py::TestAnEntrysReadoutsAreMappedOneItemAtATime`, which were checked to
fail against the old code — 312 → **316 tests**.

**The general lesson, worth remembering before the remaining readout edits:** an anchored pattern in
`data/readout_labels.csv` is only safe if every consumer splits the field the same way. There are
three consumers — the page's `readShare`, the page's instrument gating, and this script — and they
now agree. Any fourth must split too.

### 2.9 MST on the binding entries — **all 6 rows applied 2026-12-10**
`review/23_mst_binding_readouts`, **all 6 field changes applied**: ATP3, GTP3 and RNA2 first, then
G1, G2 and G3 after the owner weighed the fit concern below and chose to carry the 322 on the
entries that hold it. MST was the largest remaining silent label: 2,027 campaign-uses, 1,120 usage
rows, and 100% of its matching records unlabelled before 2.6. **MST is now named by G1, G2, G3,
GTP3, ATP3 and RNA2**, so 10 of the 35 accepted technology labels are named by an entry and 25 are
not. No entry's measured suitability moved; 316 tests pass; 128 assays / 114 kits / 0 warnings.

**MST's biggest number cannot pick an entry, and the obvious targets are the wrong ones.** Usage
rows are scoped by `evidence_labels`, so **G1, G2, G3 and G7 all show the identical 322
campaign-uses** purely because those four carry `Ligand binding affinity` and nothing else. That is
TODO 4b item 2 and the chunk-17 pairing rule appearing again. On fit, all four are poor homes,
because each is a **single-method entry whose `measures` line is that one technique's own
observable**:

| entry | measures | does MST report it? |
|---|---|---|
| G1 Thermal shift (DSF) | ligand-induced change in melting temperature | no |
| G2 Direct binding kinetics (SPR / BLI) | association/dissociation rates | no — MST gives a Kd, not kon/koff |
| G3 ITC | binding thermodynamics and stoichiometry | no — neither enthalpy nor stoichiometry |
| G7 ASMS | compounds selected from mixtures, read by MS | no — MST is not mass spectrometry |

MST belongs instead in the **multi-method direct-binding entries**, whose `measures` line asks a
generic binding question and whose `readouts` are already a list: **ATP3** ("compound binding to the
nucleotide pocket or an allosteric site", 36 campaign-uses), **GTP3** ("**affinity**, kinetics or
covalent modification", 19) and **RNA2** ("direct binding of compounds to the RNA or the RNA-protein
complex", **0** — accepted on fit, and it prints no share, like the IC5 rows in 2.8).

**G1, G2 and G3 were then accepted as well**, which is where MST's 322 campaign-uses actually
display — those three are the only entries naming MST whose evidence label carries that figure, so
without them the label is on the site but its biggest number is not. **The cost is the IC3 naming
defect, three times:** G1 is still titled "Thermal shift (DSF) binding check" and still *measures*
"ligand-induced change in protein melting temperature" while listing MST underneath, and the same
for G2 and G3. The `measures` lines were not touched, so each of the three now describes one of its
two readouts. Fixing that properly means either editing the three `measures` lines or the entry
below.

**Still the cleaner fix, and now the open item: give MST its own entry.** G1, G2, G3 and G7 are the
project's own
pattern for a generic biophysical method — one entry per method, named for it, with its own
`measures` line. MST is the fifth such method and the only one without an entry, which is exactly
why it has nowhere to go. A new generic entry (*Microscale thermophoresis (MST) binding check*,
`measures` = ligand-induced change in thermophoretic mobility in free solution, `evidence_labels =
Ligand binding affinity`) would carry the full 322 honestly and leave G1–G3 correct. That is a
`new_entries.csv` row needing a role, classes, conditions, reagents and both ratings, so it is a
separate chunk, the owner's call, and it would join the 2.3 draft backlog.

**One number this did not move, and it is informative.** G3 is still unmeasured for HTS suitability
even after gaining MST, because MST has fewer than 20 screening deposits — the `min_records`
threshold. G1 is `moderate` on 45 records and G2 `very_low` on 21, both still on their original
readout. So MST adds no screening evidence anywhere; it is a low-throughput biophysical method and
the table says so.

Not touched, with reasons in the chunk: G7 (ASMS, wrong method family despite the 322); K3 (85),
R1/R2/R5 (107), U6 (48), NR3 (39), TF1 (33), GTP7 (19), E4/E9/E12, PPI1/PPI3/PPI4, IC4 — all
tracer-displacement, immunoassay, membrane or proximity formats, and MST is not run as a displacement
assay; E5 (cellular, and MST is cell-free).

Each term was matched against all 455,000 assay records in `build_cache/`, replaying `m2_label.py`
exactly (same `norm()`, same word-bounded literal regex, same text), so every row says how many of
our campaigns it would label and what those campaigns are labelled today.

- **The catalogue is inert as written**: only 8 of 121 terms match a single campaign with the
  crawl's own phrasing, and 5 of those already had hand-written `label_synonyms` or are already in
  the vocabulary. A methods sentence from a paper is not how a screening record is worded, and the
  labeller matches literals. Every proposal therefore carries synonyms written for campaign text
  and measured; together they reach 3,763 campaign slots.
- **19 fill a gap** (campaigns with no technology label today): Thioflavin-T 366, MST 189,
  DELFIA 170, coupled-enzyme 114, MSD electrochemiluminescence 99, TEVC 93, EROD 83, co-IP 52,
  GloSensor 51. TEVC also answers part of 2.2 — those 93 campaigns are not patch clamp at all.
- **11 split a label we already have**: SPA 931, Z'-LYTE 437, plasmid relaxation 187, malachite
  green 184, manual patch clamp 172, ABPP 164. Z'-LYTE is the concrete case for splitting
  "Fluorogenic / FRET substrate", which section 5 lists as over-broad.
- **4 false friends were caught and removed before proposing**: `wheat germ agglutinin` found SPA
  beads, `asp uptake` found `[3H]D-Asp` (norm() strips the plus), `droplet formation` found lipid
  droplets, `tcspc` found tryptophan lifetimes. T021 was renamed, because its words find GeneBLAzer
  reporter-gene assays rather than the surface-expression readout the catalogue describes.
- Accepting anything here means **one m2 relabel, then the aggregate** — batch the terms into one
  pass. The scripts that produced the numbers are in `review/13_terms_catalog/method/`.

Chunk 13 supersedes chunk 11's `term_proposals.csv` (the same 23 terms, measured, plus 21 more).
Chunk 11's `entry_proposals.csv` keeps the owner's notes on K1 and R4 and is untouched.

---

## 3. Known defects and limits in the app

Ordered worst first. Items 3.1-3.5 came out of the code review on 2026-11-19; 3.6-3.7 were found
while building other things. **3.2 to 3.6 were fixed on 2026-12-01** and are kept here with what was
actually wrong, because each explains a decision in the current code. What is still open in this
section is **3.1** (the structural one), **3.7** and **3.8**.

### 3.1 The page shipped 113,054 usage rows to show about ten — **fixed 2026-12-01**
The usage table is no longer in `docs/assay_db.json`. It is written one file per scope under
`docs/usage/gene/<GENE>.json` and `docs/usage/class/<class_id>.json`, and the page fetches only the
scopes it reads once a protein is looked up: that protein's own file plus the one to three function
classes it matched.

| | before | after |
|---|---|---|
| First fetch | 13.62 MB | **1.90 MB** |
| Rows expanded before the page is usable | 113,054 | 0 |
| Usage data for one lookup | all of it | a median 1.6 KB gene shard plus 1-3 class shards |
| Three lookups measured in the browser | 11.8 MB | **111 KB over 5 requests** |

`assay_db.json` gained `usage_index`, which lists the scopes that have a file. The page reads it
before fetching, so the many proteins with no campaign data cost no request rather than a 404 each.
Switching effect, plate or instrument fetches nothing further: one shard holds every effect view,
readout and plate row for its scope. A class shard is shared between proteins, so after a few
lookups most are already in hand.

Schema **0.5 → 0.6**. `schema/usage_shard.schema.json` is new and describes one shard; the old
`usage_stats` description moved into it. 21 tests in `tests/test_usage_shards.py`, plus the
published-file checks now cover every shard. Verified in headless Chrome from the browser's own
resource timings: startup fetches no shard at all, a lookup fetches only its own scope and classes,
a repeat lookup fetches nothing, and a protein the index does not list asks for nothing.

Two things this also improved: a data change now rewrites only the shards that changed rather than
one 13.6 MB blob (see the repo-weight note in 3.8), and `docs/.nojekyll` was added so the Pages
deploy stays a straight copy of the folder now that it holds about 4,800 files.

**Cost:** the build takes about 6 s instead of 2 s, and the test suite about 75 s instead of 15 s,
almost all of it reading and comparing those files. If that becomes annoying, the thing to cut is
the committed-versus-fresh shard comparison in `tests/test_published_file.py`, not the build.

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
- **`build_db.py` does not check that `learn_more_url` is a URL**, so E3's bare DOI built with 0
  warnings and shipped a "Learn more" button whose relative `href` 404d (found 2026-12-11; the data
  side was fixed in chunk 26, so all 41 published values are http(s) URLs today). One line — warn
  when the value is non-empty and starts with no scheme — would have caught it at build time.
  `esc()` at `docs/index.html:884` makes the value safe but not valid. **The guard is still worth
  adding**: the data is clean only because it was checked by hand, and nothing stops the next entry
  reintroducing it.
- **`scripts/test_bindingdb.py`** is the last copy of the old gene lookup (`gene_exact` with
  `size=1` and `fields=accession`), so it can still resolve a symbol to the wrong protein — see 3.6.
  It is an exploratory script rather than part of the pipeline or the test suite, so it was left; one
  line to bring in line if it is ever used again.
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
  version control or should be built by CI. **Smaller since 3.1**: the file itself is now 1.9 MB,
  and the 15.8 MB of usage shards beside it are about 4,800 separate files, so a data change creates
  new blobs only for the scopes that actually changed instead of one 13.6 MB blob every time.

### 3.9 Both card ratings were curator guesses with no rubric — **HTS suitability grounded, biological relevance removed, 2026-12-02**

Every card carried two five-level meters, "HTS suitability" and "Biological relevance". Both were
single columns of `data/assays.csv`, typed by hand. Searching the whole repository found **no
rubric**: the only definition of either scale anywhere was the one-line gloss in the page's own
glossary. Two things made that worse than a cosmetic problem.

- `biological_relevance` carried **40% of the default sort** (`relevance()` was `0.6 × occurrence +
  0.4 × rating/5`), and every one of the 113 entries sat in the top three levels — `low` and
  `very_low` were never used, so it was a three-level scale wearing five bars.
- `screening_suitability` silently generated a **plate-format claim**: `plateEst` mapped the rating
  to "96, 384 and 1536" / "96 and 384" / "96 only", and `platesOf` used it whenever an entry had no
  curated `plate_formats` (70 of 113) and the protein had thin plate data. The page was telling
  scientists an assay runs in 1536-well plates because someone had typed `high`.

**What was done.** `scripts/screening_from_pubchem.py` (new) counts, per readout, how many
individual public assay records ran that readout *as a primary screen*: PubChem's own
`activity_outcome_method` is `screening`, or the record's name says uHTS/qHTS, or its own text puts
it in a 1536-well plate. An entry's readouts are weighted by how often campaigns used each, from the
readout rows of `usage_stats.csv`. Output is `data/screening_stats.csv`; `build_db.py` validates and
publishes it as `screening_stats` (schema 0.7); the card shows the level with its evidence, "k of N
records were screens". Biological relevance is gone from the card, from the glossary and from the
ordering, which now rests on measured occurrence alone. Both columns stay in `assays.csv` and are
still validated, so a review chunk cannot slip in an unrated entry; neither reaches the page.

**Three designs were measured and discarded; the script's docstring keeps the numbers.** Per
campaign (a campaign holds several assays, so a 1536-well screen credited its own ITC follow-up —
caught by "Crystallography / cryo-EM: 95% dense plates"); as a share rather than a count (a share
punishes a readout also used for confirmation: TR-FRET 27% against thermal shift's 58%, while having
112 screening records to its 26); and per entry by the best readout available (63 of 101 entries
came out `very_high`, and GPCR6 — radioligand binding on membranes — inherited TR-FRET's score).

**Result.** 101 of 113 entries have a measured level: very_high 26, high 32, moderate 22, low 17,
very_low 4 — all five bands in use. Against the curator ratings they replace: 38% exact agreement,
86% within one level, 13 entries moved two levels. The instructive ones are `GPCR6` high → low
(radioligand binding on membranes: 234 screening records in 1,627, and radioligand binding on its
own has 8 in 430) and `E11` high → low (radiometric). Twelve entries get no level and say so rather
than falling back to a guess: AGG1, E5, ENZ2, ENZ4, G3, GPCR7, GTP5, K2, K4, PDE2, Ph3, U5.

**What is left here.**
- ~~The 12 unmeasured entries~~ **Re-measured 2026-12-10** after chunk 13 grew
  `data/readout_labels.csv` from 32 to 67 rows: coverage is now **116 of 128 entries**, up from 101,
  and the unmeasured list fell from 27 to **12 — AGG1, E5, ENZ2, ENZ4, G3, GPCR7, GTP5, K2, K4,
  PDE2, Ph3, U5**, levels very_high 30, high 41, moderate 23, low 18, very_low 4. The split is now
  8 that name no readout this file can map (ENZ2, ENZ4, GPCR7, K2, K4, PDE2, Ph3, U5 — K2 is "same
  readout as K1", GPCR7 is a counterscreen with no readout of its own) and 4 that name only readouts
  with fewer than 20 deposits (AGG1, E5, G3, GTP5). **AGG1 crossed from the first group to the
  second** because Thioflavin-T is now a label, which is the mechanism this item predicted: giving
  an entry readouts the label table can match does measure it, but only if the deposits are there.
  The remaining 8 need a readouts edit; the 4 need a newer deposit source.
- The evidence base skews to the NIH MLSCN/MLPCN era (roughly 2004-2012), so a readout that became
  routine later is under-counted: mobility shift (Caliper) has 126 records and 1 screening record.
  Stated in the glossary and the README. Fixing it needs a newer deposit source, not a code change.
- Whether to delete the two curator columns from `assays.csv` is the owner's call. They are dead
  weight on the page now but harmless, and deleting a column means an `apply_review.py` pass.

---

## 4. Counterscreens

### 4.1 ~~Part B: 20 of 39 classes have no counterscreen of their own~~ **done 2026-12-07**
**Drafted 2026-12-03 as `review/12_counterscreens_part_b`, all 15 accepted and applied 2026-12-07**
(apply, `fetch_citations.py`, the aggregate, `build_db.py`). The site now carries **128 assays, 0
warnings**, and all 15 new entries have usage rows — R5 1,171 down to AUTO2 30, none at zero.
Backups `data\backup\*_20261207_122807.csv`. Every row still reads `status = draft by Claude
2026-12-03; needs expert review` with no `reviewer`, so the 15 join the 2.3 backlog until signed off.

Classes that were missing: `receptor_ectodomain`, `abc_transporter`, `solute_carrier`, `epigenetic_writer`,
`epigenetic_demethylase`, `ppi_domain`, `e3_ligase`, `dub`, `nuclear_receptor`, `rna_binding`,
`autophagy`, `small_gtpase`, `cytochrome_p450`, `histone_acetyltransferase`,
`nucleic_acid_methyltransferase`, `chromatin_reader`, `atpase`, `transcription_factor`,
`secreted_ligand`, `protein_aggregation`. They fall back to the generic readout-interference row G6.

Covered today by: K6, H5, DNA1, N3, P3, Ph3, Ph4, GPCR7, IC5, U5, E7, E9, PR4, PDE2, ENZ4. Two
patterns recur and are the templates the chunk follows — a family or isoform selectivity panel, and
a target-independent control such as GPCR7's parental cell line.

The new ids are PPI4, R5, CYP4, AUTO2, T5, NR4, U7, RNA3, AGG3, E13, ATP4, E14, E15, GTP7, U8.
Five classes are paired into shared rows where the data already pairs them (R1/R2 serve both
receptor classes, T3/T4 are one experiment read either way, TF1 already names a labeled DNA duplex,
and the three writer classes share one cofactor chemistry). Six DOIs were resolved in Crossref; the
eight rows that cite none are standard practice rather than one paper's finding.

Verified after applying: 113 to **128 assays, 0 warnings**; 312 tests and 645 subtests pass; the
schema reports the same single pre-existing error (R4's `role`, which is 3.8) as before, and all
4,800 usage shards validate. Of the 4,809 changed files, 4,090 differ only in the build date stamp;
the 710 real changes are the 20 class shards for exactly these classes, 690 gene shards, and the
seven data and build_output files. 5 new citations were fetched; the other two DOIs were already in
`data/citations.csv`.

Note: two attempts to draft this text in the 2026-11-20 session were stopped by a safety classifier
before completing; the 2026-12-03 pass went through. Part A (the liability-screen pointer line) is
done and shipped.

---

## 4b. Vendor links for every assay — started 2026-12-07

**Measured 2026-12-07.** Only **28 of 128 assays have a vendor option**, and **24 of 39 protein
classes show none at all**. The covered classes are exactly the ones chunks 01–04 worked; chunk 06's
12 new classes never got kits (the `06b` row in `review/README.md`) and chunk 12's 15 counterscreens
landed with none. On the page this shows twice: the card prints "No vendor option recorded yet for
this assay", and the **Availability** filter's "Commercial kit available" option returns nothing at
all in those 24 classes.

Owner decisions taken 2026-12-07: work the **highest-traffic classes first**, and **count services
and instruments** as vendor options, not kits only (chunk 04's `[3H]SAM` row with
`format = radiochemical (not a kit)` is the precedent, and the page already says "Kits and
services").

**Batch 1 applied 2026-12-07** from `review/14_vendor_links_batch1` plus the follow-up
`review/14b_enz4_fix`: **22 new kits (C58–C70, C72–C80) and 10 field updates**, covering all 26 of
26 entries. **C71 was rejected** — see the Ellman note below. Classes: protein_kinase (12,043
campaigns), ppi_domain (9,942), receptor_ectodomain (6,497), protease (5,969), enzyme_other (5,964),
oxidoreductase (5,088), cytochrome_p450 (4,426).

Result on the site: **entries with a vendor option 28 → 55 of 128**, and **classes showing none
24 → 15 of 39**. protein_kinase, ppi_domain, receptor_ectodomain and secreted_ligand are now at
100%. Build reports 128 assays, **79 kits, 0 warnings**.

The cheapest coverage came from kits already in `data/kits.csv` whose entry list was simply narrow:
**C39's `target_scope` already listed PXR, CAR and AhR**, exactly CYP3's reporter readout, and
**C13 Agilent RapidFire MS was already pan-class with readout Mass spectrometry** while MS is 80% of
CYP campaigns and 54% of K5's. C13 also had **no `url` at all** and `status = unverified`, so it
rendered with a red UNVERIFIED flag and no vendor link — both repaired in the same file.

Products were ranked by our own campaign usage, not vendor claims, from the published readout share
in `data/usage_stats.csv` plus a 45-product corpus scan (`method/vendor_reach.csv`). That reverses
the marketing order in three places:

- **CYP: mass spectrometry is 80%** of campaigns, luminescent Glo 5%. So pooled human liver
  microsomes (named in 134 CYP campaigns) rank above P450-Glo, and several P450-Glo sibling isoform
  kits list as discontinued.
- **Protease: SensoLyte, the obvious branded kit, is named in 1 campaign.** Fluorogenic substrate is
  72%, with AMC/AFC substrates in 130 — so the rows are substrate catalogues and custom synthesis.
- **Cholinesterases: Ellman's reagent is the method, 525 campaigns.** It is DTNB, a generic chemical
  with no single vendor, so it cannot be a kit row at all. C71 proposed the fluorescent Amplex
  alternative and said in its own usage note that it is not the common choice; **the owner rejected
  it 2026-12-07**. The honest answer the kit row could not give went into the entries instead:
  **`review/15_enz1_reagents` and `review/16_enz4_reagents` were applied 2026-12-07**, so ENZ1's
  `reagents` field now names DTNB for cholinesterases, Amplex Red with HRP for peroxide-producing
  oxidases and NAD(P)H for dehydrogenases, and ENZ4's says the same substrate and detection
  chemistry is used for every isoform so a difference means selectivity rather than format.

Two more places our data contradicts the marketing order, found while finishing the batch:
**NanoBRET beats NanoBiT 44 campaigns to 2** for cell-based PPI, and **ELISA is not the R-class
readout** despite leading R1's own `readouts` field — SPR/BLI is 37% and "DuoSet / Quantikine"
matched 1 campaign, so no branded ELISA row was proposed.

**A mistake worth recording.** When the owner was asked how to decide the chunk, the option text
claimed that rejecting C71 would leave ENZ4 covered by C70 and C72. It would not: C70 served ENZ1
and ENZ2, C72 serves P1 and P3, and C71 was ENZ4's only row. ENZ4 shipped for a few minutes reading
"No vendor option recorded yet". Fixed by `review/14b_enz4_fix`, one `kit_updates.csv` row widening
C70 to include ENZ4 — justified by ENZ4's own `readouts` field, which says "Same formats as ENZ1",
while ENZ1's readouts name Amplex Red. **Check which entries a row is the SOLE cover for before
proposing a rejection.**

**Batch 2 part A applied 2026-12-07** from `review/17_vendor_links_batch2a`, all 7 rows accepted as
drafted: 7 `kit_updates.csv` rows and no new sourcing at all. These are the kits we already own
whose `applies_to_entries` was merely narrow — C13 (RapidFire MS), C60/C61 (ADP-Glo / Kinase-Glo),
C66/C67 (Biacore / Octet) and C74/C75 (Alpha beads / HTRF anti-tag cryptates), all target-agnostic
by construction. Result: **entries with a vendor option 55 → 82 of 128**, **classes showing none
15 → 7 of 39**, 128 assays / 79 kits / 0 warnings, 312 tests and 645 subtests passing. No kit was
added, so no new sourcing and no `fetch_citations.py` run were needed.

**The rule that made it work, and the one that failed.** Matching a pan-class kit to an entry by
*readout label* produces nonsense — it paired AGG1 (Thioflavin-T) with an HDAC fluorogenic kit,
ATP1 (ATPase) with an insulin ELISA, and G1/G2/G3 each with ADP-Glo at a nominal 100% on 2
campaigns. A readout label is a category, not a product. What works: **the entry's own curated
`readouts` field must name the technology the product is**, with the usage share as corroboration
only. Two fit rules fell out of it — a proximity reagent (C74, C75) needs an entry that actually
measures binding or displacement, and a nucleotide reagent (C60, C61) needs turnover. Together they
rejected 15 pairings.

**Batch 2 part B applied 2026-12-08** from `review/18_vendor_links_batch2b`, all 31 rows accepted as
drafted: 22 new kit rows (C81–C102) and 9 field updates. Every product was sourced by reading the
vendor's own page or, where the site refused automated reads, its own published manual or flyer.
Result: **classes showing no vendor option 7 → 0 of 39**, entries with one **82 → 105 of 128**,
128 assays / 101 kits / 0 warnings, 312 tests and 645 subtests passing. No new kit carries a DOI, so
no `fetch_citations.py` run was needed, and no entry changed, so no aggregate run either.

**The vendor-link goal set on 2026-12-07 is met**: every protein class on the site now shows at
least one kit, service or instrument, so the Availability filter's "Commercial kit available" option
no longer returns nothing for a whole class anywhere.

**Seven places our data contradicted the catalogue**, which is the value in this batch:

- **PNPP is the most-used phosphatase substrate (252 campaigns, 50 proteins) and Thermo sells it as
  an alkaline-phosphatase ELISA reagent.** It outranks DiFMUP (135), which is the substrate Ph1's
  own text names — and DiFMUP's page sells it for acid phosphatases at low pH, while it is used at
  neutral pH for tyrosine phosphatases.
- **For PDEs the radiometric SPA assay beats the branded luminescent kit 247 to 5.** Revvity's
  [3H]cAMP/cGMP SPA leads; Promega's PDE-Glo, the obvious catalogue answer, is almost unused.
- **The highest-usage product in the batch is a plain chemical**: Thioflavin T, 349 campaigns, sold
  by Cayman in gram quantities and not as a kit, so no vendor owns the standard aggregation assay.
  Same shape as Ellman's reagent, except ThT has a catalogue and CAS number, so it can be a row.
- **Autophagy's branded tandem sensor is named in 0 campaigns** while LC3-II and p62 Western
  detection is named in 29. Both are proposed: one is what AUTO1 describes, the other is what people
  do.
- **The DSF literature cites a gel stain.** SYPRO Orange S6650, cited constantly for thermal shift,
  is catalogued by Thermo as a protein gel stain for PAGE read on a transilluminator.
- **Calcein-AM's efflux use is the literature's, not the catalogue's** — Thermo's page describes
  only viability, with efflux appearing once as a caution about dye retention.

**The same mis-scoping mistake surfaced a second time, and it is now a pattern.** C54 was recorded
as BPS's PARP1 kit, which is why `adp_ribosyltransferase` showed nothing for any protein but PARP1
despite three PARP kits already being in the data. Its `scope_note` already said in prose that BPS
sells kits for the other family members — but **`target_scope` is the field the page's filter reads
(`kitsFor` at `docs/index.html:741`), and the prose is not the filter.** Batch 1 found the identical
shape in C39, whose `target_scope` already listed PXR, CAR and AhR while nothing pointed it at CYP3.
**Before sourcing a new product, check whether an existing row's `target_scope` is just too narrow.**

**A correction to what this file said earlier.** The note below claimed R&D Systems' ***Universal***
Chemiluminescent PARP Assay (C55) was the clearest case of a mis-scoped kit, assuming "Universal"
meant across the PARP family. `rndsystems.com` and `bio-techne.com` both timed out on 2026-12-08, so
it could not be checked, and what was visible suggests "Universal" may mean cross-species
conservation of one enzyme instead — in which case `target_scope = PARP1` is correct and there is
nothing to fix. **C55 is untouched and the question is open.** The class no longer depends on the
answer.

**Batch 2 part C applied 2026-12-08** from `review/19_vendor_links_batch2c`, all 22 rows accepted as
drafted, the flagged C34 → TF2 widening included. This covered the last 23 entries that showed no
vendor option — all in classes that already showed one, so none was visible as a hole in a whole
class. 12 widenings of pan-class kits already in the table plus 10 newly sourced products
(C103–C112). Result: entries with a vendor option **105 → 124 of 128**, gene-scoped-only **3 → 2**,
build **128 assays / 111 kits / 0 warnings**, 312 tests and 645 subtests passing, same single
pre-existing schema error and no new one. No new kit carries a DOI, so no `fetch_citations.py` run
was needed, and no entry changed, so no aggregate run either.

**Twelve of 22 rows are widenings, which makes this the third batch running where the cheapest
coverage came from a kit we already own** (C39 in batch 1, C54 in part B, twelve at once here).
Checking existing `target_scope`/`applies_to_entries` before sourcing anything new has now paid
three times and should be the first step of any future batch.

**Four entries are left uncovered, each for a stated reason:**

- **Ph3** — no row on purpose. "Activity assay with and without reducing agent" means DTT, a bulk
  chemical no vendor sells as an assay. Same conclusion as Ellman's reagent in chunk 14.
- **GPCR7** — **the best lead left.** Eurofins DiscoverX does list a "Parental Cell Lines" category,
  but its catalogue renders client-side and no product page, catalogue number or host background
  could be read, and nothing says a parental line is the negative control for the matching
  PathHunter assay. Our corpus names these cells in 29 campaigns across 27 GPCR proteins, so the
  usage evidence is strong and only the sourcing is missing.
- **ATP2** — partly sourced and deliberately scoped narrow. C110 (Thermo IL-1β ELISA 88-7261-22)
  covers the inflammasome arm and is scoped to **NLRP3 only**. An IL-1β kit says nothing about a
  kinesin mitotic-arrest or HSP90 client-protein campaign, and a pan-class scope here would be the
  mismatch chunk 17 was built to prevent. The other two arms are unsourced.
- **PR2** — untouched, and arguably already finished: C56 covers PARP1 and PARP2, the only members a
  PARPtrap kit exists for.

**New findings from part C:**

- **Our most-named automated patch-clamp platform is no longer sold.** Molecular Devices' IonWorks
  and PatchXpress lead `ion_channel` at 198 campaigns on 32 proteins, ahead of Sophion (166) and
  Nanion (20), and none of IonWorks Barracuda, IonWorks Quattro, PatchXpress 7000A or IonFlux
  appears on moleculardevices.com's product index now. No page says they are discontinued; they are
  simply absent. The rows proposed (C103 Sophion, C104 Nanion) are what you can still buy, not what
  the literature most describes. **This is also a caution for TODO 2.2**: a good share of those
  ~2,800 unqualified "patch clamp" campaigns is historical.
- **C40 (PolarScreen) is probably mis-scoped and could not be checked.** `target_scope = ESR1`,
  while the corpus names PolarScreen in **90 campaigns across 10 different nuclear receptors** — the
  strongest unverified widening lead anywhere in the data. Thermo's nuclear-receptor hub 404s and
  its site search renders client-side, so no row was written rather than guessing a `target_scope`.
  **Pick this up when a reachable PolarScreen page is found.**
- **TF2's β-lactamase arm is unsourced** for the same reason: GeneBLAzer (17 campaigns on 6
  proteins) is recorded nowhere, though TF2 itself is covered by C34.
- **Sites that refused automated reads**, recorded so later batches do not retry them: IDT (redirect
  loop), Revvity (403), R&D Systems / Bio-Techne (timeout, second session running), Eurofins
  Genomics (404), Sigma-Aldrich (timeout), Thermo's site search and nuclear-receptor hub.
- **Malachite green is sold for something else.** C85's `scope_note` quotes Echelon writing the kit
  for "lipid and protein phosphatase activity"; a GTPase is neither, but the reagent detects free
  orthophosphate whatever released it, so GTP6 works. A use the vendor does not advertise.
- **One widening is a stretch and is marked for possible rejection**: C34 → TF2. The codes
  catalogued on C34 are the four GPCR response-element vectors, while TF2 needs the factor's own
  response element in a promoterless pGL4 backbone.

**Helicase unwinding kits applied 2026-12-09** from `review/20_helicase_unwinding_kits`, all 3 rows
accepted as drafted. Part C left H2 with only C112, which is a custom-oligo
substrate supplier rather than a kit, so the off-the-shelf unwinding kits were sourced: **C113**
ProFoldin DU050K (pan-class — "The kit does not include the helicase", so it runs with whatever
helicase you supply; Quazar 570 / BHQ-2 duplex plus a trapping strand, continuous read) for H2 and
H5, **C114** ProFoldin's "Plus" kits with the enzyme included (DU050BLM, DU050PQ and the matched
ATPase kits BLM100ATP, HDPQ100KE) scoped to BLM and POLQ, and **C115** BPS Bioscience 78852 (WRN)
and 83628 (DHX9), TAMRA/BHQ, also enzyme-supplied and so gene-scoped. Result: 3 changes, 0
conflicts, **128 assays / 114 kits / 0 warnings**, 312 tests and 645 subtests passing, no new schema
error. No new kit carries a DOI, so no `fetch_citations.py` run, and no entry changed, so no
aggregate run. **Coverage stays 124 of 128** — H2 and H5 were already covered, so this improves the
answer rather than filling a hole.

**A fourth instance of the no-branded-owner pattern.** The corpus scan finds **zero records
anywhere in our data** naming ProFoldin or any "helicase activity assay kit", while the TAMRA/Black
Hole Quencher chemistry those kits are built on appears in 11 campaigns on 4 helicase proteins,
gel-based unwinding in 13 and forked-duplex substrates in 10. The field uses the chemistry and makes
its own substrate. Same shape as Thioflavin-T (chunk 18) and Ellman's reagent (chunk 14), and it is
now frequent enough to expect: **for cell-free assays on less-studied classes, the standard method
often has no branded owner, so the right row may be a reagent or a custom-synthesis supplier rather
than a kit.**

Two smaller notes from the same work: the BPS datasheets were recovered by reading the PDFs directly
and extracting the text locally with `pypdf`, because `bpsbioscience.com` still refuses automated
page reads — the same route that rescued four documents in chunk 18. And the helicase class's
busiest proteins are SMARCA2 (82 campaigns) and SMARCA4 (78), neither of which any of these kits
covers; the kits exist for POLQ (22), WRN (19), BLM (16) and DHX9 (4).

**Still to do:**

1. **The vendor-link work is now down to four sourcing gaps**, each blocked on a page that could not
   be read: a reachable **DiscoverX parental cell line** page for GPCR7, a
   reachable **PolarScreen** page to settle C40's scope, a **GeneBLAzer** page for TF2's second arm,
   and the **kinesin and HSP90 arms of ATP2**. The IDT custom-oligo row (C112 uses Bio-Synthesis
   instead) is worth revisiting if IDT's site ever becomes readable, since IDT is the vendor our
   campaigns actually name.
2. **A caveat found in my own method**, worth remembering for later batches: scoping campaigns to a
   class by whether the *protein* carries that class inflates any class that co-occurs with kinases
   — the "ppi_domain HTRF" matches turned out to be records like `ABL1: Inhibition of Abl by HTRF
   assay`. That is TODO 3.7's PPI-over-firing problem appearing in a measurement. Use the published
   readout share, which is scoped by the entry's own function label, not a raw per-class count.

---

## 5. Pipeline work not run

- **Three new public sources are on disk but nothing reads them (added 2026-12-11).** All under
  `data/public/`, so gitignored and per-machine. Two uses are worth the work; neither is started.
  - **`context` is 92.1% right, measured 2026-12-11 — the first accuracy figure for any of our
    labelling, and it needed no download at all.** `build_cache/m2_data/<GENE>_labeled.csv` already
    carries ChEMBL's `bao` term next to our own derived `context`, so the comparison was already
    joined and sitting on disk. Over **454,860 labelled campaigns in 5,852 genes** (443,227 of them
    ChEMBL), **389,877 rows are comparable: 358,940 agree (92.1%) and 30,937 do not.**
    - **The 18,982 largest disagreements are deliberate, and 18,962 of them are ours to keep.**
      They are rows we call cell-free that ChEMBL calls `cell-based format`, which looked like the
      misleading direction until the cause was traced. `context_of` already reads `bao` at
      `m2_label.py:339` and accepts ChEMBL's answer unless one of our rules overrides it; every one
      of the 18,982 traces to such a rule and the "no rule fired" category is **zero**. Causes:
      **12,739 (67.1%)** protein expressed in Sf9/insect/*E. coli* cells then assayed as purified
      protein (`EXPRESSION`); **3,813 (20.1%)** membrane and membrane-vesicle assays (`MEMBRANE`);
      **2,406 (12.7%)** [35S]GTPγS and Eu-GTP binding, concentrated on opioid, adenosine and
      cannabinoid receptors where the format is standard; **24** hosts named without the word
      "cells" (`HOSTS`). Only **20** are real errors — see the held fix below.
    - **The other 11,955 disagreements run the other way and this is where the real defect is**
      (measured 2026-12-11). We say cell-based, ChEMBL says a biochemical or cell-free format.
      Attributed with a faithful reconstruction of the decision — including the term override at
      lines 697-699 — that **agrees with the stored `context` on 451,746 of 454,860 rows
      (99.315%)**. Causes: **P1 `CELLISH` 7,586 (63.5%), of which 5,603 are wrong**; **T, the
      cell-based-only term override, 3,984 (33.3%), of which only 104 are wrong**; P3 `cell_type`
      278, mixed; U unattributed 94; P2 `ANTIPROLIF` 13, wrong.
    - **The defect: 5,267 lysate assays are published as cell-based** (plus 336 microsome and
      vesicle ones). They name a cell lysate, kinobeads, MIB, a homogenate, a cell extract or a
      proteomics pull-down — no intact cell anywhere — and `CELLISH` matches the bare word "cell" in
      "cell lysate". ChEMBL classes 4,847 of them `subcellular format`, which is exactly BAO's class
      for a lysate, so here **our label is wrong and ChEMBL's is right**. It hid in kinase
      chemoproteomics: RPS6KA3 66, RPS6KA1 56, MARK2 46, PLK1 45, CDK2 41, then JAK1, MAPK14, MARK3,
      STK24, STK10. It also moves `in_v1_scope`, which is set from `context` at line 709. Held fix
      in 5.1 below.
    - **The honest pair of figures is 92.1% raw agreement and about 98.5% correct.** Of the 30,937
      disagreements roughly **5,740 are ours** (5,603 + 104 + 13, plus some mixed P3) and the rest
      are ChEMBL's errors or vocabulary mismatch — so our own error rate on this axis is about
      **1.5%**, nearly all of it the lysate bug. The 5,740 is pattern-matched, not read row by row.
    - **3,790 rows cannot be expressed at all**, because BAO calls them `tissue-based format`
      (2,987) or `organism-based format` (803) and we have only cell-free and cell-based. This is
      the concrete argument for the `scope` split, measured rather than argued.
    - Not comparable: **49,560 rows (10.9%) carry the bare parent `assay format`** and 11,633 carry
      nothing — close to the ~10% unspecified rate the paper reports for ChEMBL.
    - **109 of the 128 entries** have genes carrying a usable BAO term, none of them thinly (every
      covered entry has at least 30 records); 77 are curated cell-free and 32 cell-based. The 19
      with none are ENZ2, ENZ4, G4, G6, GPCR7, H5, IC5, K2, K4, N3, P3, PDE2, Ph3, Ph4, T1, T2, U3,
      U4, U5 — and **all eleven counterscreens carrying no `evidence_labels`** (H5, N3, P3, Ph3,
      Ph4, G6, GPCR7, IC5, U5, PDE2, ENZ4, found under 2.3) are in that list, so the two gaps have
      the same cause. The other eight are ENZ2, G4, K2, K4, T1, T2, U3 and U4.
    - **Caveat on any per-entry figure.** The entry-to-gene join over-attributes: G1, G2, G3 and G7
      each show 373,026 records because a generic entry applies to nearly every gene, so a per-entry
      BAO distribution built this way is close to the whole database. A real per-entry number needs
      the aggregate step's campaign-to-entry mapping, which respects the function and technology
      labels. The 92.1% figure above is per campaign and does not depend on that join.
    - **Written up as `review/28_context_vs_chembl_bao`**, which carries findings only: no
      `entry_proposals.csv`, so the apply script reports 0 changes by design. It holds the four
      causes, the per-gene breakdown (1,547 rows) and the 20 wrong rows in full. Still open there:
      whether the 3,790 tissue-based and organism-based rows justify a third and fourth `context`
      value, which would also touch `in_v1_scope` at `m2_label.py:709`.

  - **A curated check on detection technology, which the ChEMBL comparison cannot give.**
    `data/public/pubchem/Extras/Aid2CategorizedComment.gz`
    carries curated BAO terms for a small set of AIDs: **280 with a `BAO: assay format`** (7 values)
    and **348 with a `BAO: detection technology`** (15 values, e.g. `fluorescence: fret: tr-fret`,
    `radiometry: scintillation counting: filter assay`). Those 15 map almost one-for-one onto
    `data/readout_labels.csv`. The two checks are complementary and neither substitutes for the
    other: **ChEMBL's `bao` covers assay *format* on 390k campaigns but is silver, inherited
    annotation; these 348 rows cover *detection technology*, which ChEMBL does not annotate at all,
    and are curated.** Running `m2_label.py` over the 348 would put an error bar on the technology
    labels that drive the readout shares, as the 92.1% above does for `context`. This is also the
    replacement for the retired BARD portal — same kind of curated annotation, a third the size,
    but from a live NCBI endpoint.
  - **An organism and cell-line axis.** `Aid2Annotation.gz` is 8,330,032 rows over 1,959,220 AIDs:
    `Assay Organism` on 1,796,281 (4,207 values), `Assay Cell Type` on 683,296 (7,587 values),
    `Assay Tissue` on 219,881, `Assay Test Type` on 110,761 (in vitro / in vivo / ex vivo). Its
    `Assay Format` covers 1,339,008 AIDs but holds only three values and is near-useless for us:
    Organism-based 692,943, Cell-based 647,098, **Biochemical 119**. So it can separate cell-based
    from organism-based work at scale but cannot speak to our 92 cell-free entries at all.
  - `data/public/bao/bao_complete_merged.owl` is the vocabulary itself, from BAO GitHub master:
    7,921 labelled classes, **6 `assay format` and 12 `physical detection method` subclasses at
    depth one**. Watch the version trap — the official site's `bao_complete.owl` is an import shell
    (743 classes, no labels) and its merged file is two minor versions behind, kept here as
    `bao_complete_merged_site_2.7.2.owl` (7,514 classes). Use the master copy.
  - **The ChEMBL bulk dump was dropped on purpose, 2026-12-11.** `data/public/chembl` is empty: the
    5.4 GB SQLite was stopped at 60 MB and the folder cleared by the owner. The REST path stays.
    `scripts/m1_fetch_data.py:447` already records ChEMBL's `bao_label` per assay, and coverage is
    **1,000 of 1,000 records** on a sampled page of EGFR assays (`single protein format` 610,
    `cell-based format` 243, plus `cell-free format` and `cell membrane format`) — so the dump
    would have cost 31 GB to deliver a field we already receive in full. The one thing only the
    dump allows is a query across all ~1.6M assays at once, and no open question needs that: the
    accuracy check in the first bullet runs on PubChem's 348 BAO rows, not on ChEMBL.
    - **Caveat on `bao_label`**: about 14% of that page is annotated at a uselessly generic level
      (`assay format` 78, `protein format` 66), close to the ~10% "unspecified" rate the LLM
      annotation paper reports. Any use of it has to drop the parent terms rather than count them.
    - **Live ChEMBL calls at search time were considered and rejected for any published figure.**
      They are technically possible — the API sends `Access-Control-Allow-Origin: *` and answers in
      ~650 ms, as UniProt does at `docs/index.html:1038`. Three reasons not to. (1) The live UniProt
      call returns stable identity facts (EC, keywords, GO, domains) used to route a search to a
      class; a ChEMBL call would return counts, and counts are what the review workflow signs with
      a `retrieved_on` and a `method_version`. A number that moves between signature and page view
      cannot be signed. (2) `m2_label.py` labels by synonym match **and a MiniLM embedding
      fallback**, and the embedding half cannot run in a browser, so live figures would use a
      weaker method and silently disagree with the published ones. (3) Cost: EGFR alone has 5,966
      assays, which is six pages at about 1 MB and 2.3 s each — roughly 6 MB and 14 s per search,
      on EBI's budget, for every visitor.
- **Two held PubChem bulk files are out of date, found 2026-12-11.** The `checksum.md5` sitting in
  `data/public/pubchem/Extras` was downloaded 2026-11-10 and NCBI has regenerated 6 of the 11 files
  it lists since. Of what we hold, **`bioassays.tsv.gz` (53.7 MB) and `RevokedAids.gz` no longer
  match the server**; `Aid2GeneidAccessionUniProt.gz` and `Aid2Taxid.gz` still do. The current
  manifest is now in place and the old one kept as `checksum.md5.retrieved_2026-11-10`, so the two
  stale files show up as mismatches on purpose. Refreshing them is 55 MB and one command, but it
  would change an input that published figures were computed from, so it is left for the owner to
  call. Note that `download_bulk.py` skips a file whose size matches the server's, which is why the
  stale manifest was silently kept — a same-size, different-content file is invisible to it.
- **`--all` m2b run** to close the `other_gene` undercount. Not requested, never run.
- ~~**Re-run the aggregate step**~~ **done 2026-12-01.** `py scripts\build_database.py
  --aggregate-only --merge --replace-m2` ran with the owner's go-ahead. LK1, OX1 and LY1 had shipped
  since 2026-11-20 showing "no campaign data yet", because the class splits that created them were
  committed without re-running the aggregate. They now carry 425, 1,112 and 287 usage rows: PIK3CA
  89% of 632 campaigns, PTGS2 84% of 641, CA2 98% of 811. Backups in `data/backup/`
  (`usage_stats_20261201_134202.csv`, `condition_stats_20261201_134203.csv`).

  The rest of the table moved as the same class splits imply, and nothing else: 1,858 rows added,
  1,924 removed, and **316 of 111,130 shared rows** changed their numbers. Rows gained by ENZ3, LK1,
  LY1, OX1; rows lost by ENZ1, ENZ3, K1, K3, K6, T4 — the lipid kinases leaving K1/K3/K6 and T4 no
  longer applying to `abc_transporter`. Condition rows 3,717 → 3,726. The build reports 0 warnings,
  so no new readout label needed a row in `data/readout_labels.csv`.
- **Batch 5 is read through (2026-12-02).** 20 targets, the most-used proteins that had no papers:
  130 papers, 794 blocks, all 20 targets read, plus the 9 EGFR blocks the skip fix reopened in
  batch 3. **117 evidence rows and 14 new terms (T082-T095)**; the site now shows 324 papers for
  125 proteins, up from 251 for 89. Written up in `crawl/summaries/pass_06.md`.
  - **Three targets returned nothing because the symbol is an ordinary word**: CA1 (hippocampal
    CA1 region), CA2 (Ca2+ and hippocampal CA2) and KIT (the word "kit"), 61 of KIT's 67 blocks
    being about assay kits. Logged in `crawl/alias_issues.csv`, now 17 open collisions costing 62
    papers. HTR1A yielded nothing for the ordinary reason — behavioural papers. **A precision
    check on the symbol at `pick` time would stop a whole fetch-and-read cycle being spent on
    papers that cannot hold the evidence; this is the batch's main systemic finding.**
  - **14 proteins were found inside papers fetched for a different target** (CHEK2, ADRB1, SOX2,
    NFIB, SRF, HSP90AA1, HDAC10, PYGL, OGA, ITK, NTRK3, ADRA2A, LDHA, F10). NFIB and RB1 have
    evidence but no protein class, so no entry can link to them.
- **The same block id meant different sections in different batches — fixed 2026-12-03.** 38 ids
  over 6 papers were numbered differently between worklists, yet all wrote to the same
  `agent_queue/<PMC>/<An>.json`. `write_to` is now keyed on the section title
  (`paper_crawl.block_key`): the title is the same in both worklists, so the batches agree on the
  file, and a section nobody has written up has no file. Titles are truncated to 53 characters
  upstream, so a key longer than 48 carries a digest of the whole title; an untitled block falls
  back to its block file, which is the old behaviour and the best available for one.
  - **It was costing evidence, not just risking it.** No record was misattributed — each of the 12
    affected records matches exactly one section — but a record occupying another section's file
    marked that section read, and `todo` counted it done. Three blocks were hidden: PARP1's
    "Theoretical Fluorescence Polarization Simulation" and "Intracellular Calcium Measurement"
    (both skipped on reading — a Perrin-equation simulation and a Fluo-4 kit readout with no
    named protein) and **HDAC6's "HDAC6 and HDAC10 BRET assay", a subject block holding a
    NanoBRET intracellular target engagement assay**, now evidence row 621.
  - `record` also used to resolve an id through a dict built over every worklist, so the batch
    loaded last won and a record could be checked against another section's text. It now picks the
    block whose text holds the record's quotes, and rejects a record whose quotes fit none of them.
  - Migration: 626 existing records renamed and the `write_to` column rewritten across all six
    worklists; 599 resolved from the worklists alone, 27 from the record's own `source_section`.
    The merge is unchanged at 331 clean, 0 problems, and `evidence.csv` holds the same rows in a
    different order. Pinned by `tests/test_crawl_write_keying.py`.
- **A skip verdict used to leak between targets — fixed 2026-12-02.** `worklist` gives one shared
  id to a block, and `is_done()` keyed on that id alone, so "the only wet assays are cholinesterase
  and docking, not HDAC1" (batch 3) silently marked the same block read for ACHE in batch 5, where
  the cholinesterase assay *is* the evidence. `crawl/skipped.csv` gained a `gene` column, backfilled
  from the worklists by skip date (2,832 of 2,939 recovered; the other 107 stay global, so no
  verdict was lost), and `skip` gained `--gene`. This reopened 60 batch-5 blocks **and 9 EGFR blocks
  in batch 3, a batch recorded as finished** — so earlier batches may have lost evidence the same
  way and are worth a second pass. Pinned by `tests/test_crawl_skip_scope.py`.
- **Batches 0-4 swept for what the leak hid — done 2026-12-03.** Nothing was left behind by the
  fix itself: no block in batches 0-4 is open on a verdict recorded against another gene. What
  remained was the 107 rows the backfill could not attribute, which still resolved every gene. They
  were hiding **100 (block, gene) judgements over 39 blocks, all in batch 3**, and the hiding
  verdict was the same canned line every time — "supporting method, ADME/safety counter-screen or
  downstream cell biology". True for a kinase target, wrong when the target *is* the CYP.
  - **41 of the 100 were wrong: 14 blocks held evidence, now 25 records and 25 evidence rows**
    (621 → 646) over ten proteins. CYP inhibition and IC50-shift TDI in liver microsomes for
    CYP1A2/2C9/2C19/2D6; Vivid and P450-Glo activity for CYP1A2/2C9/2C19/2D6; CYP protein-level
    induction by western blot for CYP1A2/2C9; TaqMan mRNA induction for CYP2C9/3A4; recombinant
    CYP3A4 with midazolam; and FLT3/MAPK14 PROTAC work — KINOMEscan, immunoblot and degradation
    proteomics — in a paper whose only record was a NanoBRET panel.
  - **Three proteins gained their first papers**: CYP2A6 and CYP2B6 (coumarin and bupropion as
    probes in a paper fetched for four other CYPs) and FABP1 (a DAUDA displacement assay in a
    paper fetched for CYP2C9). The site now shows 324 papers for **128** proteins.
  - The other 59 judgements were right: bioanalytical and statistics sections, viability and
    cytotoxicity counter-screens, compound stability, chemistry methods and docking. Each now
    carries a per-gene verdict naming what it is, in place of the blank-gene row, so those rows no
    longer reach targets nobody judged them against. **48 blank-gene rows are still global**, all
    on blocks that now carry a record; they are moot for the genes read so far but would still
    mark those blocks done for a future target.
  - Two new terms catalogued, T096 (LC-MS/MS of probe metabolites with recombinant CYPs) and T097
    (DAUDA fluorescent fatty-acid probe displacement with spectral deconvolution).
  - ~~A record still marks its block done for every gene~~ **fixed 2026-12-03, see below.**
- **A record marked its block done for every gene — fixed 2026-12-03.** `is_done()` counted a
  block read when its record file existed, whatever target that record was about. PMC10489644's
  inhibition panel carries records for CYP1A2, CYP2C9, CYP2C19 and CYP2D6; a batch picking CYP2B6
  or CYP2C8 — both in the same panel — would have found the block closed although nobody had
  judged it for them, and `todo` would have counted it read. The same leak the `gene` column closed
  for skip verdicts, one table over: `skip` recorded which target it judged, `record` did not.
  - **`crawl/read.csv`** now holds one row per (block, target) written up, keyed on the pmcid and
    the section key rather than on the block id, since an id means different sections in different
    batches. `record` writes the rows for the targets of the batch in hand, which is what `skip`
    does, and takes `--gene` to narrow to one.
  - Backfilled from the 652 records on disk: 627 blocks were queued in one batch, so their targets
    are exact. 19 were queued in two, where which batch the record was written in is not
    recoverable — the record's own target does not name it, because a block is often recorded for a
    protein other than the one it was fetched for — so those take the union, the reach they already
    had. 6 blocks are in no worklist and keep file-existence behaviour. **Nothing was marked
    unread: `todo` stayed at 0.**
  - The last **48 blank-gene skip rows** were narrowed the same way, from the targets their block
    was queued under. **No verdict in either table now resolves a target nobody judged it against.**
  - Pinned by `tests/test_crawl_read_scope.py`. The old assertion in `test_crawl_skip_scope.py`
    that a record resolves any gene now covers only a record with no read row.
- **Split three over-broad technology terms** — the clearest finding of pass 6. "Enzyme fragment
  complementation" now covers PathHunter beta-galactosidase, split TEV, NanoBiT and HiBiT/LgBiT;
  "BRET / NanoBRET" covers plain donor-acceptor pairs, TRUPATH, enhanced bystander BRET
  (rGFP-FYVE) and a conformational nanobody sensor; "Fluorogenic / FRET substrate" covers direct
  AMC substrates, PhosphoSens and Z'-LYTE's coupled protease. A scientist choosing between these
  needs the distinction and the app cannot show it.
- **Further crawl batches**: still recommended against. A 20-protein sample
  showed the marginal yield of batch 4 was +0 entry proposals, +1 new entry, +5 term proposals
  against the 0-3 baseline. Fix the systemic issues (2.1, 2.6) before harvesting more.
- ~~**`crawl/worklists/*.log`** could be gitignored~~ **done 2026-12-03.** `*.before_*` and
  `crawl/worklists/*.log` added to `.gitignore`, and the two files that had already been committed
  (`crawl/skipped.csv.before_gene_column`, `crawl/worklists/batch_05_fetch.log`) untracked with
  `rm --cached` in `5ae1933`. Both still on disk.

### 5.1 Written and verified, waiting on the next m2 relabel — two `context` fixes

> Both fixes are committed in `e04a919`. A third change, the `not_cell_evidence` mechanism, landed
> the same day and waits on the same relabel — it is **5.2**, and it moves a further 972 campaigns.
> The figures in this section are fixes A and B alone.

**Both fixes are in `scripts/m2_label.py` in the working tree as of 2026-12-11, and
`RULES_VERSION` is bumped `rules3` → `rules4`.** Nothing has changed on the site and nothing needs
rebuilding: `tools/build_db.py` does not import `m2_label`, `data/` is untouched, and the labels in
`build_cache/m2_data` are the old ones until somebody relabels. The bump is in the label cache key,
so **the next relabel picks both fixes up automatically** — which is exactly what the owner asked
for on fix A, and fix B was written on their instruction the same day.

Suite after the change: **316 tests and 693 subtests pass**, unchanged.

#### Measured effect of the two together

Isolated properly, by deciding `context` under `rules3` and `rules4` from the same text, both
including the cell-based-only term override at lines 697-699:

| | |
|---|---|
| cell-based → cell-free | **6,303 rows** |
| cell-free → cell-based | 29 rows |
| agreement with ChEMBL's BAO format | **92.09% → 93.19%**, 4,296 more rows agreeing |

Both test sets are clean: all **20** fix-A rows flip to cell-based, **5,131 of 5,551** lysate rows
flip to cell-free (the other 420 are held back by a `LIVE_READOUT` match, which is the guard working
as intended), and **0 of 2,035** non-lysate cause-P1 rows and **0 of 3,984** cause-T rows move.

`in_v1_scope` is set from `context` at line 709, so those 6,303 campaigns change scope as well as
description. They sit mostly in the kinase entries (K1, K3, K6) and the generic G entries, so expect
visible movement in the cell-free / cell-based shares there when the relabel runs. **That is the
point of the fix, but it is the thing to look at in the before-and-after.**

#### Fix B — `CELLISH` read "cell lysate" as a cell assay

`CELLISH` matches the bare word `cells?`, so a lysate assay read as cell-based. The new `LYSATE`
regex is tested *ahead of* `CELLISH`, mirroring the `MEMBRANE` branch: a lysate, kinobeads, MIB, a
homogenate, a cell extract, a cytosolic fraction, microsomes or vesicles with no `LIVE_READOUT`
present is cell-free. ChEMBL classes 4,847 of these `subcellular format`, BAO's class for exactly
that, so here ChEMBL was right and we were wrong. It hid in kinase chemoproteomics — RPS6KA3,
RPS6KA1, MARK2, PLK1, CDK2, JAK1, MAPK14, MARK3, STK24, STK10.

**Two words were deliberately left out of `LYSATE`, after measuring them.** `proteomics`, because it
also describes proteomics run on treated cells. And `pulldown` / `affinity capture`, because a
pulldown is a *detection* step rather than a preparation and usually follows dosing live cells: it
produced **751 flips of which 728 contradicted** a ChEMBL `cell-based format`, for example *"Binding
affinity to AAK1 in human NCI-H23 cells at 1 uM by mass spectrometry based pull down assay"*. Keep
that list to words naming the preparation the assay runs in.

**Known limitation, not fixed.** 893 of the flips still contradict a ChEMBL `cell-based format`.
Most of those are ChEMBL mislabelling a subcellular fraction and our new answer is the better one —
microsomes (213), vesicles (24), homogenates (21) and cytosolic fractions (54) are textbook
cell-free, as in *"Inhibition of AlkCDase in microsomes of human HeLa cells"*. But a minority is
genuinely ours now: **where the compound was dosed on living cells and the lysate is only the
readout**, ChEMBL is right and we are wrong — *"Inhibition of kinobead binding to ABL in human K562
cells incubated for 30 mins"* (22 rows) and *"Inhibition of BSEP in human hepatocytes … in cell
lysates"* (part of the 559 lysate contradictions). Catching dose-on-cells-then-lyse needs more than
a word list, and chasing it with another regex would risk the 5,131 rows the fix gets right. Left as
a documented limit.

#### The 104 term over-reaches — measured 2026-12-11, and **narrowing turned out to be the wrong tool**

The cell-based-only terms sometimes fire on a biochemical assay of the same target, which flips it to
cell-based. `rule_match` returns the matched substring, so the culprits are known exactly:
`caspase` 27, `h3k9`/`h3k27me3`/`h3k4me` 21, `2 hydroxyglutarate` 13, `protac` 8, `herg`/`nav1`/
`sodium channel` 12, `flipr` 6, `perk`/`p erk`/`pathway` 6, `immunofluorescence` 3, the rest single
figures. The pattern is clear — **bare target, gene, histone-mark and compound-class names inside a
term that asserts cells**.

**Six of the 104 are not our errors at all.** The `cAMP signaling` (4) and `Inositol phosphate
accumulation` (2) rows are genuine cell assays whose text merely says "FRET" (*"Agonist activity at
GFP-fused human CB1 receptor assessed as increase in cAMP accumulation … by FRET assay"*); my
biochemical-looking heuristic caught them, and ChEMBL is the one that is wrong there.

**Every narrowing instrument was measured and all of them cost more than they fix:**

| Instrument | Result |
|---|---|
| Delete the offending synonym | `Transporter activity` loses **2,502 of 2,748** rows (91%), `Cellular histone modification` **327 of 338** (97%), `High-content imaging` **656 of 750** (88%), `Apoptosis` **1,120 of 1,474** (76%) — and the losers are genuine cell assays |
| Delete just the worst single synonyms | `herg` costs **138** real cellular rows to fix 8; `protac` costs 53 to fix 8; `perk` costs 56 to fix 4 |
| Replace a bare name with cellular phrasings | `Apoptosis` 1,474 → **511** matches with 206 genuine cellular losses; `Cellular histone modification` 338 → 225 with 131. The bare target name carries most of the term's real coverage |
| Set `applies_to` to `any` | throws away the 97% of the override that is right (3,880 of 3,984 flips) to fix 104 |

`perk` deserves a note of its own: it **cannot** be fixed, because `norm()` turns both "pERK"
(phospho-ERK, which we want) and "PERK" (the kinase EIF2AK3, which we do not) into the same string.
It is an alias collision of the kind 2.4 tracks, not a synonym problem.

**What was actually changed, because it is free and correct:** three rows of
`scripts/term_table.csv`, dropping four synonyms that contradict their own term's
`applies_to = cell-based`.
- `Transporter activity`: **`transporter atpase`** and **`vesicular transport`** — a membrane ATPase
  assay and a vesicle transport assay are both cell-free. 3 campaigns lose the label, none cellular.
- `Cellular protein degradation`: **`molecular glue`** — a compound class, not a readout. 0 lost.
- `Cellular histone modification`: **`histone mark`** — never matched alone. 0 lost.

**That fixed none of the 104.** It removed four contradictions and the latent risk they carry, and
nothing more. Narrowing failed because `applies_to` is all-or-nothing per term, so the only
instruments available were blunt ones. **The per-synonym flag was then built — see 5.2.**

#### Fix A — `LIVE_READOUT` was missing four words

**The defect.** `LIVE_READOUT` in `scripts/m2_label.py:319` is the guard that stops `MEMBRANE`
(line 312) from calling an ordinary cell assay cell-free when the description says "cell membrane" —
the comment at line 318 says exactly that. It lists `uptake`, `efflux` and `internalization` but not
**trafficking, translocation, localization or accumulation**, so 20 campaigns whose membrane is a
destination inside a living cell are published as cell-free. All 20 contradict standing rule 2 of
2026-11-11, *a binding format that needs cells is a cell-based assay*.

**The change, now written.** `traffick|translocat|localiz|localis|accumulat|recruitment` added to the
`LIVE_READOUT` alternation, and `RULES_VERSION` bumped with a dated comment, since
`build_database.py` and `bindingdb_label.py` put it in the label cache key.

**It passed the verification.** `localiz` and `accumulat` are broad enough to have been the risk
here, so the measurement was the point: all **20** rows in
`review/28_context_vs_chembl_bao/wrong_rows.csv` flip to cell-based, and of the cause-B rows that
were already right — the radioligand displacements from CHO, HeLa, HEK, THP-1 and Sf9 membranes —
none moved. Across the whole corpus fix A moves **29** rows cell-free → cell-based: the 20 plus 9
more `cell membrane format` rows of the same kind.

**Expected effect on the site: none visible.** 20 of 454,860 campaigns, spread over 15 entries (G1,
G2, G3, G5, G7, GPCR1–GPCR4, GPCR6, GPCR8, GPCR9, K1, K3, K6) whose campaign totals run 46,888
(GPCR4) to 471,409 (G1–G3, G7). This is correctness hygiene, not a figure change — which is why it
waits for a pass someone is running anyway.

### 5.2 The `not_cell_evidence` mechanism — built and verified 2026-12-11, waiting on the same relabel

**What it is.** A new column in `scripts/term_table.csv` on which a cell-based-only term names the
synonyms that are **not, by themselves, evidence that cells were used**. Those synonyms still match
and still earn the term when the assay is cell-based for some other reason; they no longer flip a
cell-free assay to cell-based on their own. Everything else is unchanged: a blank column — the
default, and 25 of the 29 cell-based-only terms — reuses the term's own matcher object, so the old
behaviour is not merely preserved but is literally the same code path.

Where it lives:
- `scripts/m2_label.py` — `TERM_COLUMNS` gains `not_cell_evidence`; `Term` builds a second matcher
  from the synonyms that remain and exposes `Term.cell_evidence(text)`; `load_terms` warns about a
  misspelled entry, a column on an `any` term, a term that lists all its synonyms, and a term that
  both lists synonyms and suppresses others; `label_records` asks `cell_evidence` instead of "did
  anything match", and then **drops a cell-based-only hit from a record that is still cell-free** —
  without that, the record would keep a label reading "(cellular)" while its context says otherwise.
- `tools/apply_review.py` — `check_term` refuses a value naming a synonym the row does not have, a
  value on a term that is not cell-based-only, and a value listing every synonym. A relabel takes
  half an hour, so a warning buried in its log is a warning nobody reads; the decision point is the
  place to catch it.
- `tools/papers_to_review.py`, `scripts/build_database.py` — carry the column through; a new term
  gets a blank one.
- `RULES_VERSION` → **`rules5`**, so the same relabel that picks up fixes A and B picks this up.

**What went into the column, each entry measured over all 454,852 cached campaigns.** The unit is a
campaign whose *only* reason to be called cell-based is that synonym:

| Term | `not_cell_evidence` | Agrees with ChEMBL after | Contradicts | Reading of the contradictions |
|---|---|---|---|---|
| `Apoptosis / DNA damage (cellular)` | `caspase` | 612 | 21 | 4 are CASP1 in *E. coli* with an AMC substrate, 1 a THP-1 lysate — ChEMBL wrong; **3 are real** (MDA-MB-231 dosed 14/24/48 h, then lysed) |
| `Cellular histone modification` | `h3k9` `h3k27me3` `h3k4me` `h3k27ac` | 71 | 18 | 17 are HDAC/KDM assays on recombinant protein with a biotinylated mark peptide — ChEMBL wrong; **1 is real** (*"effect on H3K9 level by cell based assay"*) |
| `Cellular protein degradation` | `protac` | 12 | 0 | — |
| `Cellular signaling` | `perk` | 32 | 5 | 1 is a membrane prep; **4 are real** (pERK immunostaining in HeLa, DUSP1/DUSP6) |

`protac` is the cleanest case in the set: 8 of its 12 rows are one biochemical *"TR-FRET Assay for
ERBB Kinases"* that merely happened to test PROTACs. The word names the compound, not the system.

`perk` is the collision 2.4 tracks, and the flag is what makes it addressable: `norm()` turns both
"pERK" and "PERK" (EIF2AK3) into one string, so that string cannot be allowed to mean cells. Deleting
it cost 56 cellular rows; flagging it costs 4, because the loss is now confined to rows that are
cell-free by every other signal. **`p erk` stays strong** — the hyphen is unambiguous.

**Whole-corpus verification, old and new code run from identical inputs.** 972 campaigns move
cell-based → cell-free. **727 agree with ChEMBL's BAO assay format, 219 ChEMBL does not rate, and 26
contradict it.** All 26 were read: 16 are ChEMBL mislabelling a recombinant preparation as
`cell-based format`, 6 are cell lysates (already cell-free under rules4), and **4 are genuine
losses** — the three MDA-MB-231 caspase-3 rows and the one G9a cell-based assay above. Agreement goes
**93.19% → 93.37%**, `+701` rows, on 389,870 comparable campaigns.

Two notes on that verification, because both tripped me up:
- The reconstruction must join `cell_type` back from `build_cache/m1_data`. `<GENE>_labeled.csv` does
  not carry it but `context_of` uses it, and **29,076 rows depend on it** — without the join the
  baseline reads 88.26% instead of 93.19%, which is the figure fix B's verification predicted.
- Fidelity against the stored context is 97.92%, and the 2.08% gap is accounted for: ~6,300 rows are
  fixes A and B (the cache was labelled under rules3), the rest the 1,500-character title clip.

**What was rejected, and why — every one of these was measured, not guessed.**

| Candidate | Measured | Why it stays strong |
|---|---|---|
| `herg` `nav1` `sodium channel` `potassium channel` `calcium channel` `ion channel` `kv11` | 1,154 flips; `herg` 115 agree / 85 contradict, `nav1` 247/127, `kv11` 3/10, `sodium channel` 2/8 | **A channel current cannot be measured without a membrane**, so a bare channel name *is* system evidence. ChEMBL's `single protein format` on *"Inhibition of CaV1.2 ion channel by voltage clamp"* is the error, not ours |
| `flipr` | 958 flips, 174 agree / **591 contradict** | FLIPR is a cell plate reader |
| `immunofluorescence` | 73 flips, 14 / **52** | — |
| `2 hydroxyglutarate` `2 hg production` `2 hg levels` | 61 flips, 22 / 29 | The contradictions are real IDH1 cell assays (U87, HT1080) that `EXPRESSION` stripped. This is the 5,603-row `EXPRESSION` defect wearing a synonym costume; flagging would deepen it |
| `pathway` | 159 flips, 32 / 28 | Its real problem is matching *"off-pathway"*, *"alternative pathway"* and *"Gq coupled PLC pathway"* — a bad synonym, not a weak one, and the flag does not address that |
| `p erk` | 2 flips, 2 / 0 | Free, but keeping the hyphenated form strong is the point of flagging `perk` |

**Tests.** Seven cases in `tests/test_pipeline.py::TestNotCellEvidence` against the real term table
(a flagged synonym alone does not make an assay cellular and does not earn the label; the label still
lands when something else says cells; an unflagged synonym still carries the override; `perk` and
`p erk` are told apart; a blank column is the identical code path; a misspelling is reported) and four
in `tests/test_apply_review_terms.py::NotCellEvidenceCheckTest` for the validator. Suite: **327
passed, 693 subtests**.

**What is still not fixed by the flag.** The `norm()` collision itself, and the `EXPRESSION`
over-stripping that makes *"expressed in HEK293 cells … by voltage clamp"* look cell-free in the
first place. The flag only stops a synonym from *covering up* that bug. **The bug itself is fixed in
5.3.**

### 5.3 `EXPRESSION` over-stripping — fixed and verified 2026-12-11, same relabel

**The diagnosis changed twice under measurement, and both corrections matter more than the fix.**

I assumed the defect was the `[^;,.()]{0,70}?` filler reaching past the host name into the next
clause. Measured: it does that in **81 of 22,907 matches (0.4%)**. The regex does what it was
written to do.

The real defect was that the strip is **unconditional**. `context_of` removed every
*"expressed in … cells"* phrase before asking `CELLISH` whether the text mentions cells, which reads
*"expressed in HEK293 cells"* exactly like *"expressed in Sf9 cells"*. **22,755 campaigns read
cell-free only because of that strip, and ChEMBL calls 20,515 of them `cell-based format`.** Split by
expression host, the two cases separate cleanly:

| Host in the phrase | Rows | Who is right |
|---|---|---|
| Production host — Sf9, insect, *E. coli*, BL21 | 11,879 | **We are.** *"GST-tagged recombinant human AAK1 … expressed in insect cells"* is biochemical; ChEMBL's `cell-based format` is the error. These must not move |
| Mammalian line — CHO 3,145, HEK293 ≈2,100, HeLa, COS7, MDCK | 10,876 | **ChEMBL is**, on 9,548 of them. *"p-glycoprotein expressed in human MCF-7/DX1 cells assessed as accumulation of calcein-AM by FACS"* is a cell assay by any reading |

**The second correction: the bug was mostly masked.** Of those 10,876, the cell-based-only term
override was already rescuing about 8,700 — calcium, cAMP, arrestin, transporter and FLIPR terms
firing on the same rows. So the *incremental* effect of fixing `EXPRESSION` is **1,747 campaigns**,
not the 9,500 the raw count suggests. This is the masking 5.2 describes, measured from the other
side.

**The fix: `strip_provenance()`.** A phrase naming a production host is always removed. A phrase
naming a mammalian line is kept, unless the text names a preparation the cells were taken apart to
make (`FROM_CELLS`), or describes an assay on isolated protein with no live-cell readout
(`CELL_FREE_ASSAY` and not `LIVE_READOUT`). `RULES_VERSION` → **`rules6`**.

**Four candidate guards were measured and three of them were wrong — ChEMBL could not have told me.**

| Candidate | Measured | Verdict |
|---|---|---|
| A text-level preparation hatch using `\bmembranes?\b` | blocked 47 moves, prevented **0** contradictions | Wrong. It matches "membrane potential", a cell assay — the exact trap the `MEMBRANE` comment at line 376 documents. I wrote a fresh regex instead of reusing the module's |
| `MEMBRANE`/`LYSATE` as the hatch | blocked 17 moves, prevented **0** contradictions | Dead weight: both already return cell-free earlier, so the rows reaching the strip with them matching have a `LIVE_READOUT` word and are real |
| Adding the yeasts to the production hosts | 142 rows | Wrong. They are GPCR reporter assays in **living** yeast, which ChEMBL rightly calls cell-based |
| Testing for the host anywhere in the text, not inside the phrase | lost 21 correct moves to prevent 5 | Worse than the targeted alternative |
| `recombinant` / `purified` in the biochemical guard | held back **609** moves, of which 609 were correct | Wrong. *"Displacement of [3H]-DAMGO from human recombinant MOR expressed in stable HEK cells"* is a whole-cell binding assay. `purified` kept, `recombinant` dropped |

**The guard that mattered, and why agreement could not find it.** With only the host test, 2,226
campaigns move — and reading a stratified sample showed **about 450 of them are biochemical assays on
protein that merely came from mammalian cells** (uPA with Z-GGR-AMC, CYP1A1 with ethoxyresorufin,
HDAC1 with Ac-KGLGK(Ac)-MCA, CA2 with p-nitrophenyl acetate, His6-tagged BRD4 bromodomain).
**ChEMBL calls every one of those `cell-based format` too, so the agreement metric scores the error
as a success.** Adding `CELL_FREE_ASSAY` holds back **453** rows — within a few of the reading
estimate. Of 18 held back at random, 16 read biochemical; of 18 still moving, 17 read cellular.

**Verified, installed code against the rule it replaced, from identical inputs:**

| | |
|---|---|
| cell-free → cell-based | **1,747** campaigns |
| of those, ChEMBL agrees | **1,679** |
| ChEMBL does not rate | 64 |
| ChEMBL contradicts | **4** — and all 4 are ChEMBL's own errors (CXCR3 chemotaxis in PBMC ×2, PI3K in basophils ×2) |
| agreement | **93.37% → 93.80%**, +1,675 rows |

Residual error, by reading rather than by ChEMBL: roughly **100** of the 1,747 are still wrong (a
Cathepsin D *"In Vitro Enzymatic"* FRET assay naming its substrate too late in the text), and about
**50** of the 453 held back should have moved (an Rluc-tagged DOR assay, a PPARγ yeast two-hybrid).
Against 2,200 campaigns wrong before.

**This moves campaigns OUT of `in_v1_scope`**, unlike fixes A and B. Concentrated in the GPCR,
transporter and ion-channel genes: CHRM2 52, ABCG2 40, OPRK1 35, HTR2B 30, SLC6A3 28, HTR2A 25,
HTR7 25, SLC6A12 25, DRD2 24, TAS2R46 24, HRH2 23, HRH3 23, KCNK2 21, OPRM1 21.

#### Found while fixing it — `CELLISH` read "cell-free" as evidence of cells

`CELLISH` matches the bare word `cells?`, and **"cell-free" contains it**. So **356 campaigns whose
own text states the answer — *"Inhibition of Abl kinase by cell free assay"*, *"in an in vitro
cell-free enzyme assay"*, *"by cell-free radioactive assay"* with peptide and [γ32]ATP — were being
labeled cell-based, 329 of them.** The description says plainly that there are no cells in the assay
and the rule inverted it.

Fixed with a lookahead, `\bcells?\b(?![\s-]*free)`. Measured alone: **275 campaigns move cell-based →
cell-free, 197 agreeing with ChEMBL, 78 it does not rate, and 0 contradicting it.** It is the only
change in this whole sequence with no contradictions at all.

This was not part of the brief and is a separate one-line change, so it is listed separately and can
be dropped on its own. It is worth keeping for a second reason: without it the `EXPRESSION` fix was
resting on an accident. Five ALOX5 rows reading *"expressed in Escherichia coli … by cell free
assay"* come out cell-free today **only because** the 70-character over-reach happens to swallow the
words "by cell".

**Both together:** 2,022 campaigns move (1,747 one way, 275 the other), **1,876 agree, 142 unrated, 4
contradict**, agreement **93.37% → 93.85%** (+1,872), and `in_v1_scope` goes 335,684 → 334,212
cell-free.

**Bounding the filler was measured and rejected.** Tempering it so a match cannot cross a clause word
moved 6 rows *before* the `CELLISH` fix, and **5 of the 6 were harmful** — the ALOX5 *"by cell free
assay"* rows. After the `CELLISH` fix it moves exactly **1** row (an EHMT2 description that
contradicts itself: recombinant G9a from *E. coli*, *"by cell based assay"*). One row does not justify
a tempered-quantifier regex in the pattern everything else depends on, so the 0.4% reach class is
left as a documented limit.

**Tests.** Seven cases in `tests/test_pipeline.py::TestStripProvenance` — a production host is still
provenance, a mammalian line is the assay system, an assay on isolated protein stays cell-free, a
preparation made from cells stays cell-free, yeast is not a production host, a live-cell readout
beats the biochemical wording, and a text that says "cell-free" is taken at its word. Suite: **334
passed, 693 subtests**.

### 5.4 A source database's blurb was read as the assay — found by the relabel, 2026-12-14

The relabel in 5.1–5.3 moved **3,125** campaigns cell-free → cell-based, where the measurements had
predicted 1,776. The extra ~1,350 were all rows ChEMBL does not rate, which is why no measurement
scored against `bao_label` could ever have caught them. Reading them found a regression introduced by
5.3.

**Every IUPHAR / Guide to PHARMACOLOGY record repeats the same sentence:** *"Where possible the data
described are at transfected receptors expressed in cell lines and the ligands described are those
that are potent, selective, endogenous, or those used as prescription medications."* followed by a
paragraph about the database. That is the database's editorial policy, not a statement about the
assay. The records themselves are aggregate literature affinity data — *"This assay details affinity
data for ligands at human ABCA1 … as described in the published literature"* — with no assay
description at all.

Before 5.3 the phrase was harmless, because `EXPRESSION` stripped every *"expressed in … cells"*. After
5.3 a phrase is only stripped when it names a production host, and *"cell lines"* names none, so the
blurb read as the assay system. **All 1,348 records carrying it were labeled cell-based, thrombin,
pepsinogen and fatty acid binding protein among them.** In **1,333 of the 1,348 it is the only mention
of cells in the whole record.**

**Fix:** `CATALOGUE_BLURB` in `m2_label.py`, applied in `build_records` where the PubChem text is
assembled, so the blurb reaches no consumer. Measured over all **173,199** cached PubChem rows: two
wordings (1,330 with the GtoPdb paragraph, 18 with the older IUPHAR-DB one), **exactly the 1,348**;
**1,332 go back to cell-free** and the 16 with their own cell wording stay cell-based. **No
function or technology label changes** — the blurb matches no term in the table, so the context
decision was the only thing it touched.

The strip is also applied in `raw_pubchem_text`, which appends a saved PubChem description to a ChEMBL
one-liner. **1,417 of the 8,425 saved description files are IUPHAR records, but no ChEMBL row in the
cache points at one** (1,375 rows have `src_id` 7, 1,153 of them a numeric AID, and none of those AIDs
carries the blurb), so that second strip has no measured effect today and is there to stop the same
defect arriving through the other door.

**The general lesson, worth keeping:** a source database's standing text is not evidence about an
assay, and agreement with ChEMBL cannot find this class of error, because the affected rows are the
ones ChEMBL does not rate at all. `RULES_VERSION` → `rules7`.

**Tests.** Five cases in `tests/test_pipeline.py::TestCatalogueBlurb` — the blurb goes and the assay
text stays, the older IUPHAR-DB wording goes too, a catalogue record is cell-free, a record with its
own cell wording still reads cell-based, and text without the blurb is untouched. Suite: **339 passed,
693 subtests**.

#### Measured but deliberately NOT written — the extraction verbs

`EXPRESSION` matches six verbs. *"expressed in"* and *"produced in"* say where the protein was **made**,
which is what 5.3 is about. *"purified / isolated / extracted / obtained / derived FROM &lt;line&gt; cells"*
says the protein was taken **out** of the cells, so the assay is on a preparation and is cell-free
whatever the host — *"26S proteasome derived from human MDA-MB-231 cells"*, *"MMP2 isolated from human
HT1080 fibrosarcoma cells"*, *"DPP IV obtained from human colonic carcinoma cells"*, *"squalene
synthase derived from human hepatoma cells (HepG2)"* are all labeled cell-based today.

Measured 2026-12-14 over all 451,571 records, with the text reconstructed by `build_records`:
splitting the verbs moves **26 rows** cell-based → cell-free (31 without a live-cell guard). 4 agree
with ChEMBL, 22 it does not rate, **0 contradict**. Reading them: about 24 are right, and **2 are
wrong** — the PIK3CD/PIK3CG *"in basophil derived from B-cell malignant patient"* rows, where
`EXPRESSION` is matching the word "cell" inside **"B-cell"** and the assay really is in basophils.

**Not applied: 26 rows in 451,571 is 0.006%, and it would cost another full relabel.** It is written up
here so it can ride along the next time `RULES_VERSION` moves for a reason that earns its own relabel.
The "B-cell" match is worth remembering separately — it is the same class of accident as `CELLISH`
matching inside "cell-free".

---

## 6. Done recently, for context

Not yet committed (2026-12-11):

- **`EXPRESSION` no longer reads a mammalian cell line as provenance (5.3).** `strip_provenance()`
  removes an *"expressed in … cells"* phrase only when it names a protein-production host, when the
  text names a preparation the cells were taken apart to make, or when it describes an assay on
  isolated protein with no live-cell readout. **1,747 campaigns move cell-free → cell-based; 1,679
  agree with ChEMBL, 64 it does not rate, 4 contradict it and all 4 are ChEMBL's own errors.** The
  diagnosis changed twice under measurement: the 70-character reach is only 0.4% of matches, and the
  term override was already masking about 8,700 of the 10,876 affected rows. Three of my four
  candidate guards measured harmful, including one that repeated the "membrane potential" trap the
  code already documents. The guard that mattered — a named substrate or a tagged construct — is one
  **agreement with ChEMBL could not have found**, because ChEMBL labels those biochemical rows
  cell-based too; it took reading a stratified sample. `RULES_VERSION` `rules5` → `rules6`.
  **This moves campaigns OUT of `in_v1_scope`**, concentrated in the GPCR, transporter and
  ion-channel genes (CHRM2 52, ABCG2 40, OPRK1 35, HTR2B 30, SLC6A3 28).
- **`CELLISH` no longer reads "cell-free" as evidence of cells (5.3).** The bare word `cells?`
  matches inside "cell-free", so **329 campaigns whose own description says *"by cell free assay"* or
  *"in an in vitro cell-free enzyme assay"* were labeled cell-based.** One lookahead,
  `\bcells?\b(?![\s-]*free)`. **275 campaigns move cell-based → cell-free: 197 agree with ChEMBL, 78
  it does not rate, 0 contradict.** Found while fixing the above, not part of the brief, and listed
  separately so it can be dropped on its own — though without it the `EXPRESSION` fix rests on an
  accident. 334 tests and 693 subtests pass.
- **A per-synonym flag for the context override — the `not_cell_evidence` column (5.2).** A
  cell-based-only term can now name the synonyms that are not, by themselves, evidence of cells;
  they still match and still earn the term when something else says cells, but they no longer flip a
  cell-free assay on their own, and a hit that survives on nothing else is dropped rather than left
  as a "(cellular)" label on a cell-free record. Four terms carry a value, each one measured:
  `caspase`, the four bare histone marks, `protac`, `perk`. **972 campaigns move cell-based →
  cell-free: 727 agree with ChEMBL, 219 it does not rate, 26 contradict it — and all 26 were read,
  of which 4 are genuine losses.** Agreement 93.19% → 93.37%. Seven candidates were measured and
  **rejected**, the ion-channel names and `flipr` among them, because a channel current needs a
  membrane and FLIPR is a cell reader. Validated in `tools/apply_review.py` rather than only warned
  about at relabel time. `RULES_VERSION` `rules4` → `rules5`. 327 tests and 693 subtests pass.
  Files: `scripts/m2_label.py`, `scripts/term_table.csv`, `scripts/build_database.py`,
  `tools/apply_review.py`, `tools/papers_to_review.py`, `tests/test_pipeline.py`,
  `tests/test_apply_review_terms.py`. **Nothing on the site changed and nothing needed rebuilding**,
  for the same reason as the two fixes below.

Committed in `e04a919` and `d357aa8` (2026-12-11):

- **Two `context` labelling fixes written into `scripts/m2_label.py`, `RULES_VERSION` `rules3` →
  `rules4` (5.1).** `LYSATE` added and tested ahead of `CELLISH`, so lysates, kinobeads,
  homogenates, cell extracts, microsomes and vesicles are cell-free; `LIVE_READOUT` extended with
  trafficking / translocation / localization / accumulation / recruitment. Measured like for like:
  **6,303 rows move cell-based → cell-free and 29 the other way, and agreement with ChEMBL's BAO
  assay format rises 92.09% → 93.19%** (4,296 more rows agreeing). Both test sets clean — 20 of 20
  fix-A rows flip, 5,131 of 5,551 lysate rows flip, 0 of 2,035 non-lysate cause-P1 rows and 0 of
  3,984 cause-T rows move. `pulldown` and `proteomics` were measured and deliberately left out.
  **Nothing on the site changed and nothing needed rebuilding**: `tools/build_db.py` does not import
  `m2_label`, `data/` is untouched, and the cached labels stay as they are until a relabel runs,
  which the `RULES_VERSION` bump then makes automatic. 316 tests and 693 subtests pass.
- **Four synonyms dropped from three cell-based-only terms in `scripts/term_table.csv` (5.1).**
  `transporter atpase` and `vesicular transport` from `Transporter activity`, `molecular glue` from
  `Cellular protein degradation`, `histone mark` from `Cellular histone modification` — all four
  name cell-free preparations or compound classes, so they contradicted their own term's
  `applies_to = cell-based`. Cost measured first: **3 campaigns lose a label, none of them
  cellular.** A three-line diff; the `.before_narrow_20261211` backup is gitignored by `*.before_*`.
  **This deliberately does not fix the 104 term over-reaches** — 5.1 records the four instruments
  measured and why each costs more than it fixes.

Committed in `db38b6c`, `c8727e4` and `dd4b91c` (2026-12-11):

- **85 of 128 entries are signed off — two thirds (2.3).** Six more blocks on 2026-12-11:
  solute_carrier (T4, which completes the pair T5 already started), epigenetic_writer (E1, E5, E6,
  E13) and epigenetic_deacetylase (E3, E7, E8) — 8 entries, 24 changes — then lipid_kinase (LK1),
  lyase (LY1) and phosphodiesterase (PDE1, PDE2, PDE3) — 5 entries, 15 changes. 0 conflicts in both.
  `SIGNOFF.md` now reads track A 0, track B 43 in 15 classes. Reading the second set produced chunk
  27 (three small field fixes) and a measurement of the counterscreen label split, both under 2.3. **The class count fell 21 → 18 on eight entries**
  because E5 is filed under seven classes and E6 under four: the sheet keys an entry to its first
  class, so signing them discounted the demethylase, reader and acetyltransferase blocks before
  those were reached. Reading the block found E3's broken "Learn more" link — chunk 26, below.
  Two stale rows in chunk 24's ledger had to be reconciled first: they still proposed AUTO1's
  2026-12-10 date, which chunk 25 had moved to 2026-12-11, so the dry run reported 2 conflicts
  until they were brought in line.
- **AUTO1 stated the tandem-reporter colour shift backwards — fixed (2.3).**
  `review/25_auto1_flux_direction`, one field change to AUTO1's `conditions`, applied 2026-12-11.
  It said "the red-to-yellow shift reports flux", the reverse of the clause before it: GFP quenched
  plus mCherry persisting makes an acidified autolysosome red only and a neutral autophagosome
  yellow, so flux moves puncta from yellow to red. A reader following the sentence as written scored
  blocked flux as increased flux. Found while reading the autophagy block for sign-off — the first
  substantive error in 40 entries read. Build 128 assays / 0 warnings; 316 tests and 690 subtests
  pass; the one pre-existing schema error is unchanged. No relabel or aggregate run was needed and
  no label pattern was touched, because `readouts` did not change. **AUTO1's `reviewed_on` and its
  `status` date were then bumped 2026-12-10 → 2026-12-11** on the owner's instruction, so the
  signature covers the corrected text — the first time the "a readout or text edit to a signed entry
  should bump its date" rule has actually been exercised. `meta.last_curated` moved with it, so the
  header now reads *"last reviewed 2026-12-11"* — set by this single entry until the blocks above
  were signed on the same date.
- **Three small field fixes from the LK1 / LY1 / PDE block — chunk 27, applied 2026-12-11 (2.3).**
  `review/27_lk1_ly1_pde2_fields`, all three accepted as proposed. (1) **LK1 `plate_formats`** was
  empty while its own `reagents` line names "low-volume 384- or 1536-well plates", so the card
  printed "plate format not known" against its own prose; now `384; 1536`, which closes the one
  plate gap of 25 that needed no outside source. (2) **LY1 `rating_notes`** cited "Biological
  relevance moderate", a rating 3.9 removed from the page on 2026-12-02 — and `rating_notes` is
  published on the card (`docs/index.html:881`), so a reader saw a rating shown nowhere. LY1 was the
  only row of 128 that mentioned it; the substance is kept. (3) **PDE2 `readouts`** held the
  sentence "Same formats as PDE1 run across the family", but `readouts` is not a prose field: the
  page splits it into chips, matches each item against the 67 label patterns, and tests it for a
  washer step. It now carries PDE1's four formats, as E7 does for the HDAC panel. **That third row
  had a measurable effect**: `screening_from_pubchem.py` could not map PDE2's sentence to any label,
  so PDE2 had no row at all; it now maps five labels on 1,293 records and is published `high` on a
  TR-FRET basis. Coverage **116 → 117 of 128**, and the suite went 690 → **693 subtests** because
  three of them iterate the entries that have a screening row. No date bump was needed: all three
  entries were signed 2026-12-11 and the fixes landed the same day.
- **E3's "Learn more" button was a broken link — fixed (2.3 and 3.8).**
  `review/26_e3_learn_more_url`, one field change, applied 2026-12-11. `learn_more_url` held the
  bare DOI `10.1126/sciadv.abi6696` and `docs/index.html:884` puts it straight into the `href`, so
  with no scheme it resolved against the page's own path on GitHub Pages and 404d. Now
  `https://doi.org/10.1126/sciadv.abi6696`, and all 41 published `learn_more_url` values are http(s)
  URLs. E3 was the only one of 128 rows affected, and `build_db.py` built it with 0 warnings — the
  missing build-time guard is logged separately under 3.8. No date bump was needed: E3 was signed
  the same day the fix landed. Build 128 assays / 0 warnings; 316 tests and 690 subtests pass; the
  one pre-existing schema error is unchanged.

Committed in `78f4779` and `4414a35` (2026-12-10):

- **The term catalogue is decided and in the data (2.6).** 39 of chunk 13's 44 proposals accepted,
  5 rejected, and 35 new `data/readout_labels.csv` rows written (32 → 67, including the narrowed
  `Automated patch clamp` pattern that accepting Manual patch clamp forced). The m2 relabel ran over
  all 5,852 proteins with 0 parked and 0 failed, then the aggregate merged 5,148 new rows and
  replaced 116,940: `usage_stats.csv` 118,095 → **122,088 rows**, readout labels **32 → 63**.
  `screening_stats.csv` had to be regenerated from the new label table and its coverage rose
  **101 → 116 of 128 entries**. Build 128 assays / 114 kits / 0 warnings; 312 tests and 690 subtests
  pass; the one pre-existing schema error is unchanged. 4,800 shards changed, 801 of them for real.
  See 2.6 for the decisions and 3.9 for the suitability side effect.
- **Z'-LYTE reaches K1's card (2.7).** `review/21_k1_zlyte_readout`, one field change to K1's
  `readouts`, which takes the largest of the labels chunk 13 left silent and puts its measured 6.3%
  share on the entry it belongs to. 7 of the 35 new technology labels are now named by an entry, 28
  still are not. The wording avoids the word FRET on purpose — see 2.7 for why that matters for the
  remaining 28.
- **Manual patch clamp and TEVC reach IC3 and IC5 (2.8).** `review/22_ic_electrophysiology_readouts`,
  2 field changes applied and a rename of IC3 left undecided for you. 9 of the 35 new technology
  labels are now named by an entry, 26 are not. IC5's measured suitability moved high → moderate,
  which is the honest level for a counterscreen read by manual electrophysiology.
- **A latent defect in `screening_from_pubchem.py`, found and fixed (2.8a).** It matched readout
  patterns against the whole `readouts` field while the page splits on `[;|]` per item. Harmless
  until 2.6 made the `Automated patch clamp` pattern anchored — after which IC3 lost that label here
  while keeping it on the page, and was published `very_low` on 20 records instead of `low` on 94 for
  one build. Fixed, and pinned by 4 new tests (312 → **316**).
- **MST reaches the binding entries (2.9).** `review/23_mst_binding_readouts`, all 6 field changes
  applied — ATP3, GTP3 and RNA2 on fit, then G1, G2 and G3 so that MST's 322 campaign-uses are
  displayed. 10 of the 35 new technology labels are now named by an entry, 25 are not. **The finding
  worth reading**: MST's largest count is shared identically by G1, G2, G3 and G7 because they share
  an evidence label, and all four are single-method entries whose `measures` line is one technique's
  observable. Those three `measures` lines now describe one of two readouts each; a generic MST
  entry would resolve it.
- **72 of 128 entries are signed off, and the site header moved on both halves (2.3).**
  `review/24_draft_signoff` — a sheet regenerated from the live data, plus 216 `entry_proposals.csv`
  rows applied in five passes. Track A's 32 entries were the owner's own prior review and only
  needed attribution (`reviewer = Project curator`, `reviewed_on = 2026-11-11`); then eleven Track B
  class blocks were reviewed and signed on 2026-12-10 — gpcr and ion_channel (15 entries), then
  ppi_domain, enzyme_other and cytochrome_p450 (12 entries, 36 changes), then receptor_ectodomain,
  oxidoreductase and generic (R5, OX1, G7 — 3 entries, 9 changes, but the three busiest classes
  left at 13,380 campaigns between them), then autophagy, nuclear_receptor and abc_transporter (10
  entries, 30 changes). 0 conflicts in every pass. The header
  went from *"no review date recorded yet · 96 of 128 entries not yet reviewed"* to *"last reviewed
  2026-12-10 · data built 2026-12-10 · **56 of 128** entries not yet reviewed"*. Each signed draft
  keeps its own drafting date in `status`, worded *"written by Claude <date>; reviewed by the project
  curator 2026-12-10"* — "written", not "drafted", because `docs/index.html:383` tests `/draft/i` on
  that field. Two now-untrue strings in `docs/index.html` were corrected. 56 drafts in 21 classes
  remain, and nothing above 1,700 campaigns is unsigned; 13 entries would clear the six busiest
  left. See 2.3 for the 22 signed entries that still have a mechanical gap — none of the four
  abc_transporter entries has a DOI — and for why adding EROD/MROD to the now-signed CYP block
  should bump its `reviewed_on`.
Not yet committed (2026-12-01 and 2026-12-02):

- **HTS suitability is measured and biological relevance is gone (3.9).** Both card meters were
  curator columns with no rubric anywhere in the repo, and the second carried 40% of the default
  sort while using only its top three levels. HTS suitability is now counted from public screening
  deposits by the new `scripts/screening_from_pubchem.py` into `data/screening_stats.csv`, published
  as `screening_stats` (schema **0.7**), and rendered with its evidence. 101 of 113 entries get a
  level, all five bands in use, 38% exact agreement with the ratings replaced and 86% within one
  level. `plateEst` now reads the measured level and says "plate format not known" instead of
  guessing 96-well. 33 tests in `tests/test_screening_stats.py`. See 3.9.
- **The usage table is sharded (3.1).** The page's first fetch went from 13.62 MB to 1.90 MB, and it
  no longer expands 113,054 rows before it is usable. The rows are one file per scope under
  `docs/usage/`, fetched after a lookup: three proteins looked up in the browser pulled 111 KB over
  5 requests. Schema **0.6**, with a new `usage_index` in `assay_db.json` and a new
  `schema/usage_shard.schema.json`. `docs/.nojekyll` added. 21 tests in
  `tests/test_usage_shards.py`; the published-file checks now cover every shard; CI's bespoke
  comparison step was dropped because pytest does it properly. See 3.1.
- **LK1, OX1 and LY1 have campaign numbers at last.** The aggregate step was re-run with the owner's
  go-ahead; those three rows had shipped since 2026-11-20 saying "no campaign data yet". 316 of
  111,130 shared rows moved, all consistent with the class splits that created them. See section 5.

Committed in `57efba6` and `0c2abe5` (2026-12-01):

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
