(async()=>{
const asStr=a=>(a||[]).join("; ");
/* Usage rows arrive as a compact table (schema 0.2: columns + rows + a shared list of source texts) to keep
   assay_db.json small. This turns each row back into the object the rest of the page reads.
   An older file with a plain list of objects (schema 0.1) is used as it is. */
function expandUsage(u){
  if(Array.isArray(u)) return u;
  const ix={};u.columns.forEach((c,i)=>ix[c]=i);
  return u.rows.map(r=>{
    const g=c=>r[ix[c]], nc=g("classifiable"), lt=g("lit_total"), s=u.sources[g("source")]||[];
    return {entry_id:g("entry_id"),scope:{type:g("scope_type"),id:g("scope_id")},stage:g("stage"),effect:g("effect"),
      readout:g("readout"),plate:g("plate"),
      campaigns:{total:g("total"),classifiable:nc,using:g("using"),share:nc?g("using")/nc:null},
      literature:{total:lt,using:g("lit_using"),share:lt?g("lit_using")/lt:null},
      standardness:{score:g("score"),level:g("level"),confidence:g("low_confidence")?"low":"ok"},
      source:{name:s[0],query:s[1],retrieved_on:s[2],method_version:s[3]},is_example:s[3]==="example",notes:s[4]||""};
  });
}
let D;
try{
  const [db,prots]=await Promise.all([fetch("assay_db.json").then(r=>{if(!r.ok)throw new Error("assay_db.json "+r.status);return r.json()}),fetch("demo_proteins.json").then(r=>{if(!r.ok)throw new Error("demo_proteins.json "+r.status);return r.json()})]);
  D={function_classes:db.function_classes,proteins:prots,cfg:db.config,usageIndex:db.usage_index||{dir:"usage",folders:{},scopes:{}},condIndex:db.condition_index||{dir:"conditions",folders:{},scopes:{}},probeIndex:db.probe_index||{dir:"probes",genes:[]},meta:db.meta,readoutLabels:db.readout_labels||[],classReadouts:db.class_readouts||null,papers:db.papers||{},screening:db.screening_stats||{},
   playbook:db.assays.map(a=>({entry_id:a.entry_id,assay_name:a.assay_name,classes:asStr(a.classes),assay_category:a.assay_category,scope:a.scope,role:a.role,effect:a.effect||"",development_priority:(a.development_priority||{}).text||"",rating_notes:a.rating_notes,measures:a.measures,readouts:asStr(a.readouts),conditions:a.conditions,reagents:a.reagents,rationale:a.rationale,status:(a.review||{}).status||"",plate_formats:asStr(a.plate_formats),sources_doi:asStr((a.sources||[]).map(s=>s.doi)),learn_more_url:(a.mechanism||{}).learn_more_url||"",
     qc_metric:(a.quality||{}).qc_metric||"",dmso_pct:(a.quality||{}).dmso_pct||"",interference:asStr((a.quality||{}).interference),systems:asStr(a.systems),
     /* How many evidence labels the entry carries, which decides whether it can ever show a usage
        number: the usage table is built by matching these labels against campaign function labels, so
        an entry with none of them has no row for any protein. Measured over all 174,175 rows of
        data\usage_stats.csv: every one of the 109 entries with a row has labels, and not one of the
        19 without a row would get one from anything else. countable() reads this. */
     labels:(a.evidence_labels||[]).length})),
   kits:db.kits.map(k=>({...k,applies_to_entries:asStr(k.applies_to_entries),product_code:k.product_code||"",status:(k.verification||{}).status||"",url:k.url||""}))};
}catch(e){
  document.querySelector("main").innerHTML='<div class="welcome"><h2>Could not load the database</h2><p>'+String(e.message).replace(/</g,"&lt;")+'. Open this page from the published site (not as a local file) and check that docs/assay_db.json exists.</p></div>';
  /* The lookup box is in the rail, not in main, so it survives this and must stop saying "Loading". */
  const n=document.getElementById("lookupnote");
  if(n)n.textContent="Protein lookup is unavailable because the assay database did not load.";
  const b=document.getElementById("prot");if(b)b.placeholder="Unavailable";
  return;
}
/* autosuggest: gene names of every protein with campaign data, plus the built-in examples.
   UniProt accessions are not suggested (a few proteins without a gene symbol are stored under theirs),
   but typing one still works: lookup() resolves it. P2RY* and B3G* are real gene symbols that look like accessions. */
{
  const ACC=/^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$/, NOT_ACC=/^(P2RY\d|B3G)/;
  const names=new Set(Object.keys(D.proteins||{}));
  /* The gene scopes come from the usage index now; the rows themselves are fetched per protein. */
  for(const g of (D.usageIndex.scopes||{}).gene||[]) names.add(g);
  const opts=[...names].filter(n=>!ACC.test(n)||NOT_ACC.test(n)).sort((a,b)=>a.localeCompare(b,"en",{numeric:true}));
  /* fill the dropdown only after the first character, with at most 30 names starting with what was typed */
  const dl=document.getElementById("protlist"), box=document.getElementById("prot"), MAXSUG=30;
  const suggest=()=>{
    const q=box.value.trim().toUpperCase();
    dl.textContent="";
    if(!q) return;
    const frag=document.createDocumentFragment();
    for(const n of opts){
      if(!n.toUpperCase().startsWith(q)) continue;
      const o=document.createElement("option");o.value=n;frag.appendChild(o);
      if(frag.childNodes.length>=MAXSUG) break;
    }
    dl.appendChild(frag);
  };
  box.addEventListener("input",suggest);
  suggest();
}
const _lc=D.meta.last_curated;
/* meta.last_curated is the newest reviewed_on in the table, or null while no row carries one; the
   null branch says so rather than showing a placeholder date. 32 rows were signed on 2026-12-10
   with the 2026-11-11 review date they were actually given, so the date branch is the live one. */
const _nDraft=D.playbook.filter(r=>/draft/i.test(r.status)).length;   /* the one review disclosure; cards only mark drafts */
/* meta.label_paths: how the campaign labels behind every occurrence number were produced, counted
   per route by tools/label_paths.py. Null in a clone without data/label_paths.csv, which is measured
   from the label cache and cannot be regenerated from a checkout -- every function below returns
   nothing in that case rather than guessing.

   Why it is in the header rather than on a card. Two of the four routes never read the assay: when
   no synonym matches the text, the label is taken from the domains UniProt annotates on the protein,
   or from its EC number. That says what the protein is, not what the campaign measured, and today it
   is how 71,910 of the 204,199 labeled campaigns got every function label they carry. The share is a
   property of the whole database, not of one protein or one card, so it is stated once where the
   build date is, and explained in the definitions. Putting it on a card would attach a global figure
   to a particular number and read as a statement about that number. */
const _lp=D.meta.label_paths;
function _lpAxis(axis){
  const a=_lp&&_lp.axes&&_lp.axes[axis];
  if(!a||!a.labeled) return null;
  const by=n=>(a.routes.find(r=>r.path===n)||{campaigns:0,only:0,labels:0});
  /* Campaigns whose labels came from the assay text alone, from inference alone, or from both. The
     mixed count is the remainder rather than a figure of its own: "only" counts are exclusive, so
     what is left over is exactly the campaigns that used more than one kind of route. */
  const textOnly=by("rule").only+by("abstract").only+by("semantic").only;
  return {labeled:a.labeled,inferredOnly:a.inferred_only,textOnly:textOnly,
          mixed:a.labeled-textOnly-a.inferred_only,by:by,
          pct:x=>Math.round(1000*x/a.labeled)/10};
}
function _lpNote(){
  const f=_lpAxis("function");
  if(!f||!f.inferredOnly) return "";
  return " · "+Math.round(100*f.inferredOnly/f.labeled)+"% of campaign functions inferred from the protein, not the assay text";
}
/* The sentence the "Function occurrence" definition needs so it does not leave a reader thinking
   every label was read off an assay description. Empty, and the definition reads correctly without
   it, when no provenance was published. */
function _lpClause(){
  const f=_lpAxis("function");
  if(!f||!f.inferredOnly) return "";
  return " A label usually comes from the campaign's own assay text; on "+f.pct(f.inferredOnly)+"% of the campaigns counted, every function label was inferred from the protein instead - see \"How a campaign gets a function label\".";
}
/* The definition itself, written from the published counts so it cannot drift from them after a
   relabel. Only shown when meta.label_paths is there to write it from. */
function _lpDef(){
  const f=_lpAxis("function"), t=_lpAxis("technology"), n=x=>x.toLocaleString("en-US");
  const dom=f.by("implied by domain"), ec=f.by("implied by EC number"), sem=f.by("semantic");
  return "Every occurrence percentage is a share of the campaigns whose function the app could label, so what counts as a label decides what the percentages mean. "
    +n(f.labeled)+" of the "+n(_lp.campaigns)+" campaigns in the database carry a function label, and it reached them by one of four routes. "
    +n(f.textOnly)+" ("+f.pct(f.textOnly)+"%) were labeled from their own assay text, where a term in the pipeline's synonym list matched what the assay says it measures. On "+n(f.inferredOnly)+" ("+f.pct(f.inferredOnly)+"%) the text matched nothing and the label was taken from the protein instead: "
    +n(dom.only)+" from the domains UniProt annotates on it and "+n(ec.only)+" from its EC number. That route states what the protein is rather than what the campaign measured, so those campaigns are weaker evidence than the count alone suggests. It is applied only where the campaign is cell-free, states a direction and names no binding measurement. "
    +n(f.mixed)+" campaigns carry labels of both kinds. "
    +(sem.labels?"":"The fourth route, a sentence-meaning model, has labeled nothing: it needs two optional Python packages that have never been installed for a build, so every label published so far came from the synonym list or from the protein. ")
    +(t?"Readout shares are labeled the same way but without inference - all "+n(t.labeled)+" come from text, the assay's own in "+n(t.by("rule").campaigns)+" and a paper abstract in "+n(t.by("abstract").campaigns)+". ":"")
    +"These counts are measured from the label files by tools/label_paths.py and published with the label version they describe ("+(_lp.method_versions||[]).join(", ")+"), so they cannot describe labels other than the ones behind the numbers on this page.";
}
document.querySelector(".dbdate").textContent=(_lc?"Curated assay database last reviewed "+_lc:"Curated assay database: no review date recorded yet")+(D.meta.built_on?" · data built "+D.meta.built_on:"")+(_nDraft?" · "+_nDraft+" of "+D.playbook.length+" entries not yet reviewed":"")+_lpNote();
const LV = {very_low:1,low:2,moderate:3,high:4,very_high:5};
const LVL = {very_low:"very low",low:"low",moderate:"moderate",high:"high",very_high:"very high"};
const CATS = {biochemical_hts:"Biochemical HTS",cell_functional:"Cell-based functional",biophysical_binding:"Biophysical binding",orthogonal_confirmation:"Orthogonal confirmation",mechanistic_counterscreen:"Selectivity / counterscreen"};
const ROLES = [["primary","Primary","Suitable and scalable for first-pass screening"],["confirmation","Confirmation","Re-test hits with a different method"],["counterscreen","Counterscreen","Remove artifacts and off-target hits"]];
const SCOPES = {free:"Cell-free assays",cell:"Cell-based assays"};
const AVAIL = {kit:"Commercial kit available",method:"Method only (no kit recorded)"};
const FULLCOV = 0.9, PARTIALCOV = 0;
const $ = id => document.getElementById(id);
const INST_DEFAULT=["plate","htrf","cell"];   /* must match the checkboxes ticked in the HTML */
const S = {inst:new Set(INST_DEFAULT),prot:null,start:1,end:1,stage:0,effect:null,unspec:false,sort:'relevance',scope:new Set(Object.keys(SCOPES)),avail:new Set(Object.keys(AVAIL)),cats:new Set(Object.keys(CATS)),plates:new Set(),plan:new Set(),open:new Set(),papersOpen:false,probesOpen:false,
  usageMissing:[],   /* scopes whose usage shard would not load: said on screen, not read as 0% */
  browse:false,      /* the whole-playbook list is open instead of the welcome panel */
  examples:false};   /* the loaded rows include demo placeholders (a --include-examples build) */
const split = s => (s||"").split(/[;|]/).map(x=>x.trim()).filter(Boolean);
const isCell = r => /cell/i.test(r.scope||"") && !/free/i.test(r.scope||"");
/* Primary only for a lab that has the instrument: without it the entry is listed under Confirmation.
   ASMS (G7) is generic, so it reached the Primary block of every protein, but it is nobody's first-pass
   screen without a dedicated LC-MS platform. It keeps role "primary" in assays.csv because it is the only
   generic primary: as confirmation, a protein that matches no specific class would get no primary at all. */
const PRIMARY_NEEDS = {G7:"lcms"};
const mainRole = r => { const k=(split(r.role.replace(/ or /g,";"))[0]||"primary").toLowerCase(), need=PRIMARY_NEEDS[r.entry_id];
  return k==="primary"&&need&&!S.inst.has(need)?"confirmation":k; };
const pnum = r => { const m = (r.development_priority||"").match(/P(\d)/g); return m? Math.min(...m.map(x=>+x[1])) : 9; };
const esc = t => String(t==null?"":t).replace(/[&<>"]/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;"}[c]));
/* Last-resort plate formats, from the MEASURED HTS-suitability level (data/screening_stats.csv),
   not from the curator rating this used to read. With no measured level there is nothing to guess
   from, so platesOf() says the formats are unknown instead of inventing "96-well". */
const plateEst = r => { const s=D.screening[r.entry_id]; if(!s) return [];
  const l=LV[s.level]||0; return l>=4?["96","384","1536"]:l===3?["96","384"]:["96"]; };
const PORDER=["96","384","1536"];
function platesOf(r){
  if(split(r.plate_formats).length) return {list:split(r.plate_formats),src:"curated"};
  const u=typeof usageFor==="function"&&S.prot&&D.proteins[S.prot]?usageFor(r):null;
  if(u&&u.plates.length&&u.plates[0].campaigns.classifiable>=MINP){
    const list=PORDER.filter(f=>u.plates.some(p=>p.plate===f&&p.campaigns.share>=PLATE_SHARE));
    if(list.length) return {list,src:"data",n:u.plates[0].campaigns.classifiable};
  }
  return {list:plateEst(r),src:"est"};
}
/* A source is a DOI, a PMCID, or a plain URL, and each gets its own link and label. A PMCID points
   at the Europe PMC full text -- the same link form crawl/paper_links.csv uses -- because that is
   the copy the paper crawl read, whereas a DOI resolves to the publisher. */
function srcLink(d){
  d=(d||"").trim();
  const pmc=/(PMC\d+)\b/i.exec(d);
  if(pmc&&(/^PMC\d+$/i.test(d)||/europepmc\.org/i.test(d)||/\/pmc\//i.test(d)))
    return {url:"https://europepmc.org/articles/"+pmc[1].toUpperCase(),label:"Europe PMC",text:pmc[1].toUpperCase()};
  const bare=d.replace(/^https?:\/\/(dx\.)?doi\.org\//,"");
  if(/^10\.\d{4,9}\//.test(bare)) return {url:"https://doi.org/"+bare,label:"DOI",text:bare};
  return {url:d,label:"Source",text:d.replace(/^https?:\/\//,"").replace(/\/$/,"").slice(0,60)};
}

function merge(spans){const a=[...spans].sort((x,y)=>x[0]-y[0]),m=[];for(const [s,e] of a){if(m.length&&s<=m[m.length-1][1]+1)m[m.length-1][1]=Math.max(m[m.length-1][1],e);else m.push([s,e]);}return m;}
/* Anchors are [start, end, name?]. Back-to-back anchors (for example Kelch 1-6, one beta-propeller) form one block;
   separate domains (Bromo 1 and Bromo 2, BIR1-3) stay separate blocks. Each block is scored on its own and the best
   one counts: a PPI or reader assay needs one intact interface, not every interface the protein has. */
function anchorBlocks(anchors){
  const a=[...anchors].sort((x,y)=>x[0]-y[0]),out=[];
  for(const [s,e,n] of a){const b=out[out.length-1];
    if(b&&s<=b.e+1){b.e=Math.max(b.e,e);if(n)b.names.push(n);}else out.push({s,e,names:n?[n]:[]});}
  return out.map(b=>({s:b.s,e:b.e,name:b.names.length>1?b.names[0]+" to "+b.names[b.names.length-1]:(b.names[0]||"domain")}));
}
/* A protein's classes for the current choices. Degradation is a modality, not a protein property UniProt records,
   so the degrader_modality class (empty matcher row in function_classes.csv) is added here when the user picks
   Degradation in step 3, never by classifyProtein. Used everywhere the page reads P.classes for selection. */
function protClasses(P){
  if(S.effect!=="degradation") return P.classes;
  const row=D.function_classes.find(c=>c.class_id==="degrader_modality");
  return row?[...P.classes,{id:row.class_id,label:row.label,why:"added because you chose Degradation",anchors:[],chosen:true}]:P.classes;
}
function classStatus(c){
  if(!c.anchors.length) return {st:"applies",note:(c.id==="generic"||c.chosen)?c.why:c.why+"; no functional domain annotated in UniProt, so construct coverage cannot be checked"};
  const cov=b=>Math.max(0,Math.min(b.e,S.end)-Math.max(b.s,S.start)+1)/(b.e-b.s+1);
  const blocks=anchorBlocks(c.anchors), best=blocks.reduce((x,y)=>cov(y)>cov(x)?y:x), f=cov(best);
  const lbl=b=>b.name+" "+b.s+"-"+b.e;
  if(f>=FULLCOV) return {st:"applies",note:c.why+"; "+lbl(best)+(f>=1?" fully":" "+Math.round(f*100)+"%")+" inside your construct"};
  if(f>PARTIALCOV) return {st:"partial",note:"WARNING: only "+Math.round(f*100)+"% of "+lbl(best)+" is inside your construct"+(blocks.length>1?" (the best covered of "+blocks.length+" annotated domains)":"")};
  return {st:"outside",note:(blocks.length>1?"none of "+blocks.map(lbl).join(", ")+" is inside":lbl(best)+" is OUTSIDE")+" your construct, so these assays are dropped"};
}
function meter(label,key,evidence){const n=LV[key]||0;return `<div class="meter"><div class="l">${label}</div><div class="bars" aria-hidden="true">${[1,2,3,4,5].map(i=>`<i class="${i<=n?"on":""}"></i>`).join("")}</div><div class="v">${LVL[key]||"-"}${evidence?`<span class="ev">${evidence}</span>`:""}</div></div>`;}
/* HTS suitability, measured rather than rated. The level counts the public assay records that ran
   this entry's readouts as a primary screen, weighted by how often campaigns used each readout;
   scripts/screening_from_pubchem.py holds the method. An entry with no row gets the same treatment
   as a protein with no campaigns -- it says so -- because the rating it used to show was a curator
   guess with no rubric, and replacing a measurement with that guess would undo the point. */
function htsMeter(r){
  const s=D.screening[r.entry_id],n=x=>x.toLocaleString("en-US");
  if(!s) return `<div class="meter none"><div class="l">HTS suitability</div><div class="v">not enough screening data</div></div>`;
  return meter("HTS suitability",s.level,`${n(s.n_screening)} of ${n(s.n_records)} records were screens`);
}
const PLABEL={"96":"96-well","384":"384-well","1536":"1536-well and denser","low":"6 to 48-well"};
const MINP=5, PLATE_SHARE=0.10;   /* a plate format is "typical" when at least 10% of the campaigns that state a format used it */
const MINC=5;          /* fewer classifiable campaigns than this: look at the wider group instead */
const EFFL={inhibition:"inhibition, unspecified campaigns included",inhibition_labeled:"inhibition (campaigns labeled inhibition or mixed)",
  activation:"activation (campaigns labeled activation or mixed)",activation_with_unspecified:"activation, unspecified campaigns included",any:"all directions pooled"};
/* ---- usage shards ----
   The usage rows are no longer carried in assay_db.json. They are one file per scope under
   docs/usage/, and a lookup fetches only the scopes it reads: the protein's own, plus the one to
   three function classes it matched. That is a few KB instead of the 11.8 MB table the page used to
   download, parse and turn into 113,054 objects before it became interactive, to show about ten. */
const UBY={};                        /* entry_id -> the rows loaded so far, filled as shards arrive */
const _ucache={};
const SHARDS=D.usageIndex, LOADING={};   /* scope key -> the promise that merges it, so it loads once */
const SCOPE_IDS={};
for(const kind of Object.keys(SHARDS.scopes||{})) SCOPE_IDS[kind]=new Set(SHARDS.scopes[kind]);
/* Most human proteins have no campaign data, so ask the index before fetching rather than take a
   404 on every such lookup. */
const hasScope=(kind,id)=>!!(SCOPE_IDS[kind]&&SCOPE_IDS[kind].has(id));
const shardUrl=(kind,id)=>SHARDS.dir+"/"+SHARDS.folders[kind]+"/"+encodeURIComponent(id)+".json";
function loadScope(kind,id){
  const key=kind+"/"+id;
  if(!LOADING[key]) LOADING[key]=(async()=>{
    const url=shardUrl(kind,id), r=await fetch(url);
    if(!r.ok) throw new Error(url+" answered "+r.status);
    const rows=expandUsage(await r.json());
    for(const u of rows)(UBY[u.entry_id]=UBY[u.entry_id]||[]).push(u);
    return rows;
  })().catch(e=>{delete LOADING[key];throw e;});    /* dropped, so a later lookup can retry */
  return LOADING[key];
}
/* Everything the protein on screen reads, loaded before anything is drawn from it. A class shard is
   shared between proteins, so after a few lookups most are already in hand. */
/* Conditions and probes used to ride along inside assay_db.json: 1.58 MB of the 2.08 MB first fetch,
   parsed on every visit before the protein box could be enabled, to show the few rows belonging to
   one protein. They are per-protein lookups like usage, so they are fetched the same way and at the
   same moment. Conditions are keyed by scope (gene, then the protein's classes); probes by gene. */
const CSHARDS=D.condIndex, CLOADING={}, CSCOPE_IDS={};
for(const kind of Object.keys(CSHARDS.scopes||{})) CSCOPE_IDS[kind]=new Set(CSHARDS.scopes[kind]);
const hasCond=(kind,id)=>!!(CSCOPE_IDS[kind]&&CSCOPE_IDS[kind].has(id));
function loadCond(kind,id){
  const key=kind+"/"+id;
  if(!CLOADING[key]) CLOADING[key]=(async()=>{
    const url=CSHARDS.dir+"/"+CSHARDS.folders[kind]+"/"+encodeURIComponent(id)+".json", r=await fetch(url);
    if(!r.ok) throw new Error(url+" answered "+r.status);
    const rows=(await r.json()).rows||[];
    for(const u of rows)(CBY[u.entry_id]=CBY[u.entry_id]||[]).push(u);
    return rows;
  })().catch(e=>{delete CLOADING[key];throw e;});
  return CLOADING[key];
}
const PBY={}, PLOADING={}, PROBE_GENES=new Set(D.probeIndex.genes||[]);
function loadProbes(gene){
  if(!PLOADING[gene]) PLOADING[gene]=(async()=>{
    const url=D.probeIndex.dir+"/"+encodeURIComponent(gene)+".json", r=await fetch(url);
    if(!r.ok) throw new Error(url+" answered "+r.status);
    PBY[gene]=(await r.json()).rows||[];
    return PBY[gene];
  })().catch(e=>{delete PLOADING[gene];throw e;});
  return PLOADING[gene];
}

async function ensureUsage(p){
  const want=[];
  if(hasScope("gene",p)) want.push(["gene",p]);
  for(const c of protClasses(D.proteins[p])) if(hasScope("function_class",c.id)) want.push(["function_class",c.id]);
  /* Conditions and probes are fetched beside the usage shards rather than after them, so a lookup
     still costs one round of requests and render() finds everything already in hand. */
  const extra=[];
  if(hasCond("gene",p)) extra.push(loadCond("gene",p));
  for(const c of protClasses(D.proteins[p])) if(hasCond("function_class",c.id)) extra.push(loadCond("function_class",c.id));
  if(PROBE_GENES.has(p)&&!(p in PBY)) extra.push(loadProbes(p));
  const all=await Promise.allSettled(want.map(([kind,id])=>loadScope(kind,id)).concat(extra));
  const got=all.slice(0,want.length), side=all.slice(want.length);
  /* Say which ones failed rather than let a network error read as "no campaign data". */
  S.usageMissing=want.filter((_,i)=>got[i].status==="rejected").map(([kind,id])=>id);
  if(S.usageMissing.length) console.warn("usage shards failed:",got.filter(g=>g.status==="rejected").map(g=>String(g.reason)));
  /* Conditions and probes are supporting detail: a card still stands without them, so a failure
     here is logged and the card simply omits the section, rather than blocking the lookup. */
  const sideBad=side.filter(g=>g.status==="rejected");
  if(sideBad.length) console.warn("condition/probe shards failed:",sideBad.map(g=>String(g.reason)));
  /* A shard arriving changes what usageFor() would answer, so nothing cached may outlive it. */
  for(const k of Object.keys(_ucache)) delete _ucache[k];
  S.examples=got.some(g=>g.status==="fulfilled"&&g.value.some(u=>u.is_example));
}
/* entry_id -> the condition rows loaded so far, filled as shards arrive (was built once from the
   whole table when that table shipped inside assay_db.json). */
const CBY={};
const CORDER=["buffer","ph","temperature","incubation_min","detergent","reducing_agent","dmso_pct","mgcl2_mm","nacl_mm","atp_um","bsa_pct","volume_ul"];
const CLABEL={buffer:"Buffer",ph:"pH",temperature:"Temperature",incubation_min:"Incubation",detergent:"Detergent",reducing_agent:"Reducing agent",dmso_pct:"DMSO",mgcl2_mm:"MgCl2",nacl_mm:"NaCl",atp_um:"ATP",bsa_pct:"BSA",volume_ul:"Assay volume"};
const fmt=(v,d=1)=>Number(v).toFixed(d).replace(/\.0+$/,"").replace(/(\.\d*?)0+$/,"$1");
function condText(u){
  if(u.kind==="categorical") return u.top.slice(0,4).map(([v,s])=>esc(v)+" "+pct(s)).join(", ");
  const rng=(a,b,unit)=>a===b?"":" (middle half "+fmt(a)+" to "+fmt(b)+unit+")";
  const P=u.parameter;
  if(P==="ph") return "pH "+fmt(u.median)+rng(u.p25,u.p75,"");
  if(P==="incubation_min") return (u.median>=90?fmt(u.median/60)+" h":fmt(u.median)+" min")+rng(u.p25,u.p75," min");
  if(P==="dmso_pct") return fmt(u.median,2)+"% final"+rng(u.p25,u.p75,"%");
  if(P==="mgcl2_mm"||P==="nacl_mm") return fmt(u.median)+" mM"+rng(u.p25,u.p75," mM");
  if(P==="atp_um") return fmt(u.median)+" \u00b5M"+rng(u.p25,u.p75," \u00b5M");
  if(P==="bsa_pct") return fmt(u.median,3)+"%"+rng(u.p25,u.p75,"%");
  if(P==="volume_ul") return fmt(u.median)+" \u00b5L"+rng(u.p25,u.p75," \u00b5L");
  return fmt(u.median);
}
function condFor(r){
  const rows=CBY[r.entry_id]||[], PC=protClasses(D.proteins[S.prot]);
  const g=rows.filter(u=>u.scope.type==="gene"&&u.scope.id===S.prot);
  const cl=rows.filter(u=>u.scope.type==="function_class"&&PC.some(c=>c.id===u.scope.id));
  const byParam={};
  for(const u of cl){const o=byParam[u.parameter];if(!o||u.n_stating>o.n_stating)byParam[u.parameter]=u;}   /* class rows: the class with most campaigns */
  const out={};
  for(const k of CORDER){
    const gu=g.find(u=>u.parameter===k);
    if(gu) out[k]={u:gu,lvl:"protein"}; else if(byParam[k]) out[k]={u:byParam[k],lvl:"class"};
  }
  return CORDER.filter(k=>out[k]).map(k=>({k,...out[k]}));
}
/* The evidence behind the whole page, for the protein on screen rather than for one assay. Every
   caution on a card is computed from these numbers already; this says them out loud once, so a reader
   can judge the page before reading any card.

   total and classifiable are properties of the protein and the direction, not of the entry: every
   entry-level row in a gene shard carries the same pair (EGFR/inhibition is 2,087 and 1,937 on all 13
   of them). Reading the largest is therefore reading the protein's own record, and the max rather
   than the first is so a future shard with a short row cannot quietly lower it.

   Three states have to stay distinct, because saying "no campaigns" when the truth is "we could not
   fetch them" is the kind of wrong that reads as fact:
     noShard   the index names no gene shard -- the database holds no campaign for this protein
     failed    a shard exists and the fetch for it was rejected; the loaderr banner says so, and this
               line stays quiet rather than reporting zero
     numbers   a shard loaded */
function proteinEvidence(){
  if(S.usageMissing.includes(S.prot)) return {failed:true};
  if(!hasScope("gene",S.prot)) return {noShard:true};
  const eff=effView();
  let total=0,classifiable=0,rows=0;
  for(const id of Object.keys(UBY)) for(const u of UBY[id]){
    if(u.scope.type!=="gene"||u.scope.id!==S.prot) continue;
    if(u.readout||u.plate||(u.effect||"any")!==eff) continue;
    rows++;
    total=Math.max(total,u.campaigns.total||0);
    classifiable=Math.max(classifiable,u.campaigns.classifiable||0);
  }
  /* Conditions are counted as parameters, not as campaigns. The per-campaign n is on each card
     already ("n=69"), and adding those up would count one campaign once per parameter it states. */
  const params=new Set();
  for(const id of Object.keys(CBY)) for(const u of CBY[id])
    if(u.scope.type==="gene"&&u.scope.id===S.prot) params.add(u.parameter);
  return {rows,total,classifiable,conditions:params.size};
}
/* One line, in the words a reader uses: how many studies are behind the page, how many of them the
   app could read an assay out of, and how much of the bench detail they stated. "classifiable" is the
   pipeline's word for the second number and is not used here. */
function evidenceLine(){
  const e=proteinEvidence(), n=x=>x.toLocaleString("en-US"), g=esc(S.prot);
  if(e.failed) return "";
  if(e.noShard) return `<div class="meta">No public screening campaign for ${g} is in this database, so every occurrence number on this page comes from its function class.</div>`;
  /* Degradation reads the "any" view, which pools every direction, so a zero there means no campaign
     at all rather than none in the chosen direction. Saying "records degradation" would be wrong
     twice over: no campaign record says "degradation", and none was being looked for. */
  if(!e.total) return `<div class="meta">${effView()==="any"?`No public screening campaign for ${g} is in this database`:`No public campaign for ${g} is labeled ${esc(S.effect)}`}, so the occurrence numbers come from its function class.</div>`;
  const few=e.classifiable<MINC;
  return `<div class="meta">Behind this page: ${n(e.total)} public campaign${e.total===1?"":"s"} for ${g}, ${n(e.classifiable)} with an assay the app could identify`
    +(e.conditions?`, and ${n(e.conditions)} experimental condition${e.conditions===1?"":"s"} reported for ${g} itself`:`, and no experimental condition reported for ${g} itself`)
    +`.${few?` Fewer than ${MINC} is too small to rank on, so most cards fall back to the function class.`:""}</div>`;
}
/* Which effect view of the usage rows to read: the chosen direction, with or without unspecified campaigns
   ("Include unspecified results" switch). See EFFECT_VIEWS in scripts/build_database.py. */
function effView(){
  /* Campaign records label inhibition, activation, both or nothing; none says "degradation". Pool every direction
     rather than borrow one, which is what the fallthrough below used to do (it read activation numbers). */
  if(S.effect==="degradation") return "any";
  if(S.effect==="inhibition") return S.unspec?"inhibition":"inhibition_labeled";
  return S.unspec?"activation_with_unspecified":"activation";
}
/* A readout's share, and where it came from. Campaigns are preferred; papers are the fallback for a
   readout no campaign for this protein states, which is exactly what the paper pipeline exists to
   surface. Without this a paper-only readout sorts last on a 0% campaign bar and reads as unused. */
function rSrc(x){
  if(x.campaigns.classifiable&&x.campaigns.using) return {v:x.campaigns.share,from:"campaigns"};
  if(x.literature.total) return {v:x.literature.share,from:"papers"};
  return {v:x.campaigns.share!=null?x.campaigns.share:-1,from:"campaigns"};
}
const rShare=x=>{const s=rSrc(x);return s.v==null?-1:s.v;};
/* "12%" or "12% in papers", so a reader is never shown a share without knowing what it is of. */
function rPct(x){const s=rSrc(x);return pct(s.v)+(s.from==="papers"?" in papers":"");}

function usageFor(r){
  const key=r.entry_id+"|"+S.prot+"|"+S.effect+"|"+effView();      /* S.effect: Degradation adds a class */
  if(key in _ucache) return _ucache[key];
  const rows=UBY[r.entry_id]||[], PC=protClasses(D.proteins[S.prot]), eff=effView();
  let geneN=0;           /* classifiable campaigns for this protein itself (for the small-sample caution) */
  const isGene=u=>u.scope.type==='gene'&&u.scope.id===S.prot;
  const isCls=u=>u.scope.type==='function_class'&&PC.some(c=>c.id===u.scope.id);
  const tiers=[[isGene,eff,"gene"],[isCls,eff,"class"],[isGene,"any","gene"],[isCls,"any","class"]];
  let found=null,first=null;
  for(const [fn,ef,lvl] of tiers){
    const pool=rows.filter(u=>fn(u)&&(u.effect||"any")===ef);
    const tops=pool.filter(u=>!u.readout&&!u.plate).sort((a,b)=>(b.campaigns.classifiable||0)-(a.campaigns.classifiable||0));
    if(!tops.length) continue;
    const top=tops[0];
    if(lvl==="gene"&&ef===eff) geneN=top.campaigns.classifiable||0;
    const hit={top,reads:pool.filter(u=>u.readout&&u.scope.id===top.scope.id).sort((a,b)=>rShare(b)-rShare(a)),
      plates:pool.filter(u=>u.plate&&u.scope.id===top.scope.id).sort((a,b)=>b.campaigns.using-a.campaigns.using),level:lvl,effect:ef};
    if(!first) first=hit;
    if((top.campaigns.classifiable||0)>=MINC){found=hit;break;}
  }
  const res=found||first;
  if(res) res.geneN=geneN;
  return _ucache[key]=res;
}
function basis(u){
  const t=u.top, who=u.level==="gene"?t.scope.id:"the "+t.scope.id+" function class";
  return who+", "+EFFL[u.effect]+(u.effect==="any"?" (no "+S.effect+"-specific data)":"");
}
/* D5: a caution mark when a small sample forced a fallback (or when even the fallback is small). Text shows on hover
   and keyboard focus, and is read out by screen readers. */
function caution(u){
  const n=u.top.campaigns.classifiable||0, cls=u.top.scope.id, c=x=>x+" campaign"+(x===1?"":"s");
  let tip="";
  if(u.level==="class") tip=(u.geneN
      ?S.prot+" has only "+c(u.geneN)+" with a classified assay for this direction (fewer than "+MINC+")"
      :"No "+S.prot+" campaign in our data matches this assay's function for this direction")
    +", so this number is for the whole "+cls+" class, not "+S.prot+" itself.";
  else if(n<MINC) tip="Only "+c(n)+" with a classified assay, and the wider class has no larger sample: treat this number as anecdotal.";
  /* not for Degradation: pooling is the only possible view there, said once in the summary, not on every card */
  if(u.effect==="any"&&S.effect!=="degradation") tip+=(tip?" ":"")+"No direction-specific data either: counts pool all directions.";
  return tip?` <span class="caution" tabindex="0" role="img" aria-label="Caution: ${esc(tip)}" data-tip="${esc(tip)}">⚠</span>`:"";
}
const pct=x=>Math.round(x*100)+"%";
/* Default order (decided 2026-11-11; the curator rating dropped out of it 2026-12-02): most
   relevant assays first within each stage.
   relevance = campaign occurrence for THIS protein, scaled so the most-used assay in the same stage
               counts 1 (a class-wide fallback counts half; no data counts 0).
   Until 2026-12-02 this was 0.6 x that plus 0.4 x the curator's biological-relevance rating. The
   rating is no longer shown on a card, and ordering a page by a number the reader cannot see is not
   defensible, so the term is gone and the order rests only on measured usage. Generic checks
   (thermal shift, SPR, ITC, ...) still come after the protein's own function assays, which is what
   separates this order from plain "function occurrence"; ties: development priority. */
const isGeneric=r=>split(r.classes).every(c=>c==="generic");
function occurrence(r){
  const u=usageFor(r), s=u&&u.top.standardness.score;
  return (s==null||s===false)?0:s*(u.level==="class"?0.5:1);
}
function relevance(r,stageMax){
  return stageMax>0?occurrence(r)/stageMax:0;
}
/* Fifteen of the 128 entries can never carry a usage number, and that is a property of the assay
   rather than a gap in the database. The usage table is built by matching an entry's evidence labels
   against the function labels on campaign records, so an entry with no label has no row for any
   protein -- measured across all 174,175 rows of data\usage_stats.csv: every one of the 109 entries
   with a row carries labels, and not one of the 19 without a row carries any.

   Eleven of the fifteen are counterscreens or selectivity panels, which follows: a counterscreen is
   defined by what it rules out, so no target function describes it. The other four characterise how a
   compound works rather than what it acts on (ATP competition, a mutant panel, an X-ray structure,
   mechanism of inhibition), which is also not a function a campaign record names.

   The distinction a reader needs is this one, not the role. "No campaign data yet" on such a card
   reads as a hole in the database, and there is no campaign anyone could add that would fill it.
   The four entries that do carry labels and still match nothing -- T1, T2, U3, U4 -- keep the "yet",
   because for those it is true and worth noticing. */
const countable=r=>r.labels>0;
function stdMeter(r){
  const u=usageFor(r);
  if(!countable(r)) return `<div class="std none"><div class="l">Function occurrence</div><div class="v">not defined by a target function, so there is no share to count</div></div>`;
  if(!u) return `<div class="std none"><div class="l">Function occurrence</div><div class="v">no campaign data yet</div></div>`;
  const t=u.top,s=t.standardness.score;
  if(s==null) return `<div class="std none"><div class="l">Function occurrence</div><div class="v">no usable count</div></div>`;   /* hand-made rows with blank counts */
  /* the count is of campaigns that measured this assay's FUNCTION (evidence label), not this specific format.
     `standardness.score` is a weighted blend of the campaign share and the paper share (build_db.py),
     so showing it against the campaign count alone was correct only while every n_literature_* was
     blank. Lead with campaigns against the campaign count, name papers separately, and fall back to
     papers only when there is no campaign data — the same split the Show-details block makes. */
  const nc=t.campaigns.classifiable||0, haveC=!!(nc&&t.campaigns.share!=null), haveL=!!t.literature.total;
  const n=x=>x.toLocaleString("en-US");
  const bar=`<div class="sbar"><i class="${haveC?"":"lit"}" style="width:${pct(haveC?t.campaigns.share:t.literature.share)}"></i></div>`;
  const said=haveC?`measures a function used in <b>${pct(t.campaigns.share)}</b> of ${n(nc)} campaigns`
                  :`measures a function used in <b>${pct(t.literature.share)}</b> of ${n(t.literature.total)} papers`;
  const also=haveC&&haveL?`, and ${pct(t.literature.share)} of ${n(t.literature.total)} papers`:"";
  return `<div class="std"><div class="l">Function occurrence</div>${bar}
   <div class="v">${said}${also}${t.standardness.confidence==="low"?" (few)":""}${u.level==="class"?' <span class="pill">class-wide</span>':""}${u.effect==="any"?' <span class="pill">all directions</span>':""}${caution(u)}${t.is_example?' <span class="pill draft">example</span>':""}</div></div>`;
}
/* ---- assay quality, DMSO and compound interference: curated per entry in assays.csv (qc_metric, dmso_pct, interference),
   wording and thresholds from the NIH Assay Guidance Manual (AGM, NCBI Bookshelf NBK53196; printed page numbers in comments) ---- */
const AGM=id=>"https://www.ncbi.nlm.nih.gov/books/"+id+"/";
const QC={   /* [text, AGM chapter] */
  hts:["Z′ ≥ 0.4 or signal window ≥ 2 on every validation plate, with max, mid and min signal CVs of 20% or less. Z′ ≥ 0.5 is the common cutoff for HTS.","NBK83783"],          /* HTS Assay Validation p1387-1390; Advanced HCS p750 */
  hcs:["Z′ between 0 and 0.5 is often acceptable for complex image-based phenotypes; Z′ above 0.5 is the usual cutoff for simpler readouts.","NBK126174"],                   /* Advanced HCS guidelines p750-753 */
  potency:["Two independent dose-response runs should agree within 3-fold (replicate-experiment minimum significant ratio, MSR, below 3).","NBK169432"]};                  /* MSR p1424; HTS Assay Validation p1400 */
const INTF={   /* [text, AGM chapter] */
  luciferase:["Luciferase: about 5% of a typical library inhibits firefly luciferase at 11 µM. In cell reporter assays these inhibitors can stabilize the enzyme and raise the signal (false activators); in coupled kits (ADP-Glo, Kinase-Glo and similar) they change the light output without touching your target. Test hits on the luciferase alone, or confirm with a different reporter.","NBK374281"],   /* p1251-1256 */
  fluorescence:["Fluorescence: colored compounds quench (inner-filter effect) and fluorescent compounds add signal, most often in the blue-green range. Red-shifted dyes (above 500 nm), a pre-read after compound addition, or a kinetic read cut false hits.","NBK343429"],   /* p1240-1243 */
  absorbance:["Absorbance: compounds that absorb at the read wavelength shift the signal; read compound-only wells to flag them.","NBK343429"],
  proximity:["Proximity (TR-FRET, HTRF, Alpha, BRET): compounds can quench or scatter light and disrupt affinity tags (His-Ni, biotin-streptavidin, antibodies); in Alpha assays they can also quench singlet oxygen. Look at the donor and acceptor channels, not only the ratio, and run an interference counterscreen.","NBK553584"],   /* p1153-1164 */
  aggregation:["Aggregation: colloidal aggregates inhibit proteins nonspecifically (detergent-sensitive, steep Hill slopes). Start with 0.01% Triton X-100 (helpful, not a guarantee) and about 0.1 mg/mL BSA added before compound.","NBK442297"],   /* p1265-1268 */
  thiol_redox:["Reactive compounds: thiol-reactive and redox-active compounds (quinones, catechols, maleimides) give false inhibitors, especially for cysteine-dependent targets. Compare hits with and without 1-5 mM DTT (TCEP or GSH if DTT does not suit the readout); if the target is sensitive to H2O2, run a redox counterscreen early.","NBK326709"],   /* p1208-1214 */
  cytotoxicity:["Cell health: cytotoxic compounds can read as inhibitors or hide activators. Check viability in the same wells or on a parallel plate.","NBK615088"],   /* p1115-1116 */
  imaging:["Imaging: compound autofluorescence, quenching, cell loss and cell rounding distort image features; flag wells with low cell counts.","NBK615088"],
  label_free:["Label-free readout: optical and reporter interference do not apply, but aggregation and reactive compounds still can.",""]};
const agmLink=id=>id?` <a href="${AGM(id)}" target="_blank" rel="noopener">AGM ↗</a>`:"";
const dmsoTxt=v=>(/-/.test(v)?v.replace("-","–"):"up to "+v)+"% final";
/* ---- instruments: which instrument each readout needs (keywords found in the playbook's readout text) ---- */
const INSTL={plate:"a plate reader (fluorescence, luminescence)",htrf:"an HTRF / TR-FRET reader",alpha:"an AlphaScreen-capable reader",kinetic:"a kinetic reader with online liquid addition (FLIPR-type)",lcms:"LC-MS / RapidFire",spr:"a biosensor (SPR / BLI)",mobility:"a mobility-shift system (Caliper / LabChip)",radio:"radioactivity detection (scintillation counter or filter reader)",cell:"cell culture and imaging",patch:"an automated patch-clamp system",ecl:"an electrochemiluminescence reader (Meso Scale-type)",impedance:"a label-free impedance system (xCELLigence-type)",flow:"a flow cytometer",thermal:"a thermal-shift instrument or qPCR machine",itc:"an ITC calorimeter",gel:"a gel electrophoresis, Western blot or gel imaging setup",structure:"access to X-ray crystallography or cryo-EM",service:"a vendor profiling service (for example KINOMEscan)"};
const INSTR=[ /* first match wins, so specific technologies come before the general plate reader */
 ["alpha",/alpha-?(screen|lisa)/i],["htrf",/htrf|tr-?fret|lanthascreen|\blance\b|time-resolved/i],
 ["kinetic",/flipr|calcium (dye|flux|mobili)|fluo-?4|thallium|membrane[- ]potential|rubidium flux|kinetic fluorescence/i],
 ["lcms",/mass spec|lc-?ms|rapidfire|\basms\b|maldi|intact[- ]protein/i],
 ["spr",/\bspr\b|\bbli\b|biolayer|surface plasmon|biosensor|octet|biacore/i],
 ["mobility",/mobility[- ]shift|caliper|labchip/i],
 ["radio",/radiomet|radioligand|radiolabel|radioactiv|35s|scintillation|\bspa\b|filtration|\[3h\]|\[125i\]|32p|33p/i],
 ["service",/kinomescan|discoverx|kdelect/i],
 ["structure",/crystallograph|cryo-?em|x-ray|\bnmr\b/i],
 ["gel",/\bgel\b|\bpage\b|emsa|agarose|western|immunoblot|pull-?down|immunodetection/i],
 ["patch",/patch[- ]clamp|ionworks|qpatch|patchliner|syncropatch|electrophysiolog/i],
 ["ecl",/meso scale|\bmsd\b|electrochemiluminesc|\becl\b/i],
 ["impedance",/impedance|xcelligence|rtca/i],
 ["flow",/flow cytomet|\bfacs\b|\bique\b|hypercyt/i],
 ["thermal",/thermal shift|thermal melting|melting curve|\bdsf\b|differential scanning fluorimetry|thermofluor/i],
 ["itc",/\bitc\b|isothermal titration|calorimetr/i],
 ["cell",/high-content|imaging|microscop|immunofluorescence/i],
 ["plate",/plate[- ]reader|luminesc|glo\b|-glo|fluoresc|fluorogenic|polari[sz]ation|\bfp\b|absorb|colorimetr|malachite|elisa|bret|nanoluc|luciferase|reporter|fret|transcreener|dye|ratiometric|cetsa|alphascreen|coupled|nadh|nadph|resazurin|redox|thiol-reactivity|reducing agent|europium|enzyme fragment|complementation|two-hybrid|phosphorylation assay|second-messenger|pathway-specific|activity assay|product-spike|detergent|enzyme-concentration|surface antibody|antibody detection/i]];
const instOf=t=>{      /* instruments a readout text needs; "A or B" lists count as alternatives, otherwise the first (most specific) match wins */
  const hits=INSTR.filter(([k,re])=>re.test(t)).map(x=>x[0]);
  return hits.length>1&&/\bor\b/i.test(t)?hits:hits.slice(0,1);
};
const WASHRE=/elisa|immunosorbent|filtration|wash|western|harvest/i;
function readoutTexts(r,d=0){        /* "Same readout as K1" entries use the readouts of the entry they point to */
  const t=r.readouts||"";
  if(!/^\s*same/i.test(t)||d>2) return split(t);
  const m=t.match(/\bas ([A-Za-z]{1,5}\d+)\b/i)||t.match(/\b([A-Z][A-Za-z]{0,4}\d+)\b/);
  const ref=m&&D.playbook.find(x=>x.entry_id===m[1]&&x!==r);
  if(ref) return readoutTexts(ref,d+1);
  const cl=split(r.classes);     /* "the primary assay": the primary entries of the same classes */
  return D.playbook.filter(x=>x!==r&&mainRole(x)==="primary"&&split(x.classes).some(c=>cl.includes(c))).flatMap(x=>readoutTexts(x,d+1));
}
/* The readout (technology) labels the campaign counts use, and the words that name each one in a curated readout.
   A curated readout takes the best share of every label it names. Keyword based, like INSTR.
   Kept in data/readout_labels.csv (one row per technology term in scripts/term_table.csv) and shipped in
   assay_db.json; tools/build_db.py refuses to build when the usage data carries a label with no row there.
   A pattern the browser cannot compile is skipped rather than allowed to stop the page. */
const TECH=D.readoutLabels.flatMap(([lab,p])=>{try{return [[lab,new RegExp(p,"i")]];}catch(_){console.warn("readout_labels: bad pattern for",lab);return [];}});
/* ---- methods the playbook does not describe ----
   D.classReadouts holds counts and no verdict: per function class, the methods public campaigns used and
   how many campaigns used each. Whether this playbook already covers one is decided HERE, not in the
   file, for two reasons. It depends on who is looking -- a protein in two classes is offered both
   classes' entries, so a method either of them names is already on screen -- and a stored verdict would
   be wrong the moment a readout is added to an entry, in a file measured from caches a clone does not
   have. A count does not go out of date that way.

   `sole` is the number quoted, not `campaigns`: it counts the campaigns that named this method and no
   other, so no entry's readout can already be showing them. A campaign's text often yields three
   technology labels at once, and quoting the larger number would claim as missing a great many
   campaigns the page is in fact displaying under another readout.

   Display filters are ignored on purpose. The claim is about what this playbook holds for the target,
   not about what a tick box is hiding this minute. */
function unlistedMethods(classes,stat){
  if(!D.classReadouts) return [];
  const live=classes.filter(c=>stat[c.id]&&stat[c.id].st!=="suppressed").map(c=>c.id);
  if(!live.length) return [];
  const named=new Set();
  for(const r of D.playbook){
    const cl=split(r.classes);
    if(!cl.includes("generic")&&!cl.some(c=>live.includes(c))) continue;
    for(const item of split(r.readouts)) for(const [lab,rx] of TECH) if(rx.test(item)) named.add(lab);
  }
  const best=new Map();        /* a method can be counted for two of the protein's classes: take the larger */
  for(const id of live) for(const g of (D.classReadouts[id]||[])){
    if(named.has(g.technology)) continue;
    const prev=best.get(g.technology);
    if(!prev||g.sole>prev.sole) best.set(g.technology,g);
  }
  return [...best.values()].sort((a,b)=>b.sole-a.sole||a.technology.localeCompare(b.technology));
}
function gapNote(classes,stat){
  const gaps=unlistedMethods(classes,stat);
  if(!gaps.length) return "";
  const one=gaps.length===1;
  return `<details class="papers gaps"><summary>${gaps.length} method${one?"":"s"} used on this target's function class ${one?"is":"are"} not in this playbook</summary>
    <ul>${gaps.map(g=>`<li>${esc(g.technology)} <span class="meta">${g.sole.toLocaleString()} campaign${g.sole===1?"":"s"}</span></li>`).join("")}</ul>
    <div class="meta">What published campaigns did, not a recommendation: a method is missing here because no entry has been written for it, not because it was judged unsuitable. Each count is campaigns that named that method and no other, so campaigns already shown above under a readout this playbook does list are left out.</div></details>`;
}
function readShare(text,u){       /* the usage row of the most-used technology this curated readout names */
  let best=null;
  /* Rank by rShare, the same campaign-first, paper-fallback measure that rankedReadouts sorts by and
     rPct prints. Comparing `campaigns.share` directly made a paper-only row (share null, which
     coerces to 0) lose to any row with even a 2% campaign share, and the loser was then displayed
     through the paper-aware formatter anyway. */
  for(const [lab,re] of TECH){if(!re.test(text)) continue; const x=u.reads.find(y=>y.readout===lab);
    if(x&&(!best||rShare(x)>rShare(best))) best=x;}
  return best;
}
function rankedReadouts(r){        /* curated readouts, most used for this protein first; ones with no data keep their curated order */
  const items=split(r.readouts), u=usageFor(r);
  if(!u||!u.reads.length) return items.map(t=>({t,x:null}));
  const sh=o=>o.x?rShare(o.x):-1;
  return items.map((t,i)=>({t,i,x:readShare(t,u)})).sort((a,b)=>(sh(b)-sh(a))||a.i-b.i);
}
function mostUsed(r){              /* one line on the card: the readouts used most for this assay and protein */
  const u=usageFor(r); if(!u||!u.reads.length) return "";
  const n=u.reads[0].campaigns.classifiable||0, who=u.level==="gene"?"for "+esc(S.prot):"across the "+esc(u.top.scope.id)+" class";
  const lit=u.reads.slice(0,3).some(x=>rSrc(x).from==="papers");
  return `<div class="mostused"><b>Most used ${who}:</b> ${u.reads.slice(0,3).map(x=>esc(x.readout)+" "+rPct(x)).join(" · ")}
    <span class="meta">(of ${n.toLocaleString("en-US")} campaign${n===1?"":"s"} that state this assay's readout${n<MINC?"; too few to rank reliably":""}${lit?"; shares marked “in papers” come from the published methods, where no campaign for this protein states the readout":""})</span></div>`;
}
function instNeed(r){            /* the assay can run if any ONE of these alternatives is available; readouts the app cannot classify are ignored */
  const alts=new Set();
  for(const t of readoutTexts(r)){instOf(t).forEach(k=>alts.add(k));}
  return {alts:[...alts],cell:isCell(r)};
}
function instMissing(r){
  const n=instNeed(r), miss=[];
  if(n.alts.length&&!n.alts.some(k=>S.inst.has(k))) miss.push(n.alts.map(k=>INSTL[k]).join(" or "));
  if(n.cell&&!S.inst.has("cell")) miss.push(INSTL.cell);
  return miss;
}
function kitsFor(r){return D.kits.filter(kt=>split(kt.applies_to_entries).includes(r.entry_id)).filter(kt=>{
  const sc=kt.target_scope||""; if(/^(pan-class|many)/i.test(sc)) return true;
  return new RegExp("\\b"+reEsc(S.prot)+"\\b","i").test(sc);});}   /* escaped: gene names can contain "." or "-" */
function reEsc(s){return String(s).replace(/[.*+?^${}()|[\]\\]/g,"\\$&");}

/* ---- PPI on enzymes ----
   ppi_domain matches common scaffolding domains (SH2, SH3, WD, ANK, ...), so on its own it would offer PPI assays to
   JAK2 (SH2) and every other enzyme that carries one. When an enzyme class also matched and the construct includes
   its catalytic domain, the interaction domain is not the screening interface: drop the PPI class. It comes back when
   the construct excludes the catalytic domain (MDM2 1-120, KEAP1 321-609), which is the case where it is.
   Not enzymes here, on purpose: e3_ligase (MDM2, KEAP1, VHL are screened at their substrate-binding interface),
   readers, small GTPases (effector interfaces such as RAS-RAF), transporters, receptors. */
const ENZYME_CLASSES=new Set(["protein_kinase","lipid_kinase","protease","protein_phosphatase","dna_helicase","nuclease",
  "topoisomerase","dub","epigenetic_writer","epigenetic_demethylase","epigenetic_deacetylase","histone_acetyltransferase",
  "nucleic_acid_methyltransferase","adp_ribosyltransferase","phosphodiesterase","cytochrome_p450","atpase","enzyme_other"]);
function suppressPPI(classes,stat){
  const p=stat.ppi_domain; if(!p||p.st==="outside") return;
  const enz=classes.filter(c=>ENZYME_CLASSES.has(c.id)&&stat[c.id].st!=="outside");
  if(!enz.length) return;
  const unannotated=enz.every(c=>!c.anchors.length);
  stat.ppi_domain={st:"suppressed",note:"PPI assays not offered: "+S.prot+" also matches "+enz.map(c=>c.label).join(", ")
    +(unannotated?", whose catalytic domain is not annotated, so it is assumed to be in your construct.":", and your construct includes all or part of its catalytic domain.")
    +" An interaction domain on an enzyme is rarely the screening interface. Set the construct to the interaction domain alone to see PPI assays."};
}
/* ---- dimming: one place decides it, so the cards and the "all primaries dimmed" hint cannot disagree ---- */
function dimOf(r){
  const specific=[...S.plates].filter(x=>x!=="und"), pf=platesOf(r), need=instMissing(r);
  /* An empty pf.list means the plate format is not known (no curated list, no campaign data, and
     no measured HTS level to estimate from). Not knowing is not a reason to dim an assay. */
  const plateBad=pf.list.length>0&&specific.length>0&&!specific.some(x=>pf.list.includes(x));
  return {need,plateBad,pf,dim:plateBad||need.length>0};
}
function dimHint(r,d){
  const fix=[];
  if(d.need.length) fix.push("tick "+d.need.join(" and "));
  if(d.plateBad) fix.push("add a plate format it is run in ("+d.pf.list.join(", ")+"-well)");
  return `<div class="dimnote">Every primary assay is dimmed by your setup. To use the top one, <b>${esc(r.assay_name)}</b>, ${esc(fix.join(" and "))} under <a href="#p3">3. Specify experimental setup</a>.</div>`;
}
/* ---- safety counterscreens most programs run whatever the target ----
   Pointers only: every entry named here is an existing row, and nothing changes stage, order or ratings. These rows
   are class-scoped (IC5 is ion_channel, CYP1 is cytochrome_p450), so for most proteins they are NOT in the list;
   then the entry is named as plain text rather than a link that would go nowhere. */
const SAFETY=[["IC5","cardiac ion-channel liability"],["CYP1","drug-drug interactions via CYP inhibition"]];
function safetyNote(shownIds){
  const items=SAFETY.map(([id,why])=>{
    const r=D.playbook.find(x=>x.entry_id===id); if(!r) return null;
    const name=esc(r.assay_name)+" <span class='meta' style='display:inline'>["+id+"]</span>";
    return (shownIds.has(id)?`<a href="#a-${id}">${name}</a>`:name)+" &mdash; "+esc(why);
  }).filter(Boolean);
  if(!items.length) return "";
  return `<div class="safety"><b>Also usually run, whatever the target:</b><br>${items.join("<br>")}
    <span class="meta">Standard liability screens for a small-molecule program, listed here as a reminder; they are not specific to ${esc(S.prot)} and are not part of the counts above. An entry without a link is not in the list above, usually because it belongs to another function class.</span></div>`;
}
function render(){
  writeHash();   /* every state change reaches here, so this is the one place the address bar is kept in step */
  const ready=S.stage>=3;
  /* The browse list stands in for the welcome panel, never for a result: choosing a protein closes
     it, so the page cannot show the catalogue and the recommendations at the same time and leave a
     reader wondering which one answers their question. */
  const browsing=S.browse&&!ready;
  $("browse").hidden=!browsing;
  $("welcome").hidden=ready||browsing; $("results").hidden=!ready; $("p2").hidden=!ready; $("p3").hidden=!ready;
  if(browsing&&!$("browsebody").children.length) renderBrowse();
  if(!ready) return;
  const P=D.proteins[S.prot], classes=protClasses(P);
  const stat={}; classes.forEach(c=>stat[c.id]=classStatus(c));
  suppressPPI(classes,stat);
  const full = S.start===1&&S.end===P.len;
  $("summary").innerHTML = (S.examples?`<div class="exbanner">Usage percentages marked "example" are placeholder numbers for this demo, not real data.</div>`:"")
    /* own class: .exbanner is shared with the example-data and small-sample notices, and this one
       reports a failure rather than a property of the data */
    +(S.usageMissing.length?`<div class="exbanner loaderr">Usage numbers for ${esc(S.usageMissing.join(", "))} could not be loaded, so occurrence percentages are missing rather than zero. Look the protein up again to retry.</div>`:"")+`<div><h2>${esc(S.prot)} <span class="meta">${P.acc}</span><a href="https://www.uniprot.org/uniprotkb/${P.acc}/entry" target="_blank" rel="noopener">UniProt ↗</a></h2><div>${esc(P.name)}, ${P.len} residues</div>
   <div class="meta">Construct ${S.start}-${S.end}${full?" (full length)":""} · ${S.effect} · UniProt: ${P.kw} keywords, ${P.go} GO functions, ${P.pdb} PDB entries${P.live?" · fetched live from UniProt":" · built-in example copy"}</div>
   ${evidenceLine()}</div>
   <div class="cls">${classes.map(c=>`<div class="${stat[c.id].st}"><b>${esc(c.label)}</b> <span style="color:var(--muted)">${esc(stat[c.id].note)}</span></div>`).join("")}</div>`;
  const chosen=[],dropped=[],notapp=[];
  for(const r of D.playbook){
    const cl=split(r.classes).filter(c=>stat[c]&&stat[c].st!=="suppressed"); if(!cl.length) continue;
    const sts=cl.map(c=>stat[c].st);
    const level=sts.includes("applies")?"applies":sts.includes("partial")?"partial":null;
    if(!level){dropped.push(r);continue}
    if(r.effect&&r.effect!=="both"&&r.effect!==S.effect){notapp.push(r);continue}
    if(!S.cats.has(r.assay_category)) continue;
    if(!S.scope.has(isCell(r)?"cell":"free")) continue;
    if(!S.avail.has(kitsFor(r).length?"kit":"method")) continue;
    chosen.push({r,level,cl});
  }
  const sc=x=>{const u=usageFor(x.r);return u?u.top.standardness.score:-1};
  const stageMax={};                       /* highest occurrence per stage, for relevance() scaling */
  chosen.forEach(x=>{const k=mainRole(x.r);stageMax[k]=Math.max(stageMax[k]||0,occurrence(x.r));});
  const rel=x=>relevance(x.r,stageMax[mainRole(x.r)]);
  const byOrder=S.sort==='relevance'?(a,b)=>(isGeneric(a.r)-isGeneric(b.r))||(rel(b)-rel(a))
               :S.sort==='standard'?(a,b)=>sc(b)-sc(a):()=>0;
  chosen.sort((a,b)=>ROLES.findIndex(x=>x[0]===mainRole(a.r))-ROLES.findIndex(x=>x[0]===mainRole(b.r))||byOrder(a,b)||pnum(a.r)-pnum(b.r));
  const tally={gene:0,class:0,any:0,none:0};
  chosen.forEach(x=>{const u=usageFor(x.r);if(!u)tally.none++;else if(u.effect==="any")tally.any++;else tally[u.level]++;});
  const eNote=(tally.gene+tally.class+tally.any+tally.none)===0?"":
    /* "yet" is true of the degradation and ternary-complex assays, which carry evidence labels and
       have simply matched nothing so far. It is not true of the rescue counterscreen, which carries
       none and so can never carry a count -- see countable(). */
    S.effect==="degradation"?`<div class="meta">Campaign records do not label degradation, so usage shares here pool all directions. The degradation and ternary-complex assays have no campaign counts yet; the rescue counterscreen has no target function to count.</div>`:
    tally.gene>0?`<div class="meta">${esc(S.prot)}: ${tally.gene} assays have ${S.effect}-specific usage data for this protein${tally.class?`, ${tally.class} fall back to the whole function class`:""}${tally.any?`, ${tally.any} only have data pooled over all directions`:""}.</div>`:
    `<div class="exbanner">Few or no ${S.effect} campaigns were found for ${esc(S.prot)}, so usage shares come from the wider function class${tally.any?" or are pooled over all directions":""}. Treat function occurrence as a rough guide here (look for the ⚠ mark).</div>`;
  $("summary").insertAdjacentHTML("beforeend",eNote);
  $("summary").insertAdjacentHTML("beforeend",gapNote(classes,stat));
  $("flow").innerHTML = ROLES.map(([k,n,d])=>{const g=chosen.filter(x=>mainRole(x.r)===k);return `<a href="#sec-${k}"><b>${n}</b><span>${g.length}</span><small>${d}</small></a>`}).join("");
  const sel=[...S.plates];
  const eq=[], has=k=>S.inst.has(k), anyHand=["multi","disp","nano","handler"].some(has);
  if(!anyHand) eq.push("Tick the liquid-handling equipment you have to get notes on which plate formats it can support.");
  else{
    if(sel.includes("1536")&&!(has("nano")&&(has("disp")||has("handler")))) eq.push("1536-well work normally needs a nanoliter compound transfer device (acoustic, non-contact or pin tool) and a bulk reagent dispenser. One or both are not ticked.");
    if(sel.includes("384")&&!(has("disp")||has("handler")||has("nano"))) eq.push("384-well work with pipettes only is possible but slow and error-prone; a bulk dispenser or liquid handler is usually used.");
    if(sel.includes("96")&&sel.length===1&&has("handler")&&!has("multi")) eq.push("96-well work does not need automation; your liquid handler is not a limit here.");
  }
  $("eqnote").hidden=!eq.length;$("eqnote").innerHTML=eq.map(esc).join("<br>");
  let html="";
  const shownIds=new Set(chosen.map(x=>x.r.entry_id));   /* which safety rows are on the page, so a link has a target */
  for(const [k,n,d] of ROLES){
    const g=chosen.filter(x=>mainRole(x.r)===k);
    html+=`<div class="sect" id="sec-${k}"><h2>${n} assays (${g.length})</h2><p>${d}</p></div>`;
    if(!g.length) html+=`<div class="dropped">None for this protein with the current filters.</div>`;
    else if(k==="primary"){const d0=dimOf(g[0].r); if(d0.dim&&g.every(x=>dimOf(x.r).dim)) html+=dimHint(g[0].r,d0);}
    for(const {r,level} of g){
      const kits=kitsFor(r), pf=platesOf(r);
      const open=S.open.has(r.entry_id), inplan=S.plan.has(r.entry_id), draft=/draft/i.test(r.status);
      const specific=sel.filter(x=>x!=="und");
      const di=dimOf(r), need=di.need, dim=di.dim;
      const washNote=WASHRE.test(r.readouts||"")&&!has("washer");
      const dois=split(r.sources_doi);
      html+=`<article class="card ${inplan?"inplan":""} ${dim?"dim":""}" id="a-${r.entry_id}">
        <header><div class="tt"><h3>${esc(r.assay_name)} <span class="meta">[${r.entry_id}]</span></h3>
          <div class="pills"><span class="pill">${CATS[r.assay_category]||r.assay_category}</span>${isCell(r)?'<span class="pill cell">cell-based</span>':'<span class="pill cell" style="background:var(--surface2);color:var(--muted)">cell-free</span>'}
          <span class="pill pri">${esc(r.development_priority)}</span>${level==="partial"?'<span class="pill draft">domain only partly in construct</span>':""}
          ${draft?'<span class="pill draft">draft</span>':""}${kits.length?`<span class="pill avail">${kits.length} vendor option${kits.length>1?"s":""}</span>`:""}
          <span class="pill">${pf.list.length?`${pf.list.join(" · ")}-well${pf.src==="est"?" (est.)":pf.src==="data"?" (from data)":""}`:"plate format not known"}</span>${pf.list.length&&specific.length>0&&!specific.some(x=>pf.list.includes(x))?'<span class="pill draft">not typical for your plate format</span>':""}${need.length?`<span class="pill draft">needs: ${esc(need.join(" and "))}</span>`:""}${washNote?'<span class="pill">wash steps (by hand without a plate washer)</span>':""}</div></div>
          <div class="meters">${stdMeter(r)}${htsMeter(r)}</div></header>
        <div class="always">${esc(r.measures)}${mostUsed(r)}</div>
        ${open?`<div class="body"><dl class="dl">
          <dt>Why use it</dt><dd>${esc(r.rationale)}</dd>
          <dt>Readouts</dt><dd>${(()=>{const rr=rankedReadouts(r),u=usageFor(r);return rr.map(o=>esc(o.t)+(o.x?` <span class="meta">(${rPct(o.x)})</span>`:"")).join(" · ")
            +(rr.some(o=>o.x)?`<div class="meta">Most used first, with the share of campaigns using it (${esc(basis(u))}). Readouts without a share have no usage data and keep the curated order.</div>`:"")})()}</dd>
          <dt>Typical conditions</dt><dd>${esc(r.conditions)}</dd>
          ${(()=>{const c=condFor(r);if(!c.length)return "";return `<dt>Reported by campaigns</dt><dd><div class="ubreak" style="grid-template-columns:120px minmax(0,1fr)">${c.map(x=>`<span>${CLABEL[x.k]}</span><span>${condText(x.u)} <span class="meta">n=${x.u.n_stating}${x.lvl==="class"?", class-wide":""}</span></span>`).join("")}</div><div class="meta">Values stated in public assay texts (first value stated per campaign; n = campaigns that state it, out of ${c[0].u.n_using} for this assay type). Use as a starting point; the curated text above is the reviewed recommendation.</div></dd>`})()}
          <dt>Reagents</dt><dd>${esc(r.reagents)}</dd>
          ${(()=>{const s=split(r.systems);return s.length?`<dt>Systems used</dt><dd>${s.map(esc).join(" · ")}<div class="meta">The biological preparation this assay is run in, from methods sections rather than campaign data. Campaign descriptions almost never state it, so this is sparse by nature: absence here means nobody recorded it, not that any cell line will do.</div></dd>`:""})()}
          ${countable(r)?"":`<dt>Function occurrence</dt><dd>Campaign counts do not apply to this assay. ${r.role==="counterscreen"?"A counterscreen is defined by what it rules out, so no target function describes it":"It characterises how a compound works rather than which target function it acts on, so no target function describes it"}, and the occurrence numbers on this page are built by matching target functions. The absence of a number here is a property of the assay, not a gap in the database, and no amount of further campaign data would change it.</dd>`}
          ${(()=>{const u=usageFor(r);if(!u||u.top.standardness.score==null)return "";const t=u.top;return `<dt>Function occurrence</dt><dd>${pct(t.campaigns.share)} of ${t.campaigns.classifiable} HTS campaigns with a determinable assay type measured the function this assay measures (${t.campaigns.using} did; ${t.campaigns.total} found in total)${t.literature.total?`; ${pct(t.literature.share)} of ${t.literature.total} papers`:""}. Weighted score ${pct(t.standardness.score)} = <b>${t.standardness.level.replace("_"," ")}</b>. Counts are for ${esc(basis(u))}.${t.is_example?" <b>EXAMPLE NUMBERS, not real data.</b>":""}${u.reads.length?`<div class="ubreak">${u.reads.map(x=>`<span>${esc(x.readout)}</span><div class="sbar"><i class="${rSrc(x).from==="papers"?"lit":""}" style="width:${pct(rSrc(x).v)}"></i></div><span>${rPct(x)}</span>`).join("")}</div><div class="meta">Readout shares are of the ${u.reads[0].campaigns.classifiable} campaigns using this assay that state the readout of this measurement (a readout used for another assay in the same paper is not counted). Selectivity panels that tested 20 or more proteins are left out, because their readout is the panel provider's platform.${u.reads.some(x=>rSrc(x).from==="papers")?" A share marked “in papers” is of the open-access papers mined for this protein, shown because no campaign for it states that readout; its bar is outlined rather than filled.":""}</div>`:""}</dd>`})()}<dt>Plate formats</dt><dd>${pf.list.join(", ")}-well${pf.src==="est"?" <span class='meta'>(estimated from the HTS suitability rating; no plate data for this group)</span>":pf.src==="data"?" <span class='meta'>(formats used by at least "+pct(PLATE_SHARE)+" of campaigns that state one)</span>":" <span class='meta'>(curated)</span>"}${(()=>{const u=usageFor(r);if(!u||!u.plates.length)return "";const n=u.plates[0].campaigns.classifiable;return `<div class="ubreak">${u.plates.map(x=>`<span>${PLABEL[x.plate]||esc(x.plate)}</span><div class="sbar"><i style="width:${pct(x.campaigns.share)}"></i></div><span>${pct(x.campaigns.share)}</span>`).join("")}</div><div class="meta">Of ${n} campaigns whose text states a plate format${n<MINP?" (too few to rely on)":""}; a campaign can state more than one. ${esc(basis(u))}.</div>`})()}</dd>
          <dt>Instruments</dt><dd>${instNeed(r).alts.length?"Readouts here need "+instNeed(r).alts.map(a=>INSTL[a]).join(" or ")+" (any one is enough).":"No special instrument beyond basic lab equipment."}${need.length?" <b>Not covered by your selection.</b>":""}</dd>
          ${QC[r.qc_metric]?`<dt>Quality target</dt><dd>${esc(QC[r.qc_metric][0])}${agmLink(QC[r.qc_metric][1])}</dd>`:""}
          ${r.dmso_pct?`<dt>DMSO</dt><dd>${esc(dmsoTxt(r.dmso_pct))} <span class="meta">(curated starting point; confirm with your own ${isCell(r)?"cells":"protein"} and readout)</span></dd>`:""}
          ${(()=>{const k=split(r.interference).filter(x=>INTF[x]);return k.length?`<dt>Compound interference</dt><dd>${k.map(x=>`<div>${esc(INTF[x][0])}${agmLink(INTF[x][1])}</div>`).join("")}</dd>`:""})()}
          ${r.rating_notes?`<dt>Rating notes</dt><dd>${esc(r.rating_notes)}</dd>`:""}
          <dt>Sources</dt><dd>${dois.length?dois.map(d=>{const s=srcLink(d);return `<a class="btn small" href="${esc(s.url)}" target="_blank" rel="noopener">${s.label} ↗ ${esc(s.text)}</a>`;}).join(" "):"<span class='meta'>none recorded yet</span>"}</dd>
          <dt>Review status</dt><dd>${esc(r.status)}</dd>
          ${r.learn_more_url?`<dt>Learn more</dt><dd><a class="btn small" href="${esc(r.learn_more_url)}" target="_blank" rel="noopener">How this assay works ↗</a></dd>`:""}</dl>
          <div class="kits"><h4>Vendor options</h4>${kits.length?kits.map(kt=>`<div class="kit"><b>${esc(kt.vendor)}</b>: ${esc(kt.product)}${kt.product_code&&kt.product_code!=="see vendor"?` <span class="meta">(${/\d/.test(kt.product_code)?"catalog no. and pack size as listed: ":""}${esc(kt.product_code)})</span>`:""}<br><span class="meta">${esc(kt.target_scope)} · ${esc(kt.format)}</span>
            ${kt.status==="unverified"?' <span class="u">UNVERIFIED (user-reported)</span>':""}${kt.url?`<br><a href="${esc(kt.url)}" target="_blank" rel="noopener">vendor page ↗</a>`:""}</div>`).join(""):'<div class="kit">No vendor option recorded yet for this assay.</div>'}</div></div>`:""}
        <div class="actions"><button class="btn" data-open="${r.entry_id}">${open?"Hide details":"Show details"}</button>
          <button class="btn ${inplan?"":"primary"}" data-plan="${r.entry_id}">${inplan?"Remove from plan":"Add to my plan"}</button></div>
      </article>`;
    }
    if(k==="counterscreen") html+=safetyNote(shownIds);   /* after the cards: the protein's own counterscreens read first */
  }
  if(notapp.length) html+=`<div class="dropped"><b>Not relevant when you want ${esc(S.effect)}:</b><br>${notapp.map(r=>esc(r.assay_name)+" ["+r.entry_id+"]").join("<br>")}</div>`;
  if(dropped.length) html+=`<div class="dropped"><b>Dropped because the domain is outside your construct:</b><br>${dropped.map(r=>esc(r.assay_name)+" ["+r.entry_id+"]").join("<br>")}</div>`;
  $("out").innerHTML=html;
  toolCompounds();              /* a reagent you can order comes before provenance you can read */
  minedPapers(shownIds);        /* after the cards, so an assay named by a paper can be linked to its card */
}
/* The Chemical Probes Portal's expert-reviewed probes for this protein.

   This answers the question every assay card leaves open: each one's reagents end with a generic
   "control inhibitor", and this names a specific compound for the specific protein on screen.

   The ratings, mechanisms and potencies are the Portal's, not ours. They change nothing about the
   assays listed, their ratings or the percentages above. Attribution is rendered here rather than
   only in the README because this is republished third-party data under CC BY-SA 4.0, and the
   person reading the rating is the one who needs to know whose rating it is. */
function toolCompounds(){
  const all=PBY[S.prot]||[];
  if(!all.length) return;
  /* A probe with no mechanism direction (the Portal's Modulator and Other) is shown whatever the
     user picked, rather than being filed under a direction the Portal did not claim. */
  const ps=all.filter(p=>!p.effect||p.effect===S.effect);
  if(!ps.length){
    $("summary").insertAdjacentHTML("beforeend",
      `<div class="meta">The Chemical Probes Portal lists ${all.length} reviewed probe${all.length>1?"s":""} for ${esc(S.prot)}, but none for ${esc(S.effect)}.</div>`);
    return;
  }
  const rate=(v,what)=>v==null?"":`<span class="stars">${v.toFixed(1)}</span><span class="meta"> of 4 ${what}</span>`;
  const items=ps.map(p=>{
    const scores=[rate(p.rating_cell,"in cells"),rate(p.rating_organism,"in organisms")].filter(Boolean);
    const flags=[p.pains?`<span class="flag" title="The Portal flags this compound's structure as a frequent hitter (PAINS).">PAINS</span>`:"",
                 p.toxicophore?`<span class="flag" title="The Portal flags a structural alert for toxicity.">toxicophore</span>`:""].join("");
    /* `Potency in cells` names the measure for the cell potency, not the biochemical one, so it is
       shown against potency_cells. */
    const bits=[p.mechanism?esc(p.mechanism):"",p.target?esc(p.target):"",
                p.potency?esc(p.potency):"",
                p.potency_cells?esc(p.potency_cells)+(p.potency_measure?" "+esc(p.potency_measure):"")+" in cells":""].filter(Boolean);
    /* 258 of 584 control compounds are a bare canSAR identifier rather than a name, so say which
       it is instead of presenting an opaque number as if it were a compound you could order. */
    const ctl=p.control?(/^canSAR\d+$/i.test(p.control)
        ? `Inactive analogue: <span class="meta">canSAR compound ${esc(p.control.replace(/^canSAR/i,""))} (no name given)</span>`
        : `Inactive analogue: ${esc(p.control)}`):"";
    return `<li><a href="${esc(p.url)}" target="_blank" rel="noopener">${esc(p.name||p.id)}</a>
      ${scores.length?scores.join(`<span class="meta"> · </span>`):`<span class="unrated">not yet rated</span>`}${flags}
      ${bits.length?`<div class="meta">${bits.join(" · ")}</div>`:""}
      ${p.potency_assay?`<div class="meta">Measured by: ${esc(p.potency_assay)}</div>`:""}
      ${ctl?`<div class="ent">${ctl}</div>`:""}</li>`;
  }).join("");
  const src=(D.cfg.attribution||[]).find(a=>a.covers==="probes");
  const credit=src?`<div class="attrib">Probe data from <a href="${esc(src.url)}" target="_blank" rel="noopener">${esc(src.name)} ↗</a>, used under <a href="${esc(src.licence_url)}" target="_blank" rel="noopener">${esc(src.licence)} ↗</a>. Please cite <a href="${esc(src.citation_url)}" target="_blank" rel="noopener">${esc(src.citation)} ↗</a>.</div>`:"";
  const hidden=all.length-ps.length;
  $("summary").insertAdjacentHTML("beforeend",
    `<details class="papers probes"${S.probesOpen?" open":""}><summary>Chemical probes for ${esc(S.prot)} (${ps.length})</summary>
      <div class="meta">Compounds reviewed by the Chemical Probes Portal's expert panel as chemical probes for ${esc(S.prot)}, best rated first. The 0-4 score is <b>their reviewers' rating, not ours</b>: 4 means the panel considers it a well-characterised probe at a stated concentration. Use one as the reference inhibitor an assay's reagents call for, and its inactive analogue as the counterscreen control. None of this changes the assays listed, their ratings or the percentages above.${hidden?` ${hidden} further probe${hidden>1?"s":""} for ${esc(S.prot)} ${hidden>1?"are":"is"} not shown because ${hidden>1?"their mechanisms are":"its mechanism is"} not ${esc(S.effect)}.`:""} A protein with no probes here has none reviewed by the Portal, which says nothing about compounds in the literature.</div>
      <ol>${items}</ol>${credit}</details>`);
  const el=$("summary").querySelector("details.probes");
  if(el) el.ontoggle=()=>{S.probesOpen=el.open};      /* survives the next render */
}
/* The papers the literature crawl read for this protein, with a link to each.

   Provenance, not curation. The assay types are what was extracted from a paper's methods; they
   have not been through review, and they change nothing about the lists, ratings or percentages on
   the page. Only proteins the crawl has covered have any, so the block is absent for most. */
function minedPapers(shownIds){
  const ps=D.papers[S.prot]||[];
  if(!ps.length) return;
  const entry=id=>{
    const r=D.playbook.find(x=>x.entry_id===id);
    const name=esc(r?r.assay_name:id)+` <span class="meta" style="display:inline">[${esc(id)}]</span>`;
    return shownIds.has(id)?`<a href="#a-${esc(id)}">${name}</a>`:name;
  };
  const items=ps.map(p=>{
    /* The title already links to the full text, so the PMCID is shown as the identifier it is and
       not as a second link to the same page. The DOI is the only other link. */
    const bits=[p.journal?esc(p.journal):"",p.year?esc(p.year):"",esc(p.pmcid),
                p.doi?`<a href="${esc(srcLink(p.doi).url)}" target="_blank" rel="noopener">doi:${esc(p.doi)} ↗</a>`:""].filter(Boolean);
    return `<li><a href="${esc(p.url)}" target="_blank" rel="noopener">${esc(p.title||p.pmcid)}</a>
      <div class="meta">${bits.join(" · ")}</div>
      <div class="ent">${p.entries.length?"Assays read from it: "+p.entries.map(entry).join(", ")
        :'<span class="meta">An assay was read from it, but no playbook entry covers that function yet.</span>'}</div></li>`;
  }).join("");
  $("summary").insertAdjacentHTML("beforeend",
    `<details class="papers"${S.papersOpen?" open":""}><summary>Papers read for ${esc(S.prot)} (${ps.length})</summary>
      <div class="meta">Open-access papers whose methods were read for ${esc(S.prot)} in our literature crawl, newest first. What an assay was read as is extracted from the paper, not reviewed curation: it does not affect the assays listed, their ratings or the percentages above. Proteins the crawl has not reached have no papers here, which says nothing about the literature on them.</div>
      <ol>${items}</ol></details>`);
  /* :not(.probes) because the probes block above is also a details.papers and comes first. */
  const el=$("summary").querySelector("details.papers:not(.probes)");
  if(el) el.ontoggle=()=>{S.papersOpen=el.open};      /* survives the next render */
}
/* ---- the whole playbook, with no protein chosen ----
   Everything here is a property of the entry itself. Nothing is filtered, nothing is ordered by
   relevance and nothing is dimmed, because all three need a protein, and a list that looked like
   the real answer with its numbers missing would be worse than no list. The one measured figure
   shown is HTS suitability, which is counted per entry from public screening deposits and does not
   depend on the target (see screening_block in tools/build_db.py).

   Roles come from the entry's own `role` field rather than mainRole(), which re-files G7 under
   Confirmation for a lab with no LC-MS: that is advice for a lab, and this view is a catalogue. */
const declaredRole = r => (split(String(r.role||"").replace(/ or /g,";"))[0]||"primary").toLowerCase();
/* Every kit that lists the entry, including the ones scoped to particular targets. kitsFor() is the
   protein-aware version and cannot run here -- it builds a RegExp from S.prot, which is null. */
const allKitsFor = r => D.kits.filter(kt=>split(kt.applies_to_entries).includes(r.entry_id));
const classLabel = id => {const c=D.function_classes.find(x=>x.class_id===id);return c?c.label:id};
function renderBrowse(){
  const rows=D.playbook;
  $("browsecount").textContent=`${rows.length} assay types`;
  const withLevel=rows.filter(r=>D.screening[r.entry_id]).length;
  $("browsenote").innerHTML=`This is everything in the database, not a recommendation: no protein is `
    +`chosen, so there are no occurrence percentages, no plate-format warnings and nothing is ruled `
    +`in or out. Look up a target to get those. HTS suitability is shown where it has been measured `
    +`(${withLevel} of ${rows.length} entries), because it is counted per assay type and does not `
    +`depend on the protein.`;
  let html="";
  for(const [k,n,d] of ROLES){
    const g=rows.filter(r=>declaredRole(r)===k);
    html+=`<div class="bgroup"><h3>${n} (${g.length})</h3><p>${d}</p></div>`;
    for(const r of g.slice().sort((a,b)=>pnum(a)-pnum(b)||a.entry_id.localeCompare(b.entry_id))){
      const kits=allKitsFor(r), pf=platesOf(r), s=D.screening[r.entry_id];
      const cl=split(r.classes), scoped=kits.filter(kt=>!/^(pan-class|many)/i.test(kt.target_scope||""));
      const reads=split(r.readouts);
      html+=`<details class="brow" id="b-${r.entry_id}">
        <summary><span class="bname">${esc(r.assay_name)}</span><span class="bid">[${r.entry_id}]</span>
          <span class="btags"><span>${CATS[r.assay_category]||esc(r.assay_category)}</span>
          <span>${isCell(r)?"cell-based":"cell-free"}</span>
          <span>${esc(r.development_priority)}</span>
          <span>${pf.list.length?`${pf.list.join(" · ")}-well${pf.src==="curated"?"":" (est.)"}`:"plate format not known"}</span>
          ${s?`<span>HTS ${LVL[s.level]||esc(s.level)}</span>`:`<span>HTS not measured</span>`}
          ${kits.length?`<span>${kits.length} vendor option${kits.length>1?"s":""}</span>`:`<span>no kit recorded</span>`}</span>
        </summary>
        <div class="bbody"><dl>
          <dt>Measures</dt><dd>${esc(r.measures)}</dd>
          <dt>Why use it</dt><dd>${esc(r.rationale)}</dd>
          <dt>Readouts</dt><dd>${reads.length?reads.map(esc).join(" · "):"none recorded"}</dd>
          <dt>Applies to</dt><dd>${cl.length?cl.map(c=>esc(classLabel(c))).join(" · "):"no class recorded"}</dd>
          ${s?`<dt>HTS suitability</dt><dd>${LVL[s.level]||esc(s.level)} — ${s.n_screening.toLocaleString("en-US")} of ${s.n_records.toLocaleString("en-US")} public assay records were primary screens</dd>`:""}
          ${kits.length?`<dt>Vendor options</dt><dd>${kits.length} listed${scoped.length?`, ${scoped.length} scoped to particular targets`:""}. Look a target up to see which apply to it.</dd>`:""}
        </dl></div></details>`;
    }
  }
  $("browsebody").innerHTML=html;
}
function renderPlan(){
  const rows=D.playbook.filter(r=>S.plan.has(r.entry_id));
  $("cartn").textContent=rows.length; $("cartn").classList.toggle("zero",!rows.length);
  $("empty").hidden=rows.length>0; $("plantext").hidden=!rows.length; $("pacts").hidden=!rows.length;
  rows.sort((a,b)=>ROLES.findIndex(x=>x[0]===mainRole(a))-ROLES.findIndex(x=>x[0]===mainRole(b))||pnum(a)-pnum(b));
  $("planlist").innerHTML=rows.map(r=>`<li><b>${esc(r.assay_name)}</b> <span class="meta">${mainRole(r)} · ${esc(r.development_priority)}</span> <button class="btn small" data-rm="${r.entry_id}">Remove</button></li>`).join("");
  $("plantext").value=`Assay plan for ${S.prot}, construct ${S.start}-${S.end}, ${S.effect||""}\n`+rows.map((r,i)=>`${i+1}. [${mainRole(r)}] ${r.assay_name} (${r.development_priority}); readouts: ${rankedReadouts(r).map(o=>o.t).join(", ")}`).join("\n");
}

/* ---- range with grab handles ---- */
function niceStep(L){for(const s of [10,20,25,50,100,200,250,500,1000]) if(L/s<=10) return s; return 1000;}
function drawRange(){
  const P=D.proteins[S.prot],L=P.len,pc=x=>(x-1)/Math.max(1,L-1)*100,step=niceStep(L);
  let h=`<div class="rbar"></div>`+P.domains.map(d=>`<div class="rdom" style="left:${pc(d.s)}%;width:${(d.e-d.s)/Math.max(1,L-1)*100}%" title="${esc(d.name)} ${d.s}-${d.e}"></div>`).join("");
  h+=`<div class="rsel" style="left:${pc(S.start)}%;width:${(S.end-S.start)/Math.max(1,L-1)*100}%"></div>`;
  for(let v=0;v<=L;v+=step/2){const x=Math.max(1,v);const major=v%step===0;h+=`<div class="tick ${major?"":"mid"}" style="left:${pc(x)}%"></div>`+(major&&v>0&&pc(x)<92?`<div class="tlab" style="left:${pc(x)}%">${v}</div>`:"")}
  h+=`<div class="tlab" style="left:0%;transform:none">1</div><div class="tlab" style="left:100%;transform:translateX(-100%)">${L}</div>`;
  h+=`<div class="grip" id="gs" tabindex="0" role="slider" aria-label="Construct start" aria-valuemin="1" aria-valuemax="${L}" aria-valuenow="${S.start}" style="left:${pc(S.start)}%"><span>${S.start}</span></div>`;
  h+=`<div class="grip" id="ge" tabindex="0" role="slider" aria-label="Construct end" aria-valuemin="1" aria-valuemax="${L}" aria-valuenow="${S.end}" style="left:${pc(S.end)}%"><span style="transform:translateX(-30%)">${S.end}</span></div>`;
  $("rng").innerHTML=h;
  $("dlabel").textContent=P.domains.length?"Annotated domains: "+P.domains.map(d=>d.name+" "+d.s+"-"+d.e).join(", "):"No functional domains annotated in UniProt";
}
let drag=null;
function posToRes(ev){const r=$("rng").getBoundingClientRect(),L=D.proteins[S.prot].len;return Math.round(1+Math.min(1,Math.max(0,(ev.clientX-r.left)/r.width))*(L-1));}
$("rng").addEventListener("pointerdown",e=>{
  const g=e.target.closest(".grip");let w=g?g.id:null;
  if(!w){const v=posToRes(e);w=Math.abs(v-S.start)<=Math.abs(v-S.end)?"gs":"ge";}
  drag=w;$("rng").setPointerCapture(e.pointerId);moveTo(e);});
$("rng").addEventListener("pointermove",e=>{if(drag)moveTo(e)});
$("rng").addEventListener("pointerup",()=>{drag=null});
function moveTo(e){const v=posToRes(e);if(drag==="gs")setRange(Math.min(v,S.end),S.end);else setRange(S.start,Math.max(v,S.start));}
$("rng").addEventListener("keydown",e=>{const g=e.target.closest(".grip");if(!g)return;const d={ArrowLeft:-1,ArrowRight:1}[e.key];if(!d)return;e.preventDefault();const k=(e.shiftKey?10:1)*d;
  if(g.id==="gs")setRange(Math.min(S.start+k,S.end),S.end);else setRange(S.start,Math.max(S.end+k,S.start));$(g.id).focus();});
function syncInputs(){$("cs").value=S.start;$("ce").value=S.end;$("cs").max=$("ce").max=D.proteins[S.prot].len;}
function setRange(s,e){const L=D.proteins[S.prot].len;s=Math.max(1,Math.min(L,Math.round(+s)||1));e=Math.max(1,Math.min(L,Math.round(+e)||L));if(s>e)[s,e]=[e,s];S.start=s;S.end=e;syncInputs();drawRange();if(S.stage>=3)render();renderPlan();}

/* ---- guided steps ---- */
async function setProt(p){
  S.prot=p;const P=D.proteins[p];S.start=1;S.end=P.len;
  S.plan=new Set([...S.plan]);
  $("presets").innerHTML=`<button class="tag" data-g="cat" aria-pressed="true" data-pre="1-${P.len}">Full length</button>`+P.domains.map(d=>`<button class="tag" data-g="cat" aria-pressed="true" data-pre="${d.s}-${d.e}">${esc(d.name)} ${d.s}-${d.e}</button>`).join("");
  syncInputs();drawRange();
  if(S.stage<1){S.stage=1;$("sb2").hidden=false;$("hint").innerHTML="<b>Step 1 of 3 done</b>Protein chosen. Continue below.";}
  /* The usage rows for this protein are fetched here, before the first draw, so a card never paints
     its occurrence meter from data that is still arriving. protClasses() needs S.prot and S.effect,
     both set by now. Every later render() is driven by a toggle and needs no further fetch: one
     shard holds every effect, readout and plate row for its scope. */
  await ensureUsage(p);
  render();renderPlan();
}
/* ---- live UniProt lookup ---- */
const ANCHOR_TYPES=new Set(["Domain","Region","Repeat","Motif","Zinc finger","Topological domain","DNA binding"]);
const SHOW_DOMAIN_TYPES=new Set(["Domain","Zinc finger","DNA binding"]);   /* plus every class anchor of any type (see buildProtein) */
const normT=t=>String(t).toLowerCase().replace(/[^a-z0-9]+/g," ").trim();
const wordIn=(p,t)=>new RegExp("(?<![a-z0-9])"+p.replace(/[.*+?^${}()|[\]\\]/g,"\\$&")+"(?![a-z0-9])").test(t);
const ACC=/^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$/;
const cache={};
async function getJson(url){const r=await fetch(url,{headers:{Accept:"application/json"}});if(!r.ok)throw new Error("UniProt answered "+r.status);return r.json();}
const primaryGene=r=>((((r.genes||[])[0]||{}).geneName)||{}).value||"";
async function resolveAccession(q){
  q=q.trim();if(ACC.test(q.toUpperCase()))return q.toUpperCase();
  /* `gene_exact` matches a protein's synonyms as well as its primary name, and UniProt's relevance
     order does not put the protein actually called `q` first, so taking size=1 loaded the wrong
     protein for 12 of 20 symbols tested: HTT gave SLC6A4, KLK3 gave plasma kallikrein, ATR gave
     SERPINA2. Ask for several and prefer the entry whose PRIMARY gene name is the symbol typed;
     fall back to the first only when the symbol really is nobody's primary name (an old alias). */
  for(const qq of ["gene_exact:"+q+" AND organism_id:9606 AND reviewed:true","gene:"+q+" AND organism_id:9606 AND reviewed:true"]){
    const d=await getJson("https://rest.uniprot.org/uniprotkb/search?query="+encodeURIComponent(qq)+"&format=json&size=10&fields=accession,gene_primary");
    const rs=d.results||[];if(!rs.length)continue;
    return (rs.find(r=>primaryGene(r).toUpperCase()===q.toUpperCase())||rs[0]).primaryAccession;}
  return null;
}
function findValues(o,key,out=[]){if(Array.isArray(o))o.forEach(x=>findValues(x,key,out));else if(o&&typeof o==="object")for(const[k,v]of Object.entries(o)){if(k===key&&Array.isArray(v))v.forEach(x=>x&&x.value&&out.push(x.value));else findValues(v,key,out);}return out;}
function summarize(e){
  const gene=((e.genes||[])[0]||{}).geneName?.value||"";
  const ecs=[...new Set(findValues(e.proteinDescription||{},"ecNumbers"))];
  const keywords=(e.keywords||[]).map(k=>k.name||"");
  const go=[],pdb=new Set();
  for(const ref of e.uniProtKBCrossReferences||[]){const pr={};(ref.properties||[]).forEach(p=>pr[p.key]=p.value);
    if(ref.database==="GO"&&(pr.GoTerm||"").startsWith("F:"))go.push(pr.GoTerm.slice(2));
    if(ref.database==="PDB")pdb.add(ref.id);}
  const features=[];
  for(const f of e.features||[]){if(!ANCHOR_TYPES.has(f.type))continue;const s=parseInt(f.location?.start?.value),en=parseInt(f.location?.end?.value);if(s>0&&en>0)features.push({type:f.type,description:f.description||"",start:s,end:en});}
  return {gene,length:+(e.sequence?.length||0),ecs,keywords,go,pdb:pdb.size,features,
    name:e.proteinDescription?.recommendedName?.fullName?.value||e.proteinDescription?.submissionNames?.[0]?.fullName?.value||"",
    organism:e.organism?.scientificName||"",acc:e.primaryAccession};
}
function classifyProtein(info){
  const found=new Map();
  for(const row of D.function_classes){
    if(row.class_id==="generic"){found.set("generic",{label:row.label,why:"applies to every protein",anchors:[]});continue;}
    const why=[];
    for(const p of row.ec_prefixes){const h=info.ecs.find(x=>x.startsWith(p));if(h){why.push("EC "+h);break;}}
    for(const kw of row.keywords){if(info.keywords.some(k=>normT(k)===normT(kw))){why.push("UniProt keyword '"+kw+"'");break;}}
    for(const term of row.go_terms){const h=info.go.find(g=>normT(g).includes(normT(term)));if(h){why.push("GO '"+h+"'");break;}}
    const pats=row.domain_patterns.map(normT);const anchors=[];
    for(const f of info.features){if(pats.some(p=>p&&wordIn(p,normT(f.description)))){if(row.needs_domain&&f.type!=="Topological domain")continue;anchors.push(f);}}
    if(row.needs_domain&&(!anchors.length||!why.length))continue;   /* domain required IN ADDITION to an EC / keyword / GO match (same rule as m4_recommend.classify) */
    if(anchors.length)why.push("domain '"+anchors[0].description+"'");
    if(why.length)found.set(row.class_id,{label:row.label,why:why.join("; "),anchors});
  }
  for(const row of D.function_classes){if(found.has(row.class_id)&&row.excludes.some(x=>found.has(x)))found.delete(row.class_id);}
  return found;
}
function buildProtein(e){
  const info=summarize(e),found=classifyProtein(info);
  const classes=[...found].map(([id,c])=>({id,label:c.label,why:c.why,anchors:c.anchors.map(a=>[a.start,a.end,a.description||a.type])}));
  const shown=info.features.filter(f=>SHOW_DOMAIN_TYPES.has(f.type)).map(f=>({name:f.description||f.type,s:f.start,e:f.end}));
  /* Whatever a class relies on is drawn too (a Region, or a run of repeats such as KEAP1 Kelch 1-6 as one band), so the
     user can see and snap to the span the recommendation depends on. Other Regions ("Disordered" etc.) stay hidden. */
  for(const c of classes) for(const b of anchorBlocks(c.anchors)) if(!shown.some(d=>d.s<=b.s&&d.e>=b.e)) shown.push({name:b.name,s:b.s,e:b.e});
  const seen=new Set();const domains=shown.sort((x,y)=>x.s-y.s||y.e-x.e).filter(d=>{const k=d.s+"-"+d.e;if(seen.has(k))return false;seen.add(k);return true;});
  return {acc:info.acc,name:info.name,len:info.length,pdb:info.pdb,kw:info.keywords.length,go:info.go.length,classes,domains,gene:info.gene,organism:info.organism,live:true};
}
/* Returns the key it loaded into D.proteins, or null if nothing loaded. Nothing needed that while a
   lookup could only come from the user typing -- the note on screen said what happened. A shared
   link has no one to read the note: applyHash() tries the accession first and the gene symbol second,
   and only a return value tells it whether the first attempt is worth following up. */
async function lookup(){
  const q=$("prot").value.trim();if(!q)return null;
  const note=$("lookupnote");note.textContent="Looking up "+q+" in UniProt…";$("lookup").disabled=true;
  try{
    const acc=await resolveAccession(q);
    if(!acc){note.textContent="No human reviewed UniProt entry found for '"+q+"'. Try the accession, for example Q14191.";return null;}
    if(!cache[acc]){const e=await getJson("https://rest.uniprot.org/uniprotkb/"+acc+".json");cache[acc]=buildProtein(e);}
    const P=cache[acc];const key=(P.gene||acc).toUpperCase();D.proteins[key]=P;
    /* Say so when the symbol typed is only a synonym of what loaded, so a user who meant the other
       protein can see it rather than reading recommendations for the wrong one. */
    const asked=q.toUpperCase(),alias=!ACC.test(asked)&&key!==asked;
    note.textContent="Loaded "+key+" ("+acc+") from UniProt"
      +(alias?"; '"+q+"' is a synonym of it, not its own primary gene name":"")
      +(P.organism&&!/sapiens/i.test(P.organism)?"; note: organism is "+P.organism:"")+".";
    await setProt(key);
    return key;
  }catch(err){
    const demo=D.proteins[q.toUpperCase()];
    if(demo){note.textContent="Could not reach UniProt ("+err.message+"). Showing the built-in copy of "+q.toUpperCase()+".";await setProt(q.toUpperCase());return q.toUpperCase();}
    else {note.textContent="Could not reach UniProt ("+err.message+"). Check your connection and try again.";return null;}
  }finally{$("lookup").disabled=false;}
}
$("lookup").onclick=lookup;
$("prot").addEventListener("keydown",e=>{if(e.key==="Enter"){e.preventDefault();lookup();}});
/* Only now does the box do anything, so only now does it stop looking disabled. */
const LOOKUP_HINT="Human proteins, looked up live in UniProt. Start typing a gene name for suggestions (proteins with campaign data), or enter any gene name or accession such as O60885.";
$("prot").placeholder="Gene name or UniProt accession";
$("prot").disabled=false;$("lookup").disabled=false;
$("lookupnote").textContent=LOOKUP_HINT;
["cs","ce"].forEach(i=>$(i).onchange=()=>setRange($("cs").value,$("ce").value));
$("presets").onclick=e=>{const b=e.target.closest("[data-pre]");if(b){const [s,en]=b.dataset.pre.split("-");setRange(s,en)}};
$("cconfirm").onclick=()=>{if(S.stage<2){S.stage=2;$("sb3").hidden=false;$("sb3").scrollIntoView({block:"nearest",behavior:"smooth"});}};
$("unspec").onchange=e=>{S.unspec=e.target.checked;if(S.stage>=3)render();};
$("effect").onclick=e=>{const b=e.target.closest("button");if(!b)return;S.effect=b.dataset.v;[...$("effect").children].forEach(x=>x.setAttribute("aria-pressed",x===b));$("unspec").disabled=S.effect==="degradation";   /* degradation always pools every direction */if(S.stage<3)S.stage=3;render();renderPlan();};

/* ---- tags ---- */
function mkTags(id,obj,set,g){$(id).innerHTML=Object.entries(obj).map(([k,v])=>`<button class="tag" data-g="${g}" data-k="${k}" aria-pressed="true">${v}</button>`).join("");
  $(id).onclick=e=>{const b=e.target.closest("[data-k]");if(!b)return;const k=b.dataset.k;set.has(k)?set.delete(k):set.add(k);b.setAttribute("aria-pressed",set.has(k));render()};}
mkTags("tscope",SCOPES,S.scope,"scope");mkTags("tavail",AVAIL,S.avail,"avail");mkTags("tcat",CATS,S.cats,"cat");

/* ---- plate icons ---- */
const PL={96:[8,12],384:[16,24],1536:[32,48]};
function plateSvg(n){const [r,c]=PL[n],W=54,H=38,dx=(W-8)/(c-1),dy=(H-8)/(r-1),rad=n==96?1.7:n==384?.9:.45;let d="";for(let i=0;i<r;i++)for(let j=0;j<c;j++)d+=`<circle cx="${4+j*dx}" cy="${4+i*dy}" r="${rad}"/>`;
  return `<svg width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" aria-hidden="true"><rect x=".5" y=".5" width="${W-1}" height="${H-1}" rx="4" fill="none" stroke="currentColor"/><g fill="currentColor">${d}</g></svg>`;}
$("plates").innerHTML=[96,384,1536].map(n=>`<button class="plate" data-p="${n}" aria-pressed="false">${plateSvg(n)}×${n}</button>`).join("")+`<button class="plate" data-p="und" aria-pressed="false"><span class="und">?</span>Not decided</button>`;
$("plates").onclick=e=>{const b=e.target.closest("[data-p]");if(!b)return;const k=b.dataset.p;
  if(k==="und"){S.plates.clear();S.plates.add("und");}else{S.plates.delete("und");S.plates.has(k)?S.plates.delete(k):S.plates.add(k);}
  [...$("plates").children].forEach(x=>x.setAttribute("aria-pressed",S.plates.has(x.dataset.p)));render();};

const instToggle=e=>{const c=e.target.closest("[data-i]");if(!c)return;c.checked?S.inst.add(c.dataset.i):S.inst.delete(c.dataset.i);render();renderPlan()};   /* renderPlan: an instrument can move an assay between stages (PRIMARY_NEEDS) */
$("insts").onchange=instToggle;$("handling").onchange=instToggle;

/* ---- results actions, drawer ---- */
$("out").onclick=e=>{const o=e.target.closest("[data-open]"),p=e.target.closest("[data-plan]");
  if(o){const k=o.dataset.open;S.open.has(k)?S.open.delete(k):S.open.add(k);render()}
  if(p){const k=p.dataset.plan;S.plan.has(k)?S.plan.delete(k):S.plan.add(k);render();renderPlan()}};
$("planlist").onclick=e=>{const b=e.target.closest("[data-rm]");if(b){S.plan.delete(b.dataset.rm);render();renderPlan()}};
function drawer(open){$("drawer").hidden=!open;$("cart").setAttribute("aria-expanded",open);
  (open?$("dclose"):$("cart")).focus();}       /* keyboard users land inside the drawer, and back on the button after */
document.addEventListener("keydown",e=>{if(e.key==="Escape"&&!$("drawer").hidden)drawer(false);});
$("cart").onclick=()=>drawer($("drawer").hidden);$("dclose").onclick=()=>drawer(false);
$("sort").onchange=e=>{S.sort=e.target.value;render()};
$("copy").onclick=()=>{const t=$("plantext");t.select();try{navigator.clipboard.writeText(t.value).catch(()=>{})}catch(_){}};
$("clear").onclick=()=>{S.plan.clear();render();renderPlan()};

/* ---- definitions (shows the settings coded into the app) ---- */
const DEFS=[
["Primary / Confirmation / Counterscreen","The stage an assay plays. Primary: suitable and scalable for first-pass screening. Confirmation: re-tests hits, often with a different method. Counterscreen: removes artifacts and off-target hits. Each assay has one main stage in the database, with one exception: affinity-selection mass spectrometry (ASMS) is listed as a primary screen only when you tick LC-MS / RapidFire under instruments, and under Confirmation otherwise."],
["Biochemical HTS","Purified-component assay built for screening many compounds (for example a fluorogenic enzyme assay)."],
["Cell-based functional","Measures a response in living cells, such as cAMP, calcium or reporter signal. Cell-based assays are the usual primary screens for GPCRs and ion channels."],
["Biophysical binding","Detects direct compound binding to the protein (for example thermal shift, SPR, ITC, ASMS) without requiring a functional readout."],
["Orthogonal confirmation","An assay that measures the same question with a different detection principle than the primary, so technology-specific artifacts are less likely to repeat. In this database it is a category label chosen by the curator. It does not mean the assay is harder to miniaturize; that is what the measured HTS suitability shows."],
["Selectivity / counterscreen","Tests that separate true target effects from artifacts or from effects on related proteins (readout interference, related family members, parental cells)."],
["Cards with no share to count","Fifteen of the 128 assays carry no occurrence percentage, and never will. The percentages are produced by matching what an assay measures against the function a campaign record names, so an assay that is not defined by a target function has nothing to match. Eleven of the fifteen are counterscreens or selectivity panels - a counterscreen is defined by what it rules out, so no target function describes it - and the other four characterise how a compound works rather than what it acts on: ATP competition, a mutant panel, an X-ray structure, mechanism of inhibition. Those cards say so instead of showing a blank, because a blank where other cards have a meter reads as missing data. It is not missing: no campaign anyone could add would fill it, and the assay is no less recommended for it. A card that says \"no campaign data yet\" is a different case - that assay can carry a number and none has been matched so far."],
["HTS suitability (5 levels)","very low, low, moderate, high, very high. How well the assay scales to screening. Measured, not rated: until 2 December 2026 this was a curator's judgment with no written rubric, and it is now counted from public screening deposits. The count is of individual assay records, one PubChem AID each, that ran one of this assay's readouts AS a primary screen: PubChem's own outcome method says screening, or the record's name says uHTS or qHTS, or its own text puts it in a 1536-well plate. Each of the assay's readouts contributes in proportion to how often campaigns actually used it, so an assay is described as it is run rather than as it could in principle be run. Levels are floors on that count: "+(D.cfg.screening?D.cfg.screening.levels.map(([k,n])=>k.replace(/_/g," ")+" from "+n).join(", "):"-")+". The figure under each bar is the evidence, in the form 'k of N records were screens'. Counting is done per readout and per record rather than per campaign for two reasons found by measuring: a campaign holds several assays, so a paper whose primary screen is HTRF in 1536-well plates would otherwise credit 1536-well to its ITC follow-up; and matching records to one assay entry by function as well as readout leaves two thirds of entries below the evidence floor. An assay needs at least "+(D.cfg.screening?D.cfg.screening.min_records:20)+" matching records before any level is shown; below that the card says there is not enough screening data rather than falling back to a number nobody can check. Known limit: the deposits are mostly from the NIH screening networks of 2004 to 2012, so a readout that became routine later is under-counted — mobility shift (Caliper) has 126 records and one screening record. Absence of evidence here is weaker evidence than presence."],
["Chemical probe rating (0 to 4)","The Chemical Probes Portal's rating, not ours, given by their expert reviewers and shown separately for use in cells and in whole organisms. 4 means the panel considers the compound a well-characterised probe at a stated concentration; lower scores mean weaker evidence, poorer selectivity or a caveat on its use. A compound the panel has not scored is shown as not yet rated, never as zero. Mechanisms, potencies and inactive analogues on that block are the Portal's too. These compounds are suggestions for the reference inhibitor and counterscreen control an assay needs; they do not affect which assays are recommended or any percentage on this page."],
["Priority P1 to P4","P1 develop first; P2 develop next as follow-up or orthogonal; P3 mechanism or selectivity follow-up; P4 specialized. This reading of the reviewer's scale is not yet confirmed. Assays with two values (P1/P2) are sorted by the lower number."],
["Construct coverage thresholds","Each annotated domain of a function is checked on its own, and the best-covered one counts: a protein-protein interaction or reader assay needs one intact interface, not all of them. Back-to-back repeats that fold together (for example the six Kelch repeats of KEAP1) count as one domain. Best domain at least "+Math.round(FULLCOV*100)+"% inside your construct: assays apply. Between 0% and "+Math.round(FULLCOV*100)+"%: assays are shown with a warning. 0% for every domain: assays for that function are dropped. If UniProt annotates no domain, coverage cannot be checked and assays are shown."],
["How function classes are found","From UniProt: EC numbers, keywords, GO function terms and domain names. Any one match is enough. A few classes cancel others (for example a GPCR is not treated as a receptor ectodomain)."],
["Function occurrence","How often public screening campaigns for this protein (or its function class) studied the biological function this assay measures. A campaign is one independent study: one PubChem deposit, one paper or one patent, counted once even when ChEMBL, PubChem and BindingDB all hold a copy. The number is: campaigns labeled with the assay's function (for example 'ion channel activity' or 'kinase activity'), divided by all campaigns the app could label at all."+_lpClause()+" A cell-based assay is only counted from cell-based campaigns, and a cell-free assay from cell-free ones. It is NOT yet specific to the detection format: assays that measure the same function in the same setting (for example patch clamp, thallium flux and membrane-potential dye) show the same occurrence. The format split is the 'Most used' line on each card and the readout shares under Show details. Shares do not add to 100% because one campaign can study several functions. The bar is a weighted score: "+Math.round(D.cfg.prevalence.weights.campaigns*100)+"% campaign share + "+Math.round(D.cfg.prevalence.weights.literature*100)+"% literature share (campaign share alone when literature counts are missing, which is the case today). Levels: "+D.cfg.prevalence.levels.map(([k,f])=>k.replace("_"," ")+" from "+Math.round(f*100)+"%").join(", ")+". Public assay text often does not name the function or technology, so the denominator is smaller than the number of campaigns found. Fewer than "+D.cfg.prevalence.min_campaigns_for_confidence+" classifiable campaigns is flagged \"few\"."],
...(_lpAxis("function")?[["How a campaign gets a function label",_lpDef()]]:[]),
["Inhibition, activation and unspecified results","Each campaign is labeled inhibition, activation, mixed (both) or unspecified (its text names no direction, as in many binding or plain activity assays). Function occurrence is recomputed for the direction you choose: inhibition counts campaigns labeled inhibition or mixed; activation counts campaigns labeled activation or mixed. Tick 'Include unspecified results' to add the unspecified campaigns to either direction. This is useful for inhibition, because binding and unlabeled assays are usually run to find inhibitors or binders. Direction labels come from keywords in the assay text and are not perfect. Degradation is a modality rather than a direction: choosing it adds the targeted-protein-degradation assays (cellular degradation, ternary complex, rescue counterscreen), and because no campaign is labeled degradation, its usage shares pool all directions."],
["PPI assays on enzymes","Protein-protein interaction assays are offered when UniProt annotates an interaction domain (SH2, SH3, WD repeats, Kelch and others). Many enzymes carry such a domain without it being the screening interface, so when the protein also matches an enzyme class (kinase, protease, phosphatase and so on) and your construct includes the catalytic domain, PPI assays are left out. Set the construct to the interaction domain alone (for example MDM2 1-120 or KEAP1 321-609) and they come back. E3 ligases are not counted as enzymes here, because they are usually screened at their substrate-binding interface."],
["Order of assays","Within each stage (primary, confirmation, counterscreen) the most relevant assays come first. Relevance is how often campaigns for this protein used the assay's function (function occurrence; a class-wide fallback counts half), and nothing else. Until 2 December 2026 it was 60% that and 40% the curator's biological-relevance rating; that rating is no longer shown on a card, and ordering a page by a number the reader cannot see is not defensible, so the term was dropped and the order now rests only on measured usage. Assays for the protein's own functions still come before the generic checks that apply to any protein (thermal shift, SPR, ITC and so on), which is what separates this order from 'function occurrence' on its own. You can also switch to ordering by development priority."],
["Behind this page","The line under the protein's name counts the evidence the whole page rests on, for the protein and the direction you chose, before you read any card. The first number is every public screening campaign recorded for this protein: one independent study, counted once even when ChEMBL, PubChem and BindingDB all hold a copy. The second is how many of those stated enough in their text for the app to tell which assay was run - usually fewer, because public assay descriptions are often a sentence long. Every occurrence percentage on the page is a share of that second number, so it is the one that says how much the page knows. The third counts the experimental conditions (buffer, pH, temperature and so on) that campaigns stated for this protein itself rather than for its function class. When the second number is below "+MINC+", or when no campaign records this protein or this direction, the line says so and the cards fall back to the function class."],
["Class-wide fallback (⚠)","If the protein has fewer than "+MINC+" classified campaigns for the chosen direction, the app shows the numbers for its whole function class instead, marked 'class-wide' with a ⚠ sign. Hover over or tab to the sign to see how many campaigns the protein itself has. The sign also appears when even the class has fewer than "+MINC+" campaigns (treat as anecdotal), and when only data pooled over all directions exist."],
["Plate formats","Order of trust: (1) a reviewed list in the database; (2) the formats that at least "+Math.round(PLATE_SHARE*100)+"% of public campaigns stated in their assay text, when at least "+MINP+" campaigns state one (the shares are listed under Show details, and are of campaigns that state a format, since many texts do not); (3) an estimate from the measured HTS suitability: high or very high = 96, 384 and 1536; moderate = 96 and 384; low or very low = 96. Tier 3 used to read the curator's suitability rating; it now reads the measured level, and when an assay has no measured level the card says the plate format is not known instead of guessing 96-well. Not knowing never dims an assay. Compound and source plates are ignored. Assays are dimmed, never hidden, when none of your selected formats fit."],
["Reported conditions","Under Show details, 'Reported by campaigns' lists values that public assay texts state: buffer, pH, temperature, incubation time, detergent, reducing agent, DMSO, MgCl2, NaCl, ATP, BSA and assay volume. For each assay type the app shows the median and the middle half of the stated values (numbers) or the shares of each choice (buffers, detergents and so on). A value is the first one stated in a campaign's text, so a campaign that also mentions a detection buffer may be misread. n is the number of campaigns that state the value; protein-specific values need at least 10, class-wide values at least 5. These are descriptive statistics, not a recommendation."],
["Liquid and plate handling","These items do not dim assays. They only produce notes: for example 1536-well work usually needs nanoliter compound transfer plus a bulk dispenser, and assays with wash steps (ELISA, filtration) are flagged when no plate washer is ticked. Which equipment public campaigns actually mention is listed by scripts/equipment_scan.py (build_output/equipment_mentions.csv)."],
["Most used readouts","The readouts that public campaigns for this protein used most for this assay, with the share of campaigns that used each (the same campaigns as function occurrence, limited to those that state a readout). Only the readout of the measurement itself counts: a paper with an HTRF kinase assay and a binding panel credits HTRF to the kinase assay only. Selectivity panels (campaigns that tested 20 or more proteins) are left out, because they use the panel provider's platform whatever the protein. With too few campaigns for the protein, the numbers come from its function class. This is how often a readout was used, not a judgment of which is best. The curated readout list under Show details is sorted the same way. A share marked \'in papers\' comes from open-access papers mined for this protein and is shown only where no campaign for it states that readout: ChEMBL and PubChem record what a campaign measured far more reliably than how it was measured, so a method can be standard in the literature and invisible in the campaign data. Paper shares are of the papers mined, never mixed into the campaign percentages, and their bars are outlined rather than filled."],
["Instruments","Each readout listed for an assay needs an instrument (for example TR-FRET needs an HTRF reader, calcium dye assays need a kinetic reader). An assay is dimmed when none of its readouts can run with the instruments you ticked; cell-based assays also need cell culture. Readouts that name no instrument the app knows are ignored, and entries that say \'same readout as X\' use the readouts of X. The mapping is keyword based and not curated, so check the readout list."],
["Also usually run, whatever the target","Under Counterscreen, the app names the liability screens a small-molecule program normally runs for any target: cardiac ion-channel activity (the hERG counterscreen) and CYP inhibition. They are reminders, not recommendations for your protein, and they are left out of the counts and of the ordering. Each one is an ordinary entry in the database belonging to a function class, so it is linked only when that entry is in the list above, which normally means your protein matches its class (hERG for ion channels, CYP inhibition for P450s). Otherwise it is named without a link. Running them needs the cell lines or microsomes those entries describe, or a contract lab."],
["Draft","Entries marked draft were written by Claude and have not been reviewed by an expert. Unmarked entries were reviewed by the project curator, who is named with the review date on each of those entries. The header line counts how many entries are still drafts."],
["Quality target","From the NIH Assay Guidance Manual (AGM). Primary screens: Z′ ≥ 0.4 or signal window ≥ 2 on every validation plate, with max, mid and min signal CVs of 20% or less; Z′ ≥ 0.5 is the common cutoff. Image-based screens: Z′ between 0 and 0.5 is often acceptable for complex phenotypes. Dose-response (confirmation and counterscreen) assays: two independent runs should agree within 3-fold (replicate-experiment minimum significant ratio, MSR, below 3). These are targets to validate against, not values measured for this assay."],
["DMSO starting point","A curated default, not a measured tolerance: up to 0.5% final for cell-based assays and 1-2% for cell-free assays (the AGM notes enzyme and binding assays often tolerate 5-10%, cells usually 0.5%; take extra care above 0.1% in kinetic calcium and membrane-potential dye reads). Cell tolerance depends on the cell line, so run a DMSO series (for example 0.01% to 8%) with your own cells and readout. Public assay records rarely state DMSO, so no number here comes from campaign data."],
["Compound interference","Ways test compounds fake or hide activity in this assay's readouts, with the AGM's suggested checks. Tied to the readout technology (luciferase, fluorescence, absorbance, proximity), to cell health, or to the target (aggregation in cell-free protein assays, thiol reactivity for cysteine-dependent enzymes). Each line links to the AGM chapter."],
["Vendor options","Kits and services found on vendor web pages on 2026-11-07, or reported by users and marked UNVERIFIED. Check datasheets before ordering."],
["Links to a result","The address bar always holds the view you are looking at, so you can copy it from there or use 'Copy link to this view' above the results. It carries the protein and its accession, the construct range, the direction, and any filter, plate format, instrument, ordering or plan item you changed from its default; defaults are left out, so a plain lookup gives a short link. Opening one looks the protein up in UniProt again and restores the rest, which means the recommendations are recomputed from today's database rather than frozen at the time the link was made. The accession is what identifies the protein, so a link cannot drift onto a different protein that shares a gene synonym. A link naming something this version of the app no longer has loses that one choice and keeps the rest. Nothing about the link is stored on a server: the part after # is never sent to one."]];
$("defsbody").innerHTML=DEFS.map(([t,d])=>`<dt>${esc(t)}</dt><dd>${esc(d)}</dd>`).join("");
$("defslink").onclick=()=>{$("defs").open=true;$("defs").scrollIntoView({behavior:"smooth"})};

/* ---- shareable links ----------------------------------------------------------------------
   Every choice on this page lived only in memory, so the only way to send a colleague "the plan for
   EGFR, inhibition, residues 712-979" was a screenshot. The state now travels in the URL fragment.

   A fragment and not a query string: the site is static files on GitHub Pages, and ?a=b would be a
   different URL for the same file to every cache in between, while a fragment is never sent to the
   server at all. It also means no build step and no redirect rules.

   Only values that differ from the default are written, so an ordinary lookup gives a short link
   that a person can read, and the empty state gives a bare URL with no fragment at all. */
const START_HASH=location.hash;   /* read before the first render(), which rewrites the address bar */
const EFFECT_KEYS=new Set([...$("effect").children].map(b=>b.dataset.v));
const SORT_KEYS=new Set([...$("sort").options].map(o=>o.value));
const INST_KEYS=new Set([...document.querySelectorAll("[data-i]")].map(c=>c.dataset.i));
const PLATE_KEYS=new Set([...$("plates").children].map(b=>b.dataset.p));
const ENTRY_KEYS=new Set(D.playbook.map(r=>r.entry_id));
/* "." separates the members of a set because it is the one safe separator here: every value that can
   appear is a key coded into this page or an entry_id, and entry_ids are letters and digits only
   (pinned by tests/test_share_links.py). It also survives being pasted into mail and chat clients,
   which is not true of every character a fragment technically allows. */
const SEP=".", NOTHING="none";    /* NOTHING: an empty set, which for most groups is not the default */
const sameSet=(a,b)=>a.size===b.size&&[...a].every(x=>b.has(x));
const packSet=s=>s.size?[...s].sort().join(SEP):NOTHING;
const refill=(set,vals)=>{set.clear();for(const v of vals)set.add(v);};

function writeHash(){
  const q=[],P=S.prot?D.proteins[S.prot]:null;
  if(S.prot){
    /* Both names, and the accession is what gets read back. Readable for the person pasting the
       link, exact for the person opening it: `gene_exact` matches synonyms and UniProt's relevance
       order is not stable, which is the trap resolveAccession() above already works around. A link
       that says GLP1R must not quietly open a different protein next year. */
    q.push(["p",S.prot]);
    if(P&&P.acc)q.push(["a",P.acc]);
    if(P&&!(S.start===1&&S.end===P.len))q.push(["r",S.start+"-"+S.end]);
  }
  /* Only when it is actually on screen: once a protein is chosen the list is closed, and a link
     that still said b=1 would open on the catalogue instead of the view it was copied from. */
  if(S.browse&&S.stage<3)q.push(["b","1"]);
  if(S.effect)q.push(["e",S.effect]);
  if(S.unspec)q.push(["u","1"]);
  if(!sameSet(S.inst,new Set(INST_DEFAULT)))q.push(["i",packSet(S.inst)]);
  if(!sameSet(S.scope,new Set(Object.keys(SCOPES))))q.push(["sc",packSet(S.scope)]);
  if(!sameSet(S.avail,new Set(Object.keys(AVAIL))))q.push(["av",packSet(S.avail)]);
  if(!sameSet(S.cats,new Set(Object.keys(CATS))))q.push(["c",packSet(S.cats)]);
  /* Plate formats keep their own order rather than the alphabetical one every other group gets: a
     plain sort of "96", "384", "1536" as strings reads 1536.384.96, and these links are meant to be
     read. Empty IS the default here, so there is no "none" to write. */
  if(S.plates.size)q.push(["pl",[...S.plates].sort((a,b)=>PORDER.indexOf(a)-PORDER.indexOf(b)).join(SEP)]);
  if(S.sort!=="relevance")q.push(["o",S.sort]);
  if(S.plan.size)q.push(["pn",packSet(S.plan)]);
  const h=q.map(([k,v])=>k+"="+v).join("&");
  /* replaceState, not pushState or location.hash: ticking a filter is not navigation, and pushing
     would turn the back button into an undo stack for every tag the user clicked instead of a way
     off the page. Rebuilt from pathname+search so an existing fragment is replaced, not appended. */
  try{history.replaceState(null,"",location.pathname+location.search+(h?"#"+h:""));}catch(_){}
}

function parseHash(raw){
  const out={};
  for(const part of String(raw||"").replace(/^#/,"").split("&")){
    const i=part.indexOf("=");if(i<1)continue;
    /* decodeURIComponent throws on a half-typed escape such as "%ZZ", and a link someone edited by
       hand is exactly where that turns up, so one bad pair is dropped rather than the whole link. */
    try{out[part.slice(0,i)]=decodeURIComponent(part.slice(i+1));}catch(_){}
  }
  return out;
}
/* A link is input from outside, and the one thing it must not do is half-apply. Every member is
   checked against the vocabulary this page actually has; anything unknown is dropped. An old link
   naming a category that has since been retired loses that one choice and keeps the rest. When
   nothing in the value is recognised the group keeps its default, which shows more than nothing. */
function readSet(v,set,valid){
  if(v==null)return;
  if(v===NOTHING){set.clear();return;}
  const want=v.split(SEP).filter(x=>valid.has(x));
  if(want.length)refill(set,want);
}
/* Pushes S back out to the controls. The rail is plain HTML whose checked and aria-pressed states
   are otherwise only ever changed by the click that caused them, so a restored view needs this or
   the tags would show the defaults while the results show the link. */
function syncControls(){
  [["tscope",S.scope],["tavail",S.avail],["tcat",S.cats]].forEach(([id,set])=>
    [...$(id).children].forEach(b=>b.setAttribute("aria-pressed",set.has(b.dataset.k))));
  [...$("plates").children].forEach(b=>b.setAttribute("aria-pressed",S.plates.has(b.dataset.p)));
  document.querySelectorAll("[data-i]").forEach(c=>{c.checked=S.inst.has(c.dataset.i)});
  $("sort").value=S.sort;
  $("unspec").checked=S.unspec;$("unspec").disabled=S.effect==="degradation";
  [...$("effect").children].forEach(b=>b.setAttribute("aria-pressed",b.dataset.v===S.effect));
}
/* Back to the defaults before a link is applied, so opening a second link in the same tab shows that
   link and not it merged with the first. The sets are emptied and refilled IN PLACE: mkTags() hands
   its Set to a click handler that closes over that object, so assigning a new Set to S.scope would
   leave the tags toggling a set nothing reads and they would stop working with no error. */
function resetChoices(){
  refill(S.inst,INST_DEFAULT);refill(S.scope,Object.keys(SCOPES));refill(S.avail,Object.keys(AVAIL));
  refill(S.cats,Object.keys(CATS));refill(S.plates,[]);refill(S.plan,[]);refill(S.open,[]);
  S.sort="relevance";S.unspec=false;S.effect=null;S.browse=false;
}
let opening=false;        /* applyHash awaits the network; a second link must not interleave with it */
async function applyHash(raw){
  const h=parseHash(raw);
  if(!Object.keys(h).length)return false;
  opening=true;
  try{
    resetChoices();
    /* The filters go on before the protein, not after. setProt() fetches this protein's usage shards
       and which ones it needs depends on S.effect (see its own comment), so restoring the direction
       afterwards would fetch for one view and then draw another. */
    if(h.e&&EFFECT_KEYS.has(h.e))S.effect=h.e;
    if(h.b!=null)S.browse=h.b==="1";
    if(h.u!=null)S.unspec=h.u==="1";
    readSet(h.i,S.inst,INST_KEYS);
    readSet(h.sc,S.scope,new Set(Object.keys(SCOPES)));
    readSet(h.av,S.avail,new Set(Object.keys(AVAIL)));
    readSet(h.c,S.cats,new Set(Object.keys(CATS)));
    readSet(h.pl,S.plates,PLATE_KEYS);
    if(h.o&&SORT_KEYS.has(h.o))S.sort=h.o;
    readSet(h.pn,S.plan,ENTRY_KEYS);
    syncControls();
    const gene=(h.p||"").toUpperCase();
    if(!gene&&!h.a){render();renderPlan();return true;}
    $("lookupnote").textContent="Opening a shared link…";
    /* Accession first because it names exactly one entry. The gene symbol is the second attempt and
       not a redundant one: when UniProt cannot be reached, lookup()'s built-in fallback recognises
       the symbol and not the accession, so this is what lets a shared link still open offline. */
    let key=h.a?await lookupVia(h.a):null;
    if(!key&&gene)key=await lookupVia(gene);
    if(!key){
      /* Back to the empty state, which matters more than it looks. Leaving the page as it was would
         keep the PREVIOUS protein's recommendations on screen under an address naming a different
         one -- open a link for EGFR in a tab showing BRD4, have the lookup fail, and you are reading
         BRD4's assays believing they are EGFR's. That is the one way this feature could mislead, so
         a protein that will not load shows nothing rather than something that looks right. */
      S.prot=null;S.stage=0;$("sb2").hidden=true;$("sb3").hidden=true;
      $("hint").innerHTML="<b>Step 1 of 3</b>Choose the protein you want to screen.";
      render();renderPlan();
      $("prot").value=gene||h.a;      /* pre-filled, so retrying is one click */
      $("lookupnote").textContent="This link names "+(gene||h.a)+", which could not be loaded. "+LOOKUP_HINT;   /* textContent, so no escaping: esc() here would print &amp; */
      return true;
    }
    $("prot").value=key;        /* show the gene symbol, not whichever of the two actually resolved */
    if(h.r){const m=/^(\d+)-(\d+)$/.exec(h.r);if(m)setRange(m[1],m[2]);}   /* after setProt: it resets the range to full length */
    /* Step 2 and 3 are revealed by walking through them, which a shared link skips. */
    if(S.effect){S.stage=3;$("sb2").hidden=false;$("sb3").hidden=false;}
    render();renderPlan();
    return true;
  }finally{opening=false;writeHash();}
}
const lookupVia=async q=>{$("prot").value=q;return lookup();};

/* navigator.clipboard.writeText() is the modern API and it is what copies on the published site, but
   its promise is allowed to stay unresolved for as long as the browser likes, and from inside a click
   handler headless Chrome never settles it at all. A button whose only feedback waits on that promise
   therefore does nothing visible when it hangs, which reads as broken. So the synchronous
   execCommand path runs first and is what decides the message: it is deprecated but universally
   supported, it returns a plain boolean, and it is the only one that can answer before the message is
   written. The async call then runs unawaited for the browsers that honour only it. */
function copyText(t){
  const was=document.activeElement;
  const ta=document.createElement("textarea");
  ta.value=t;ta.setAttribute("readonly","");
  ta.style.cssText="position:fixed;top:-1000px;left:0;opacity:0";
  document.body.appendChild(ta);
  ta.select();ta.setSelectionRange(0,t.length);
  let ok=false;try{ok=document.execCommand("copy");}catch(_){}
  document.body.removeChild(ta);
  if(was&&was.focus)was.focus();          /* a keyboard user keeps their place on the button */
  try{Promise.resolve(navigator.clipboard.writeText(t)).catch(()=>{});}catch(_){}
  return ok;
}
/* The list is built once and kept: 128 rows of markup, and rebuilding it on every render would
   throw away which rows the reader had expanded. render() calls renderBrowse() only when the
   container is still empty. */
$("browseopen").onclick=()=>{S.browse=true;render();$("browse").scrollIntoView({block:"start"});};
$("browseclose").onclick=()=>{S.browse=false;render();};
$("copylink").onclick=()=>{
  writeHash();
  const note=$("copylinknote");
  note.textContent=copyText(location.href)?"Link copied.":"Copy was blocked — the link is in the address bar.";
  setTimeout(()=>{note.textContent=""},4000);
};

/* The empty state is drawn first and the link applied on top, so a slow or unreachable UniProt
   leaves a usable page rather than a blank one. applyHash is not awaited for the same reason. */
renderPlan();render();
applyHash(START_HASH).catch(err=>{$("lookupnote").textContent="This link could not be opened ("+err.message+"). "+LOOKUP_HINT;});
/* Pasting a second link into the same tab changes only the fragment, so the browser fires this
   instead of reloading. replaceState does not fire it, so writeHash() cannot loop back in here. */
window.addEventListener("hashchange",()=>{if(!opening)applyHash(location.hash).catch(()=>{})});

})();
