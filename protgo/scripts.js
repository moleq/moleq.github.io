// ====== Helpers ======
const $ = id => document.getElementById(id);
const esc = s => String(s ?? "").replace(/[&<>"']/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
const UNIPROT = "https://rest.uniprot.org";
let orgId = "", nextUrl = "", shown = 0, fasta = "", fastaId = "", timer;

// ====== Organism autocomplete ======
const orgIn = $("organism"), orgList = $("organismList");
orgIn.addEventListener("input", () => {
  orgId = ""; clearTimeout(timer);
  const term = orgIn.value.trim();
  if (!term) { orgList.hidden = true; return; }
  timer = setTimeout(async () => {
    try {
      const r = await fetch(`${UNIPROT}/taxonomy/search?query=${encodeURIComponent(term)}&size=8&format=json`);
      const list = (await r.json()).results || [];
      orgList.replaceChildren(...list.map(o => {
        const b = document.createElement("button");
        b.type = "button"; b.className = "list-group-item list-group-item-action";
        b.textContent = o.commonName ? `${o.scientificName} (${o.commonName})` : o.scientificName;
        b.onclick = () => { orgIn.value = o.scientificName; orgId = o.taxonId; orgList.hidden = true; };
        return b;
      }));
      orgList.hidden = !list.length;
    } catch { orgList.hidden = true; }
  }, 250);
});
document.addEventListener("click", e => { if (!orgIn.contains(e.target) && !orgList.contains(e.target)) orgList.hidden = true; });
addEventListener("keydown", e => { if (e.key === "/" && !/INPUT|SELECT|TEXTAREA/.test(document.activeElement.tagName)) { e.preventDefault(); $("query").focus(); } });

// ====== Search ======
const ACC = /^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$/i;
function buildUrl(q, field) {
  const clean = q.replace(/"/g, "");
  let term = ACC.test(q) ? `accession:${q.toUpperCase()}` : field === "gene" ? `gene:"${clean}"` : `protein_name:"${clean}"`;
  if (orgId) term += ` AND organism_id:${orgId}`;
  if ($("reviewed").checked && !ACC.test(q)) term += " AND reviewed:true";
  return `${UNIPROT}/uniprotkb/search?format=json&size=10&query=${encodeURIComponent(term)}`;
}

$("searchForm").addEventListener("submit", e => {
  e.preventDefault();
  const q = $("query").value.trim(); if (!q) return;
  const p = new URLSearchParams({ q, f: $("field").value });
  if (orgId) { p.set("o", orgId); p.set("on", orgIn.value); }
  if (!$("reviewed").checked) p.set("all", "1");
  history.replaceState(null, "", "?" + p);
  shown = 0; $("results").innerHTML = "";
  load(buildUrl(q, $("field").value), false);
});

async function load(url, append) {
  const status = $("status"), more = $("more");
  more.hidden = true;
  status.innerHTML = `<span class="spinner"></span> Searching UniProt`;
  try {
    const r = await fetch(url);
    if (!r.ok) throw new Error("UniProt returned " + r.status);
    const data = await r.json(), res = data.results || [];
    nextUrl = (r.headers.get("link") || "").match(/<([^>]+)>;\s*rel="next"/)?.[1] || "";
    const total = r.headers.get("x-total-results");
    shown += res.length;
    $("results").insertAdjacentHTML("beforeend", res.map(card).join(""));
    status.textContent = shown
      ? `Showing ${shown}${total ? " of " + total : ""} results`
      : "No results. Check the spelling, switch between gene and protein name, or turn off Reviewed entries only.";
    more.hidden = !nextUrl;
  } catch (err) {
    status.textContent = "Could not reach UniProt (" + err.message + "). Check your connection and search again.";
  }
}
$("more").onclick = () => load(nextUrl, true);

// ====== Result card ======
const posOf = f => { const a = f.location?.start?.value, b = f.location?.end?.value; return a === b ? `${a}` : `${a}-${b}`; };
const sec = (t, body) => body ? `<div class="sec"><h3>${t}</h3>${body}</div>` : "";
const row = (chip, text, pos) => `<div class="d-flex flex-wrap gap-2 align-items-baseline"><span class="chip">${esc(chip)}</span>${text}<span class="muted-s ms-auto">${esc(pos)}</span></div>`;
const fold = (n, noun, rows, cap = 40) => rows.length ? `<details ${rows.length <= 4 ? "open" : ""}><summary>${n} ${noun}</summary>${rows.slice(0, cap).join("")}${rows.length > cap ? `<div class="muted-s">and ${rows.length - cap} more on UniProt</div>` : ""}</details>` : "";
const GOA = { F: "Molecular function", P: "Biological process", C: "Cellular component" };

function card(e) {
  const id = e.primaryAccession, tax = e.organism?.taxonId;
  const pd = e.proteinDescription || {};
  const name = pd.recommendedName?.fullName?.value || pd.submissionNames?.[0]?.fullName?.value || "Unnamed protein";
  const gene = e.genes?.[0]?.geneName?.value || "";
  const reviewed = /^UniProtKB reviewed/i.test(e.entryType || "");
  const g = encodeURIComponent(gene || id);

  const pdb = (e.uniProtKBCrossReferences || []).filter(x => x.database === "PDB").map(x => {
    const p = k => (x.properties || []).find(q => q.key === k)?.value || "";
    return { id: x.id, method: p("Method"), res: p("Resolution"), chains: p("Chains") };
  }).sort((a, b) => (parseFloat(a.res) || 99) - (parseFloat(b.res) || 99));

  const pdbRows = pdb.map(s => `
    <div class="pdb"><div class="d-flex flex-wrap gap-2 align-items-center">
      <b>${esc(s.id)}</b><span class="chip">${esc(s.method)}</span>${s.res && s.res !== "-" ? `<span class="chip">${esc(s.res)}</span>` : ""}
      <span class="muted-s">chains ${esc(s.chains || "unspecified")}</span>
      <span class="ms-auto d-flex gap-2 align-items-center"><a href="https://www.rcsb.org/structure/${esc(s.id)}" target="_blank" rel="noopener">RCSB</a>
      <a href="https://www.rcsb.org/3d-view/${esc(s.id)}" target="_blank" rel="noopener">3D</a>
      <a href="https://www.ebi.ac.uk/pdbe/entry/pdb/${esc(s.id)}" target="_blank" rel="noopener">PDBe</a>
      <a href="https://www.ebi.ac.uk/thornton-srv/databases/cgi-bin/pdbsum/GetPage.pl?pdbcode=${esc(s.id)}" target="_blank" rel="noopener">PDBsum</a>
      <button class="btn btn-sm btn-outline-secondary" data-pdb="${esc(s.id)}">Details</button></span>
    </div><div class="det mt-1"></div></div>`).join("");

  const structures = pdb.length
    ? `<details ${pdb.length <= 3 ? "open" : ""}><summary>${pdb.length} experimental structure${pdb.length > 1 ? "s" : ""} <span class="muted-s">best resolution first</span></summary>${pdbRows}</details>`
    : `<div class="muted-s">No experimental structures in the PDB.</div>`;

  const cm = t => (e.comments || []).filter(c => c.commentType === t);
  const fn = cm("FUNCTION").flatMap(c => c.texts || []).map(t => t.value).join(" ");
  const loc = [...new Set(cm("SUBCELLULAR LOCATION").flatMap(c => (c.subcellularLocations || []).map(l => l.location?.value)).filter(Boolean))].slice(0, 6).join(", ");
  const diseases = cm("DISEASE").map(c => c.disease).filter(Boolean);
  const ec = (pd.recommendedName?.ecNumbers || []).map(x => x.value).join(", ");
  const kda = e.sequence?.molWeight ? (e.sequence.molWeight / 1000).toFixed(1) + " kDa" : "";
  const L = e.sequence?.length || 1;
  const FT = ["Domain", "Repeat", "Zinc finger", "DNA binding", "Transmembrane", "Signal"];
  const feats = (e.features || []).filter(f => FT.includes(f.type)).map(f => ({ type: f.type, name: f.description || f.type, s: +f.location?.start?.value, e: +f.location?.end?.value }))
    .filter(f => f.s && f.e).sort((a, b) => a.s - b.s);
  const track = feats.length ? `<div class="track" title="Positions 1 to ${L}">${feats.map((f, i) =>
    `<span class="seg c${i % 4}" style="left:${(f.s - 1) / L * 100}%;width:${Math.max((f.e - f.s + 1) / L * 100, 0.8)}%" title="${esc(f.name)} ${f.s}-${f.e}"></span>`).join("")}</div>` : "";
  const featRows = feats.map(f => `<div class="d-flex flex-wrap gap-2 align-items-baseline"><span class="chip">${esc(f.type)}</span>${esc(f.name)}<span class="muted-s ms-auto">${f.s}-${f.e} (${f.e - f.s + 1} aa)</span></div>`).join("");
  const feat = types => (e.features || []).filter(f => types.includes(f.type));
  const sites = feat(["Active site", "Binding site", "Site", "Metal binding"]).map(f => row(f.type, esc(f.ligand?.name || f.description || ""), posOf(f)));
  const ptm = feat(["Modified residue", "Glycosylation", "Disulfide bond", "Cross-link", "Lipidation"]).map(f => row(f.type, esc(f.description || ""), posOf(f)));
  const vr = f => {
    const a = f.alternativeSequence, o = a?.originalSequence || "", n = (a?.alternativeSequences || []).join("/") || "del";
    return row(`${o}${f.location?.start?.value ?? ""}${n}`, `<span class="muted-s">${esc((f.description || "").slice(0, 120))}</span>`, "");
  };
  const vars = feat(["Natural variant"]).map(vr), mut = feat(["Mutagenesis"]).map(vr);
  const partners = cm("INTERACTION").flatMap(c => c.interactions || []).map(i => i.interactantTwo).filter(Boolean).map(p => {
    const nm = p.geneName || p.uniProtKBAccession || "?";
    return `<span class="chip">${p.uniProtKBAccession ? `<a href="https://www.uniprot.org/uniprotkb/${esc(p.uniProtKBAccession)}" target="_blank" rel="noopener">${esc(nm)}</a>` : esc(nm)}</span>`;
  });
  const subunit = cm("SUBUNIT").flatMap(c => c.texts || []).map(t => t.value).join(" ");
  const kw = (e.keywords || []).map(k => `<span class="chip">${esc(k.name)}</span>`);
  const go = { F: [], P: [], C: [] };
  (e.uniProtKBCrossReferences || []).filter(x => x.database === "GO").forEach(x => {
    const t = (x.properties || []).find(p => p.key === "GoTerm")?.value || "";
    if (go[t[0]]) go[t[0]].push({ id: x.id, t: t.slice(2) });
  });
  const goN = go.F.length + go.P.length + go.C.length;
  const goHtml = goN ? `<details><summary>${goN} terms</summary>${Object.keys(go).filter(k => go[k].length).map(k =>
    `<div class="mb-2"><div class="muted-s">${GOA[k]} (${go[k].length})</div><div class="chips">${go[k].slice(0, 12).map(g =>
      `<a class="chip" href="https://www.ebi.ac.uk/QuickGO/term/${esc(g.id)}" target="_blank" rel="noopener">${esc(g.t)}</a>`).join("")}${go[k].length > 12 ? `<span class="muted-s">+${go[k].length - 12} more</span>` : ""}</div></div>`).join("")}</details>` : "";
  const xr = db => (e.uniProtKBCrossReferences || []).filter(x => x.database === db);
  const rxn = cm("CATALYTIC ACTIVITY").map(c => c.reaction?.name).filter(Boolean);
  const cof = [...new Set(cm("COFACTOR").flatMap(c => (c.cofactors || []).map(x => x.name)))];
  const tis = cm("TISSUE SPECIFICITY").flatMap(c => c.texts || []).map(t => t.value).join(" ");
  const pw = cm("PATHWAY").flatMap(c => c.texts || []).map(t => t.value).join(" ");
  const kv = (k, v) => v ? `<div class="mb-1"><span class="muted-s">${k}</span> ${v}</div>` : "";
  const extra = kv("Catalytic activity", rxn.slice(0, 4).map(esc).join("; ")) + kv("Cofactor", cof.map(esc).join(", ")) + kv("Pathway", esc(pw)) +
    kv("Tissue specificity", tis ? `<span class="fn" data-fn title="Click to expand or collapse">${esc(tis)}</span>` : "");
  const react = xr("Reactome").map(x => `<a class="chip" href="https://reactome.org/content/detail/${esc(x.id)}" target="_blank" rel="noopener">${esc((x.properties || []).find(p => p.key === "PathwayName")?.value || x.id)}</a>`);
  const cites = (e.references || []).map(r => r.citation).filter(Boolean).sort((a, b) => String(b.publicationDate || "").localeCompare(String(a.publicationDate || "")));
  const pubs = cites.slice(0, 5).map(c => {
    const x = d => (c.citationCrossReferences || []).find(r => r.database === d)?.id, au = c.authors || [];
    const who = au.slice(0, 3).join(", ") + (au.length > 3 ? " et al." : "");
    return `<div class="pdb"><div>${esc(c.title || "Untitled")}</div><div class="det">${esc(who)}${who ? ". " : ""}${esc([c.journal, (c.publicationDate || "").slice(0, 4)].filter(Boolean).join(" "))}
      ${x("PubMed") ? `<a href="https://pubmed.ncbi.nlm.nih.gov/${esc(x("PubMed"))}" target="_blank" rel="noopener">PubMed</a>` : ""}
      ${x("DOI") ? `<a href="https://doi.org/${esc(x("DOI"))}" target="_blank" rel="noopener">DOI</a>` : ""}</div></div>`;
  });
  const syn = (e.genes?.[0]?.synonyms || []).map(x => x.value).slice(0, 4).join(", ");
  const iso = cm("ALTERNATIVE PRODUCTS").flatMap(c => c.isoforms || []).length;
  const disHtml = diseases.length
    ? `<details><summary>${diseases.length} linked disease${diseases.length > 1 ? "s" : ""}</summary>${diseases.map(d => {
        const mim = d.diseaseCrossReference?.database === "MIM" ? ` <a href="https://www.omim.org/entry/${esc(d.diseaseCrossReference.id)}" target="_blank" rel="noopener">OMIM</a>` : "";
        return `<div class="pdb"><b>${esc(d.diseaseId || "Disease")}</b>${d.acronym ? ` <span class="chip">${esc(d.acronym)}</span>` : ""}${mim}<div class="det">${esc(d.description || "")}</div></div>`;
      }).join("")}</details>`
    : `<div class="muted-s">No disease associations annotated.</div>`;

  const links = [
    ["UniProt", `https://www.uniprot.org/uniprotkb/${id}`],
    ["AlphaFold model", `https://www.alphafold.ebi.ac.uk/entry/${id}`],
    ["InterPro", `https://www.ebi.ac.uk/interpro/protein/UniProt/${id}/`],
    ["STRING", `https://string-db.org/cgi/network?identifier=${g}&species=${tax}`],
    ["NCBI Gene", `https://www.ncbi.nlm.nih.gov/gene/?term=${g}%20AND%20${tax}%5BTaxonomy%20ID%5D`],
    ["Ensembl", `https://www.ensembl.org/Multi/Search/Results?q=${g}`],
    ["PDBe-KB", `https://www.ebi.ac.uk/pdbe/pdbe-kb/proteins/${id}`],
    ...xr("KEGG").slice(0, 1).map(x => ["KEGG", `https://www.genome.jp/entry/${x.id}`]),
    ...xr("ChEMBL").slice(0, 1).map(x => ["ChEMBL drug target", `https://www.ebi.ac.uk/chembl/target_report_card/${x.id}/`]),
    ...xr("DrugBank").slice(0, 1).map(x => ["DrugBank", `https://go.drugbank.com/bio_entities/${x.id}`]),
    ...xr("OpenTargets").slice(0, 1).map(x => ["Open Targets", `https://platform.opentargets.org/target/${x.id}`]),
    ...(tax === 9606 ? [["Protein Atlas", `https://www.proteinatlas.org/search/${g}`]] : []),
    ...(tax === 9606 && gene ? [["ClinVar", `https://www.ncbi.nlm.nih.gov/clinvar/?term=${g}%5Bgene%5D`], ["gnomAD", `https://gnomad.broadinstitute.org/gene/${g}?dataset=gnomad_r4`], ["GeneCards", `https://www.genecards.org/cgi-bin/carddisp.pl?gene=${g}`]] : [])
  ].map(([t, u]) => `<a href="${u}" target="_blank" rel="noopener">${t}</a>`).join("");

  return `<article class="hit">
    <div class="d-flex flex-wrap justify-content-between gap-2">
      <div><h2>${esc(name)}</h2>
        <div class="hit-meta">${gene ? `<b>${esc(gene)}</b> in ` : ""}<em>${esc(e.organism?.scientificName || "unknown organism")}</em></div>
        <div class="muted-s">${[`${esc(L)} aa`, kda, ec && "EC " + esc(ec), iso > 1 && iso + " isoforms", e.annotationScore && "Annotation score " + e.annotationScore + "/5", syn && "Also called " + esc(syn), loc && "Location: " + esc(loc)].filter(Boolean).join(", ")}</div></div>
      <div class="d-flex gap-2 align-items-start flex-wrap">
        <span class="badge-s ${reviewed ? "rev" : ""}">${reviewed ? "Reviewed" : "Unreviewed"}</span>
        <button class="chip-btn" data-copy="${esc(id)}" title="Copy UniProt ID">${esc(id)}</button>
      </div>
    </div>
    ${fn ? `<div class="sec"><h3>Function</h3><p class="fn" data-fn title="Click to expand or collapse">${esc(fn)}</p></div>` : ""}
    ${sec("Biochemistry and expression", extra)}
    <div class="sec"><h3>Disease relevance</h3>${disHtml}</div>
    <div class="sec"><h3>Structures</h3>${structures}</div>
    <div class="sec"><h3>Sequence and domains</h3>
      <div class="d-flex align-items-center gap-3 mb-1"><button class="btn btn-sm btn-outline-secondary" data-seq="${esc(id)}">View sequence</button>
        <span class="muted-s">${esc(e.sequence?.length ?? "?")} amino acids</span></div>
      ${track}${feats.length ? `<details ${feats.length <= 4 ? "open" : ""}><summary>${feats.length} domain${feats.length > 1 ? "s" : ""} and regions <span class="muted-s">with boundaries</span></summary>${featRows}</details>` : `<div class="muted-s">No domain annotations.</div>`}</div>
    ${sec("Active and binding sites", fold(sites.length, "sites", sites))}
    ${sec("Modifications", fold(ptm.length, "modified sites", ptm))}
    ${sec("Natural variants", fold(vars.length, "variants", vars, 15))}
    ${sec("Mutagenesis (lab-made changes)", fold(mut.length, "changes", mut, 15))}
    ${sec("Interactions", (subunit ? `<p class="fn" data-fn title="Click to expand or collapse">${esc(subunit)}</p>` : "") + (partners.length ? `<details ${partners.length <= 8 ? "open" : ""}><summary>${partners.length} interaction partners</summary><div class="chips">${partners.slice(0, 60).join("")}</div></details>` : ""))}
    ${sec("Keywords", kw.length ? `<div class="chips">${kw.join("")}</div>` : "")}
    ${sec("Gene Ontology", goHtml)}
    ${sec("Pathways", react.length ? `<details><summary>${react.length} Reactome pathways</summary><div class="chips">${react.slice(0, 30).join("")}</div></details>` : "")}
    ${sec("Publications", pubs.length ? `<details><summary>${cites.length} publications <span class="muted-s">newest 5 shown</span></summary>${pubs.join("")}<div class="mt-1"><a href="https://www.uniprot.org/uniprotkb/${esc(id)}/publications" target="_blank" rel="noopener">All publications on UniProt</a></div></details>` : "")}
    <div class="sec links"><h3>Links</h3>${links}</div>
  </article>`;
}

// ====== Clicks: sequence, PDB details, copy, examples ======
document.addEventListener("click", async e => {
  const b = e.target.closest("[data-seq],[data-pdb],[data-copy],[data-ex],[data-fn]");
  if (!b) return;
  if (b.hasAttribute("data-fn")) { b.classList.toggle("open"); return; }
  if (b.dataset.ex) {
    const [q, f] = b.dataset.ex.split("|");
    $("query").value = q; $("field").value = f; orgIn.value = ""; orgId = "";
    $("searchForm").requestSubmit();
  } else if (b.dataset.copy) {
    await navigator.clipboard?.writeText(b.dataset.copy);
    const t = b.textContent; b.textContent = "Copied"; setTimeout(() => b.textContent = t, 1200);
  } else if (b.dataset.seq) {
    fastaId = b.dataset.seq; fasta = ""; $("seqTitle").textContent = "Sequence " + fastaId;
    $("sequenceContent").textContent = "Loading sequence...";
    bootstrap.Modal.getOrCreateInstance($("sequenceModal")).show();
    try {
      fasta = await fetch(`${UNIPROT}/uniprotkb/${encodeURIComponent(fastaId)}.fasta`).then(r => r.text());
      $("sequenceContent").textContent = fasta;
    } catch { $("sequenceContent").textContent = "Could not load the sequence. Close this window and try again."; }
  } else if (b.dataset.pdb) {
    const out = b.closest(".pdb").querySelector(".det");
    out.innerHTML = `<span class="spinner"></span> Loading`;
    try {
      const pid = b.dataset.pdb;
      const r = await fetch(`https://data.rcsb.org/rest/v1/core/entry/${encodeURIComponent(pid)}`);
      if (!r.ok) throw 0;
      const d = await r.json(), c = d.rcsb_primary_citation || {};
      let lig = [];
      try {
        const g = await fetch("https://data.rcsb.org/graphql", { method: "POST", headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ query: `{entry(entry_id:"${pid}"){nonpolymer_entities{nonpolymer_comp{chem_comp{id name}}}}}` }) });
        lig = ((await g.json()).data?.entry?.nonpolymer_entities || []).map(n => n.nonpolymer_comp?.chem_comp).filter(Boolean);
      } catch {}
      const res = d.rcsb_entry_info?.resolution_combined?.[0], rel = d.rcsb_accession_info?.initial_release_date;
      let doi = c.pdbx_database_id_doi;
      if (!doi && c.pdbx_database_id_pubmed) {
        try {
          const q = await fetch(`https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:${encodeURIComponent(c.pdbx_database_id_pubmed)}%20AND%20SRC:MED&format=json&resultType=lite`);
          doi = (await q.json()).resultList?.result?.[0]?.doi || "";
        } catch {}
      }
      out.innerHTML = `<div>${esc(d.struct?.title || "No title available")}</div>` +
        `<div>${[d.exptl?.[0]?.method, res && res + " A", rel && "released " + rel.slice(0, 10)].filter(Boolean).map(esc).join(", ")}</div>` +
        (c.title ? `<div>Paper: ${esc(c.title)} <span class="muted-s">${esc([c.journal_abbrev, c.year].filter(Boolean).join(" "))}</span></div>` : "") +
        (doi ? `<div>DOI <a href="https://doi.org/${esc(doi)}" target="_blank" rel="noopener">https://doi.org/${esc(doi)}</a></div>` : "") +
        (c.pdbx_database_id_pubmed ? `<div>PubMed <a href="https://pubmed.ncbi.nlm.nih.gov/${esc(c.pdbx_database_id_pubmed)}" target="_blank" rel="noopener">${esc(c.pdbx_database_id_pubmed)}</a></div>` : "") +
        (lig.length ? `<div class="mt-1">Ligands (${lig.length})</div><div class="chips">${lig.slice(0, 12).map(l => `<a class="chip" href="https://www.rcsb.org/ligand/${esc(l.id)}" target="_blank" rel="noopener" title="${esc(l.name || "")}">${esc(l.id)}${l.name ? " " + esc(l.name.slice(0, 28)) : ""}</a>`).join("")}</div>` : "");
    } catch { out.textContent = "Could not load details for " + b.dataset.pdb + ". Try again."; }
  }
});
$("copySeq").onclick = async e => { await navigator.clipboard?.writeText(fasta); e.target.textContent = "Copied"; setTimeout(() => e.target.textContent = "Copy FASTA", 1200); };
$("dlSeq").onclick = () => {
  const a = document.createElement("a");
  a.href = URL.createObjectURL(new Blob([fasta], { type: "text/plain" })); a.download = fastaId + ".fasta"; a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
};

// ====== Restore a shared search from the address bar ======
(() => {
  const p = new URLSearchParams(location.search);
  if (!p.get("q")) return;
  $("query").value = p.get("q"); $("field").value = p.get("f") === "protein" ? "protein" : "gene";
  if (p.get("o")) { orgId = p.get("o"); orgIn.value = p.get("on") || ""; }
  $("reviewed").checked = !p.get("all");
  $("searchForm").requestSubmit();
})();
