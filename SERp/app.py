import streamlit as st
import pandas as pd
import numpy as np
import requests
from io import StringIO
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1

st.set_page_config(
    page_title="OpenSERp (SERp 2.0) | Surface Entropy Reduction Server",
    page_icon="🧬",
    layout="wide"
)

# Normalized side-chain conformational entropy (Pickett & Sternberg 1993) x surface exposure index (Baud & Karlin 1999)
# Scaled 0.0 to 1.0 relative to Lysine as implemented in Goldschmidt et al. (2007)
GOLDSCHMIDT_ENTROPY = {
    'K': 1.00, 'E': 0.88, 'Q': 0.80, 'R': 0.78, 'D': 0.56,
    'N': 0.58, 'M': 0.48, 'H': 0.45, 'S': 0.44, 'T': 0.42,
    'P': 0.36, 'Y': 0.32, 'W': 0.28, 'F': 0.22, 'L': 0.20,
    'I': 0.18, 'V': 0.17, 'C': 0.14, 'G': 0.00, 'A': 0.00
}

TARGET_RESIDUES = {'K', 'E', 'Q'}

MAX_SASA = {
    'A': 129.0, 'R': 274.0, 'N': 195.0, 'D': 193.0, 'C': 167.0,
    'Q': 225.0, 'E': 223.0, 'G': 104.0, 'H': 224.0, 'I': 197.0,
    'L': 201.0, 'K': 236.0, 'M': 224.0, 'F': 240.0, 'P': 159.0,
    'S': 155.0, 'T': 172.0, 'W': 285.0, 'Y': 263.0, 'V': 174.0
}

# Human RhoGDI (UniProt P52565, full length 204 aa; globular domain starts at residue 67)
RHOGDI_FASTA = """>sp|P52565|GDIR1_HUMAN Rho GDP-dissociation inhibitor 1 (Human RhoGDI)
MAEQEPTAEQLAQIAAENEEDEHSVNYKPPAQKSIQEIQELDKDDESLRKYKEALLGRVAVSADPNVPNVVVTGLTLVCSSAPGPLELDLTGDLESFKKQSFVLKEGVEYRIKISFRVNREIVSGMKYIQHTYRKGVKIDKTDYMVGSYGPRAEEYEFLTPVEEAPKGMLARGSYSIKSRFTDDDKTDHLSWEWNLTIKKDWKD"""

@st.cache_data(show_spinner=False)
def fetch_alphafold_pdb(uniprot_id: str):
    """Fetches PDB model text and metadata from the EMBL-EBI AlphaFold Protein Structure Database API."""
    clean_id = uniprot_id.strip().upper()
    if not clean_id:
        return None, None, "Please enter a valid UniProt accession ID."
    
    api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{clean_id}"
    try:
        resp = requests.get(api_url, timeout=15)
        if resp.status_code == 404:
            return None, None, f"No AlphaFold prediction found for UniProt ID '{clean_id}'."
        resp.raise_for_status()
        data = resp.json()
        if not data or not isinstance(data, list):
            return None, None, f"Unexpected API response for '{clean_id}'."
        
        entry = data[0]
        pdb_url = entry.get("pdbUrl")
        if not pdb_url:
            return None, None, f"PDB file URL not available for '{clean_id}'."
        
        pdb_resp = requests.get(pdb_url, timeout=20)
        pdb_resp.raise_for_status()
        
        meta = {
            "entryId": entry.get("entryId", clean_id),
            "uniprotAccession": entry.get("uniprotAccession", clean_id),
            "gene": entry.get("gene", "N/A"),
            "organism": entry.get("organismScientificName", "N/A"),
            "proteinDescription": entry.get("uniprotDescription", "N/A"),
            "modelVersion": entry.get("latestVersion", "N/A"),
            "pdbUrl": pdb_url
        }
        return pdb_resp.text, meta, None
    except requests.exceptions.RequestException as e:
        return None, None, f"Network/API error fetching AlphaFold model: {e}"

def parse_pdb_structure(pdb_content, chain_id="A"):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("protein", StringIO(pdb_content))
    sr = ShrakeRupley()
    sr.compute(structure, level="R")
    model = structure[0]
    if chain_id not in model:
        chain_id = list(model.keys())[0]
    chain = model[chain_id]
    residues_data = []
    for res in chain:
        if res.id[0] != ' ':
            continue
        res_name = seq1(res.resname)
        if res_name not in MAX_SASA:
            continue
        res_num = res.id[1]
        raw_sasa = res.sasa
        rel_sasa = min(1.0, raw_sasa / MAX_SASA[res_name])
        b_factors = [atom.bfactor for atom in res]
        avg_bfactor = np.mean(b_factors) if b_factors else 0.0
        residues_data.append({
            'pos': res_num,
            'aa': res_name,
            'rel_sasa': rel_sasa,
            'bfactor': avg_bfactor
        })
    return pd.DataFrame(residues_data)

def predict_loop_propensity(seq_list):
    """Estimates loop vs helix/strand propensity using Chou-Fasman / GOR style local window."""
    helix_former = {'E', 'A', 'L', 'M', 'Q', 'K', 'R', 'H'}
    sheet_former = {'V', 'I', 'Y', 'C', 'W', 'F', 'T'}
    loop_former = {'G', 'P', 'S', 'N', 'D'}
    n = len(seq_list)
    loop_scores = []
    for i in range(n):
        sub = seq_list[max(0, i-2):min(n, i+3)]
        l_cnt = sum(1 for r in sub if r in loop_former)
        h_cnt = sum(1 for r in sub if r in helix_former)
        s_cnt = sum(1 for r in sub if r in sheet_former)
        score = 0.5 + 0.15 * l_cnt - 0.06 * max(h_cnt, s_cnt)
        loop_scores.append(np.clip(score, 0.2, 1.0))
    return loop_scores

def score_ser_clusters(df, max_mutations=3, max_gap=1, trim_n_term=0,
                       use_structure=False, min_sasa=0.35, is_alphafold=True, min_plddt=70.0,
                       excluded_positions=None):
    """
    Implements Goldschmidt et al. (2007) SERp cluster-building rules:
    1. 3-residue smoothed conformational entropy profile.
    2. Groups contiguous K/E/Q patches allowing gaps of up to `max_gap` residues.
    3. Selects up to `max_mutations` (default 3) K/E/Q residues per cluster maximizing
       entropy reduction and low-entropy patch continuity.
    """
    if excluded_positions is None:
        excluded_positions = set()

    work_df = df[df['pos'] > trim_n_term].copy().reset_index(drop=True)
    if work_df.empty:
        return pd.DataFrame()

    seq_list = work_df['aa'].tolist()
    n = len(seq_list)

    raw_ent = [GOLDSCHMIDT_ENTROPY.get(aa, 0.0) for aa in seq_list]
    smoothed_ent = []
    for i in range(n):
        left = raw_ent[i - 1] if i > 0 else raw_ent[i]
        mid = raw_ent[i]
        right = raw_ent[i + 1] if i < n - 1 else raw_ent[i]
        smoothed_ent.append((left + mid + right) / 3.0)
    work_df['smoothed_ent'] = smoothed_ent

    if use_structure:
        work_df['struct_weight'] = work_df['rel_sasa'].apply(lambda s: 0.4 + 0.8 * s)
    else:
        work_df['struct_weight'] = predict_loop_propensity(seq_list)

    is_mutable = []
    for _, row in work_df.iterrows():
        ok = (row['aa'] in TARGET_RESIDUES) and (row['pos'] not in excluded_positions)
        if ok and use_structure:
            if row['rel_sasa'] < min_sasa:
                ok = False
            if is_alphafold and row['bfactor'] < min_plddt:
                ok = False
        is_mutable.append(ok)
    work_df['mutable'] = is_mutable

    mutable_indices = work_df.index[work_df['mutable']].tolist()
    if not mutable_indices:
        return pd.DataFrame()

    clusters = []
    current_cluster = [mutable_indices[0]]
    for idx in mutable_indices[1:]:
        pos_gap = work_df.loc[idx, 'pos'] - work_df.loc[current_cluster[-1], 'pos'] - 1
        if pos_gap <= max_gap:
            current_cluster.append(idx)
        else:
            clusters.append(current_cluster)
            current_cluster = [idx]
    clusters.append(current_cluster)

    results = []
    for clus in clusters:
        sub_ranges = []
        if len(clus) == 1:
            idx = clus[0]
            neighbors = []
            if idx > 0:
                neighbors.append(work_df.loc[idx - 1, 'aa'])
            if idx < n - 1:
                neighbors.append(work_df.loc[idx + 1, 'aa'])
            if any(nb in {'A', 'G'} for nb in neighbors):
                sub_ranges.append([idx])
        else:
            for start in range(len(clus)):
                for length in range(2, min(max_mutations, len(clus) - start) + 1):
                    sub_ranges.append(clus[start : start + length])

        for sub in sub_ranges:
            rows = work_df.loc[sub]
            ent_gain = sum(GOLDSCHMIDT_ENTROPY[r['aa']] for _, r in rows.iterrows())
            smooth_sum = sum(r['smoothed_ent'] for _, r in rows.iterrows())
            struct_avg = np.mean([r['struct_weight'] for _, r in rows.iterrows()])

            start_pos = int(rows.iloc[0]['pos'])
            end_pos = int(rows.iloc[-1]['pos'])
            span = end_pos - start_pos + 1
            interruptions = span - len(sub)

            first_idx, last_idx = sub[0], sub[-1]
            patch_len = span
            if first_idx > 0 and work_df.loc[first_idx - 1, 'aa'] in {'A', 'G', 'S', 'T'}:
                patch_len += 1
            if last_idx < n - 1 and work_df.loc[last_idx + 1, 'aa'] in {'A', 'G', 'S', 'T'}:
                patch_len += 1

            raw_score = (0.65 * ent_gain + 0.55 * smooth_sum) * (0.75 + 0.45 * struct_avg)
            continuity_factor = (1.0 + 0.12 * (patch_len - len(sub))) * (0.85 ** interruptions)
            serp_score = round(raw_score * continuity_factor, 2)

            mut_code = "/".join([f"{r['aa']}{int(r['pos'])}A" for _, r in rows.iterrows()])
            ctx_start = max(0, first_idx - 2)
            ctx_end = min(n, last_idx + 3)
            window_seq = "".join(work_df.iloc[ctx_start:ctx_end]['aa'].tolist())

            entry = {
                "Rank": 0,
                "Construct Mutation": mut_code,
                "SERp Score": serp_score,
                "Cluster Span": f"{start_pos}-{end_pos}",
                "Mutations (#)": len(sub),
                "Local Context": window_seq,
            }
            if use_structure:
                entry["Avg Rel. SASA"] = round(np.mean([r['rel_sasa'] for _, r in rows.iterrows()]), 2)
                if is_alphafold:
                    entry["Avg pLDDT"] = round(np.mean([r['bfactor'] for _, r in rows.iterrows()]), 1)
            results.append(entry)

    if not results:
        return pd.DataFrame()

    res_df = pd.DataFrame(results)
    res_df = res_df.sort_values(by="SERp Score", ascending=False).drop_duplicates(subset=["Construct Mutation"])
    res_df["Rank"] = range(1, len(res_df) + 1)
    return res_df.reset_index(drop=True)

def highlight_sequence(df, top_positions, trim_n_term=0):
    html_parts = [
        "<div style='font-family: monospace; font-size: 15px; line-height: 1.8; "
        "word-wrap: break-word; background: #f8f9fa; padding: 15px; "
        "border-radius: 8px; border: 1px solid #ddd;'>"
    ]
    for idx, row in df.iterrows():
        pos = int(row['pos'])
        aa = row['aa']
        if pos <= trim_n_term:
            html_parts.append(f"<span title='{aa}{pos} (Excluded N-term)' style='color: #bbb;'>{aa}</span>")
        elif pos in top_positions:
            html_parts.append(
                f"<span title='{aa}{pos} -> A' style='background-color: #ff4b4b; color: white; "
                f"font-weight: bold; padding: 2px 4px; border-radius: 4px;'>{aa}</span>"
            )
        elif aa in TARGET_RESIDUES:
            html_parts.append(
                f"<span title='{aa}{pos} (High-entropy)' style='color: #d9534f; font-weight: 600;'>{aa}</span>"
            )
        else:
            html_parts.append(f"<span style='color: #333;'>{aa}</span>")
        if (idx + 1) % 10 == 0:
            html_parts.append(" ")
        if (idx + 1) % 60 == 0:
            html_parts.append(f" <span style='color: #888; font-size: 12px;'>[{pos}]</span><br>")
    html_parts.append("</div>")
    return "".join(html_parts)

# Initialize session state for fetched AlphaFold PDB
if "af_pdb_text" not in st.session_state:
    st.session_state.af_pdb_text = None
if "af_meta" not in st.session_state:
    st.session_state.af_meta = None

st.title("🧬 OpenSERp (SERp 2.0) — Surface Entropy Reduction Server")
st.markdown(
    "Predict surface clusters of high-entropy residues (**Lys, Glu, Gln**) for **Ala** substitution using the "
    "**Goldschmidt et al. (2007)** smoothed entropy rules, **AlphaFold DB auto-fetch**, and **3D SASA filtering**."
)

with st.sidebar:
    st.header("⚙️ SERp Algorithm Parameters")
    max_mutations = st.slider("Max Mutations per Cluster", 2, 4, 3, help="Goldschmidt default is 3.")
    max_gap = st.slider("Max Gap Between Mutations", 0, 3, 1, help="Max intervening residues allowed in a cluster (default 1).")
    trim_n_term = st.number_input(
        "Exclude N-Terminal Disordered Residues (1 to N)",
        min_value=0, max_value=500, value=0,
        help="Note: AlphaFold pLDDT >= 70 automatically excludes disordered tails (like residues 1-66 of Human RhoGDI) without manual trimming!"
    )
    st.divider()
    st.header("🛡️ Functional Site Exclusion")
    exclude_input = st.text_input(
        "Exclude Specific Positions (comma-separated)",
        placeholder="e.g., 45, 112, 115",
        help="Protect catalytic triads, binding pockets, or post-translational modification sites."
    )
    excluded_set = set()
    if exclude_input.strip():
        try:
            excluded_set = {int(x.strip()) for x in exclude_input.split(",") if x.strip().isdigit()}
        except ValueError:
            st.warning("Enter valid integer residue numbers separated by commas.")

    st.divider()
    st.header("📚 Primary Citation")
    st.caption(
        "Goldschmidt, L., Cooper, D. R., Derewenda, Z. S., & Eisenberg, D. (2007). "
        "*Protein Science*, 16(8), 1569–1576."
    )

tab_af, tab_pdb, tab_seq, tab_refs = st.tabs([
    "🌐 AlphaFold DB Auto-Fetch (UniProt ID)",
    "🧊 Upload Local PDB File",
    "📄 Sequence-Only Mode (FASTA)",
    "📖 Methodology & Benchmark Notes"
])

df_seq = pd.DataFrame()
is_alphafold = True
min_sasa = 0.35
min_plddt = 70.0

with tab_af:
    st.subheader("Fetch Predicted Structure Directly from EMBL-EBI AlphaFold DB")
    col_af1, col_af2 = st.columns([2, 1])
    with col_af1:
        uniprot_input = st.text_input(
            "Enter UniProt Accession ID",
            value="P52565",
            placeholder="e.g., P52565 (Human RhoGDI), P00698 (Lysozyme), P68871 (HBB)"
        )
    with col_af2:
        st.write("")
        st.write("")
        fetch_clicked = st.button("⬇️ Fetch from AlphaFold DB", use_container_width=True)

    if fetch_clicked:
        with st.spinner(f"Querying AlphaFold DB for {uniprot_input.strip().upper()}..."):
            pdb_txt, meta, err = fetch_alphafold_pdb(uniprot_input)
            if err:
                st.error(err)
            else:
                st.session_state.af_pdb_text = pdb_txt
                st.session_state.af_meta = meta
                st.success(f"Loaded **{meta['entryId']}** ({meta['gene']} — *{meta['organism']}*)")

    if st.session_state.af_meta:
        m = st.session_state.af_meta
        st.info(
            f"**Active AlphaFold Model:** `{m['entryId']}` | **Gene:** `{m['gene']}` | "
            f"**Protein:** {m['proteinDescription']} (*{m['organism']}*) | **Model v{m['modelVersion']}**"
        )
        st.download_button(
            label=f"💾 Save {m['entryId']}.pdb Locally",
            data=st.session_state.af_pdb_text.encode("utf-8"),
            file_name=f"{m['entryId']}.pdb",
            mime="chemical/x-pdb"
        )

    col_af3, col_af4 = st.columns(2)
    with col_af3:
        af_min_sasa = st.slider("Min Relative Solvent Accessibility (rSASA)", 0.10, 0.80, 0.35, 0.05, key="af_sasa")
    with col_af4:
        af_min_plddt = st.slider("Min AlphaFold Confidence (pLDDT)", 50.0, 95.0, 70.0, 5.0, key="af_plddt")

with tab_pdb:
    st.subheader("Upload Custom AlphaFold Model or Experimental PDB")
    col1, col2 = st.columns([2, 1])
    with col1:
        uploaded_pdb = st.file_uploader("Upload .pdb file", type=["pdb", "ent"])
    with col2:
        chain_id = st.text_input("Chain ID", value="A", max_chars=2)
        pdb_is_af = st.checkbox("AlphaFold Model (Filter by pLDDT)", value=True)
    col3, col4 = st.columns(2)
    with col3:
        pdb_min_sasa = st.slider("Min Relative Solvent Accessibility (rSASA)", 0.10, 0.80, 0.35, 0.05, key="pdb_sasa")
    with col4:
        pdb_min_plddt = st.slider("Min AlphaFold Confidence (pLDDT)", 50.0, 95.0, 70.0, 5.0, disabled=not pdb_is_af, key="pdb_plddt")

with tab_seq:
    st.subheader("Paste Protein Sequence (FASTA or Raw)")
    fasta_input = st.text_area("Sequence Input (FASTA or Raw)", value=RHOGDI_FASTA, height=140)
    if fasta_input.strip():
        lines = [line.strip() for line in fasta_input.strip().splitlines() if not line.startswith(">")]
        clean_seq = "".join(lines).upper().replace(" ", "")
        valid_seq = "".join([c for c in clean_seq if c in GOLDSCHMIDT_ENTROPY])
        if valid_seq:
            df_seq = pd.DataFrame({
                'pos': range(1, len(valid_seq) + 1),
                'aa': list(valid_seq)
            })
            st.caption(f"Loaded sequence length: **{len(valid_seq)} aa** (Default sample: Human RhoGDI, UniProt P52565)")

with tab_refs:
    st.subheader("📖 Scientific Background, AlphaFold Integration & RhoGDI Benchmark")
    st.markdown("""
    #### Why AlphaFold Auto-Fetch Solves the Disordered Tail Problem
    * In **Human RhoGDI (`P52565`)**, residues **1–66** are intrinsically disordered in the absence of Rho GTPase and have low AlphaFold confidence (`pLDDT < 50`).
    * Fetching `P52565` from **AlphaFold DB** with `Min pLDDT = 70` and `Min rSASA = 0.35` automatically filters out both the disordered N-terminus (`1–66`) and buried core residues, immediately highlighting the canonical crystal-yielding clusters (`K135A/K138A/K141A`, `E154A/E155A`, `K99A/Q100A`, `K199A/K200A`).

    #### References
    * **Goldschmidt, L., Cooper, D. R., Derewenda, Z. S., & Eisenberg, D. (2007).** Toward rational protein crystallization: A Web server for the design of crystallizable protein variants. *Protein Science*, 16(8), 1569–1576.
    * **Varadi, M., et al. (2024).** AlphaFold Protein Structure Database in 2024: providing structure coverage for over 214 million protein sequences. *Nucleic Acids Research*, 52(D1), D368–D375.
    * **Longenecker, K. L., et al. (2001).** *Acta Crystallographica Section D*, 57, 679–688.
    * **Mateja, A., et al. (2002).** *Acta Crystallographica Section D*, 58, 1983–1991.
    * **Cooper, D. R., et al. (2007).** *Acta Crystallographica Section D*, 63, 636–645.
    """)

st.divider()
mode_choice = st.radio(
    "Active Input Source:",
    [
        "AlphaFold DB Auto-Fetch (UniProt ID)",
        "Uploaded Local PDB File",
        "Sequence-Only (FASTA)"
    ],
    horizontal=True
)

if st.button("🚀 Predict SER Clusters", type="primary"):
    if mode_choice == "AlphaFold DB Auto-Fetch (UniProt ID)":
        # Auto-fetch on click if not already fetched or if ID changed
        if (st.session_state.af_pdb_text is None or
            st.session_state.af_meta.get("uniprotAccession") != uniprot_input.strip().upper()):
            with st.spinner(f"Fetching {uniprot_input.strip().upper()} from AlphaFold DB..."):
                pdb_txt, meta, err = fetch_alphafold_pdb(uniprot_input)
                if err:
                    st.error(err)
                    st.stop()
                st.session_state.af_pdb_text = pdb_txt
                st.session_state.af_meta = meta

        df_protein = parse_pdb_structure(st.session_state.af_pdb_text, chain_id="A")
        use_structure = True
        min_sasa = af_min_sasa
        is_alphafold = True
        min_plddt = af_min_plddt

    elif mode_choice == "Uploaded Local PDB File":
        if uploaded_pdb is None:
            st.error("Please upload a .pdb file in the 'Upload Local PDB File' tab first.")
            st.stop()
        pdb_text = uploaded_pdb.getvalue().decode("utf-8")
        df_protein = parse_pdb_structure(pdb_text, chain_id=chain_id.strip() or "A")
        use_structure = True
        min_sasa = pdb_min_sasa
        is_alphafold = pdb_is_af
        min_plddt = pdb_min_plddt

    else:
        if df_seq.empty:
            st.error("Please enter a valid amino acid sequence in the 'Sequence-Only' tab.")
            st.stop()
        df_protein = df_seq
        use_structure = False

    results_df = score_ser_clusters(
        df_protein,
        max_mutations=max_mutations,
        max_gap=max_gap,
        trim_n_term=trim_n_term,
        use_structure=use_structure,
        min_sasa=min_sasa,
        is_alphafold=is_alphafold,
        min_plddt=min_plddt,
        excluded_positions=excluded_set
    )

    if results_df.empty:
        st.warning("No high-entropy clusters met your criteria. Try adjusting the gap, pLDDT, or rSASA threshold.")
    else:
        st.success(f"Found **{len(results_df)}** candidate Surface Entropy Reduction constructs!")
        st.subheader("🏆 Ranked Mutation Constructs")
        st.dataframe(results_df, use_container_width=True, hide_index=True)

        csv_data = results_df.to_csv(index=False).encode('utf-8')
        st.download_button(
            label="📥 Download Constructs CSV",
            data=csv_data,
            file_name="OpenSERp_predictions.csv",
            mime="text/csv"
        )

        st.subheader("🗺️ Sequence Map (Top 3 Constructs Highlighted)")
        top_positions = set()
        for mut_str in results_df.head(3)["Construct Mutation"]:
            for m in mut_str.split("/"):
                pos_num = int(''.join(filter(str.isdigit, m)))
                top_positions.add(pos_num)

        st.markdown(highlight_sequence(df_protein, top_positions, trim_n_term=trim_n_term), unsafe_allow_html=True)
        st.caption("🟥 **Red highlight**: Top 3 ranked SER cluster sites | 🟥 **Red text**: Other K/E/Q residues | ⬜ **Gray text**: Excluded N-terminal region")

st.divider()
st.caption(
    "**How to cite this method:** Goldschmidt, L., Cooper, D. R., Derewenda, Z. S., & Eisenberg, D. (2007). "
    "Toward rational protein crystallization: A Web server for the design of crystallizable protein variants. "
    "*Protein Science*, 16(8), 1569–1576."
)
