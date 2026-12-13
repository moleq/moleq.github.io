import streamlit as st
import pandas as pd
import numpy as np
from io import StringIO
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1

st.set_page_config(
    page_title="SERp 2.0 | Surface Entropy Reduction Server",
    page_icon="🧬",
    layout="wide"
)

SIDECHAIN_ENTROPY = {
    'K': 2.13, 'E': 1.65, 'Q': 1.54, 'R': 2.13, 'M': 1.61,
    'D': 0.81, 'N': 0.81, 'L': 0.85, 'I': 0.75, 'H': 0.81,
    'F': 0.58, 'Y': 0.99, 'W': 0.97, 'T': 0.59, 'S': 0.61,
    'V': 0.50, 'C': 0.59, 'A': 0.00, 'G': 0.00, 'P': 0.00
}

TARGET_RESIDUES = {'K', 'E', 'Q'}

MAX_SASA = {
    'A': 129.0, 'R': 274.0, 'N': 195.0, 'D': 193.0, 'C': 167.0,
    'Q': 225.0, 'E': 223.0, 'G': 104.0, 'H': 224.0, 'I': 197.0,
    'L': 201.0, 'K': 236.0, 'M': 224.0, 'F': 240.0, 'P': 159.0,
    'S': 155.0, 'T': 172.0, 'W': 285.0, 'Y': 263.0, 'V': 174.0
}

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

def score_ser_clusters(df, window_size=5, min_targets=2, max_mutations=3,
                       use_structure=False, min_sasa=0.35, is_alphafold=True, min_plddt=70.0,
                       excluded_positions=None):
    if excluded_positions is None:
        excluded_positions = set()
    results = []
    n = len(df)
    for i in range(n - window_size + 1):
        window = df.iloc[i : i + window_size]
        candidates = []
        for _, row in window.iterrows():
            if row['pos'] in excluded_positions:
                continue
            if row['aa'] not in TARGET_RESIDUES:
                continue
            if use_structure:
                if row['rel_sasa'] < min_sasa:
                    continue
                if is_alphafold and row['bfactor'] < min_plddt:
                    continue
            candidates.append(row)
        if len(candidates) < min_targets:
            continue
        candidates.sort(
            key=lambda r: (SIDECHAIN_ENTROPY[r['aa']], r.get('rel_sasa', 0.5)),
            reverse=True
        )
        selected = candidates[:max_mutations]
        selected.sort(key=lambda r: r['pos'])
        total_entropy = sum(SIDECHAIN_ENTROPY[r['aa']] for r in selected)
        span = selected[-1]['pos'] - selected[0]['pos'] + 1
        compactness_bonus = 1.0 + (0.15 * (len(selected) / span))
        pg_count = sum(1 for _, r in window.iterrows() if r['aa'] in {'P', 'G'})
        pg_penalty = max(0.7, 1.0 - (0.08 * pg_count))
        sasa_multiplier = 1.0
        if use_structure:
            avg_sasa = np.mean([r['rel_sasa'] for r in selected])
            sasa_multiplier = 0.8 + (0.6 * avg_sasa)
        serp_score = round(total_entropy * compactness_bonus * pg_penalty * sasa_multiplier, 2)
        mut_code = "/".join([f"{r['aa']}{int(r['pos'])}A" for r in selected])
        window_seq = "".join(window['aa'].tolist())
        entry = {
            "Rank": 0,
            "Construct Mutation": mut_code,
            "SERp Score": serp_score,
            "Cluster Span": f"{int(selected[0]['pos'])}-{int(selected[-1]['pos'])}",
            "Mutations (#)": len(selected),
            "Window Sequence": window_seq,
        }
        if use_structure:
            entry["Avg Rel. SASA"] = round(np.mean([r['rel_sasa'] for r in selected]), 2)
            if is_alphafold:
                entry["Avg pLDDT"] = round(np.mean([r['bfactor'] for r in selected]), 1)
        results.append(entry)
    if not results:
        return pd.DataFrame()
    res_df = pd.DataFrame(results)
    res_df = res_df.sort_values(by="SERp Score", ascending=False).drop_duplicates(subset=["Construct Mutation"])
    res_df["Rank"] = range(1, len(res_df) + 1)
    return res_df.reset_index(drop=True)

def highlight_sequence(df, top_positions):
    html_parts = [
        "<div style='font-family: monospace; font-size: 15px; line-height: 1.8; "
        "word-wrap: break-word; background: #f8f9fa; padding: 15px; "
        "border-radius: 8px; border: 1px solid #ddd;'>"
    ]
    for idx, row in df.iterrows():
        pos = int(row['pos'])
        aa = row['aa']
        if pos in top_positions:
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

st.title("🧬 SERp 2.0 — Surface Entropy Reduction Server")
st.markdown(
    "Identify high-entropy surface clusters (**Lys, Glu, Gln**) for **Ala** substitution to promote protein crystallization. "
    "Supports both classic **FASTA sequence mode** and **AlphaFold/PDB structure-guided filtering**."
)

with st.sidebar:
    st.header("⚙️ Algorithm Parameters")
    window_size = st.slider("Sliding Window Size (residues)", 4, 8, 5)
    min_targets = st.slider("Min Target Residues per Cluster", 2, 4, 2)
    max_mutations = st.slider("Max Simultaneous Ala Mutations", 2, 4, 3)
    st.divider()
    st.header("🛡️ Functional Site Exclusion")
    exclude_input = st.text_input(
        "Exclude Residue Positions (comma-separated)",
        placeholder="e.g., 45, 112, 115, 204",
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

tab_seq, tab_pdb, tab_refs = st.tabs([
    "📄 Sequence-Only Mode (FASTA)",
    "🧊 Structure-Guided Mode (AlphaFold / PDB)",
    "📖 Methodology & References"
])

df_seq = pd.DataFrame()
is_alphafold = True
min_sasa = 0.35
min_plddt = 70.0

with tab_seq:
    st.subheader("Paste Protein Sequence (FASTA or Raw)")
    sample_fasta = ">Sample_Target_Protein\nMKTLLLTLVVVTIVCLDLGYTKKEQELKAAVEKLLKKEKQVQELKSSGPDVFLVAGKKEQELK"
    fasta_input = st.text_area("Sequence Input", value=sample_fasta, height=140)
    if fasta_input.strip():
        lines = [line.strip() for line in fasta_input.strip().splitlines() if not line.startswith(">")]
        clean_seq = "".join(lines).upper().replace(" ", "")
        valid_seq = "".join([c for c in clean_seq if c in SIDECHAIN_ENTROPY])
        if valid_seq:
            df_seq = pd.DataFrame({
                'pos': range(1, len(valid_seq) + 1),
                'aa': list(valid_seq)
            })
            st.caption(f"Loaded sequence length: **{len(valid_seq)} aa**")

with tab_pdb:
    st.subheader("Upload AlphaFold Model or Experimental PDB")
    col1, col2 = st.columns([2, 1])
    with col1:
        uploaded_pdb = st.file_uploader("Upload .pdb file", type=["pdb", "ent"])
    with col2:
        chain_id = st.text_input("Chain ID", value="A", max_chars=2)
        is_alphafold = st.checkbox("AlphaFold Model (Filter by pLDDT)", value=True)
    col3, col4 = st.columns(2)
    with col3:
        min_sasa = st.slider("Min Relative Solvent Accessibility (rSASA)", 0.10, 0.80, 0.35, 0.05)
    with col4:
        min_plddt = st.slider("Min AlphaFold Confidence (pLDDT)", 50.0, 95.0, 70.0, 5.0, disabled=not is_alphafold)

with tab_refs:
    st.subheader("📖 Scientific Background & References")
    st.markdown("""
    This server implements the **Surface Entropy Reduction (SER)** prediction strategy, which identifies solvent-exposed clusters of high conformational entropy residues (**Lys, Glu, Gln**) whose mutation to **Ala** reduces the entropic barrier to crystal lattice formation.

    #### 1. Primary SERp Algorithm
    * **Goldschmidt, L., Cooper, D. R., Derewenda, Z. S., & Eisenberg, D. (2007).** Toward rational protein crystallization: A Web server for the design of crystallizable protein variants. *Protein Science*, 16(8), 1569–1576. [PubMed](https://pubmed.ncbi.nlm.nih.gov/17656576/) | [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC2203352/)

    #### 2. Foundational SER Experimental Studies
    * **Longenecker, K. L., Garrard, S. M., Sheffield, P. J., & Derewenda, Z. S. (2001).** Protein crystallization by rational mutagenesis of surface residues: Lys to Ala mutations promote crystallization of RhoGDI. *Acta Crystallographica Section D*, 57(5), 679–688.
    * **Cooper, D. R., Boczek, T., Grelewska, K., Pinkowska, M., Sikorska, M., Zawadzki, M., & Derewenda, Z. S. (2007).** Protein crystallization by surface entropy reduction: Optimization of the SER strategy. *Acta Crystallographica Section D*, 63(5), 636–645. [PubMed](https://pubmed.ncbi.nlm.nih.gov/17452789/)
    * **Derewenda, Z. S. (2004).** Rational protein crystallization by mutational surface engineering. *Structure*, 12(4), 529–535.
    * **Goldschmidt, L., Eisenberg, D., & Derewenda, Z. S. (2014).** Salvage or recovery of failed targets by mutagenesis to reduce surface entropy. *Methods in Molecular Biology*, 1140, 201–209. [PubMed](https://pubmed.ncbi.nlm.nih.gov/24590720/)

    #### 3. Structural & Thermodynamic Scales Used in SERp 2.0
    * **Conformational Entropy Scale:** Creamer, T. P. (2000). Side-chain conformational entropy in protein unfolded states. *Proteins*, 40(3), 443–450.
    * **Solvent Accessible Surface Area (SASA):** Shrake, A., & Rupley, J. A. (1973). Environment and exposure to solvent of protein atoms. *Journal of Molecular Biology*, 79(2), 351–371.
    * **Relative SASA Normalization (Max SASA):** Tien, M. Z., Meyer, A. G., Sydykova, D. K., Spielman, S. J., & Wilke, C. O. (2013). Maximum allowed solvent accessibilities of residues in proteins. *PLoS ONE*, 8(11), e80635.
    """)

st.divider()
mode_choice = st.radio(
    "Active Input Source:",
    ["Sequence-Only (FASTA)", "Uploaded PDB / AlphaFold Structure"],
    horizontal=True
)

if st.button("🚀 Predict SER Clusters", type="primary"):
    if mode_choice == "Uploaded PDB / AlphaFold Structure":
        if uploaded_pdb is None:
            st.error("Please upload a .pdb file in the Structure-Guided tab first.")
            st.stop()
        pdb_text = uploaded_pdb.getvalue().decode("utf-8")
        df_protein = parse_pdb_structure(pdb_text, chain_id=chain_id.strip() or "A")
        use_structure = True
    else:
        if df_seq.empty:
            st.error("Please enter a valid amino acid sequence.")
            st.stop()
        df_protein = df_seq
        use_structure = False

    results_df = score_ser_clusters(
        df_protein,
        window_size=window_size,
        min_targets=min_targets,
        max_mutations=max_mutations,
        use_structure=use_structure,
        min_sasa=min_sasa,
        is_alphafold=is_alphafold,
        min_plddt=min_plddt,
        excluded_positions=excluded_set
    )

    if results_df.empty:
        st.warning("No high-entropy clusters met your criteria. Try lowering the minimum target count or rSASA threshold.")
    else:
        st.success(f"Found **{len(results_df)}** candidate Surface Entropy Reduction constructs!")
        st.subheader("🏆 Ranked Mutation Constructs")
        st.dataframe(results_df, use_container_width=True, hide_index=True)

        csv_data = results_df.to_csv(index=False).encode('utf-8')
        st.download_button(
            label="📥 Download Constructs CSV",
            data=csv_data,
            file_name="SERp_2_predictions.csv",
            mime="text/csv"
        )

        st.subheader("🗺️ Sequence Map (Top 3 Constructs Highlighted)")
        top_positions = set()
        for mut_str in results_df.head(3)["Construct Mutation"]:
            for m in mut_str.split("/"):
                pos_num = int(''.join(filter(str.isdigit, m)))
                top_positions.add(pos_num)

        st.markdown(highlight_sequence(df_protein, top_positions), unsafe_allow_html=True)
        st.caption("🟥 **Red highlight**: Top 3 ranked SER cluster sites | 🟥 **Red text**: Other K/E/Q residues")

st.divider()
st.caption(
    "**How to cite this method:** Goldschmidt, L., Cooper, D. R., Derewenda, Z. S., & Eisenberg, D. (2007). "
    "Toward rational protein crystallization: A Web server for the design of crystallizable protein variants. "
    "*Protein Science*, 16(8), 1569–1576."
)
