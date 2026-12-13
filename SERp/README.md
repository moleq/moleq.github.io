# 🧬 OpenSERp (SERp 2.0) — Surface Entropy Reduction Prediction Server

An open-source, structure-aware web application for predicting **Surface Entropy Reduction (SER)** mutations (**Lys, Glu, Gln → Ala**) to improve protein crystallization propensity.

Built as an open replacement for the legacy UCLA-DOE SERp server, **OpenSERp** supports both classic sequence-based sliding-window scoring and modern **AlphaFold/PDB structure-guided filtering** (solvent accessibility and pLDDT confidence).

---

## ✨ Features

* **📄 Sequence-Only Mode (FASTA):** Scans amino acid sequences using a configurable sliding window (4–8 residues) to score high-entropy clusters of **Lys (K)**, **Glu (E)**, and **Gln (Q)** while penalizing proline/glycine disruptions.
* **🧊 Structure-Guided Mode (AlphaFold / PDB):** Computes per-residue Relative Solvent Accessibility (**rSASA**) via the Shrake–Rupley algorithm and filters out buried residues and low-confidence disordered regions (**pLDDT < 70**).
* **🛡️ Functional Site Protection:** Allows excluding catalytic residues, binding pockets, or post-translational modification sites from mutation suggestions.
* **📊 Interactive Sequence Map & Export:** Highlights the top-ranked mutation clusters on the sequence and exports ranked multi-site constructs as a `.csv` file.
* **🔒 Privacy-First Execution:** All uploaded sequences and PDB files are processed strictly in memory during the active session and are never written to disk or logged.

---

## 📖 Scientific Background & Citations

OpenSERp is an independent open-source implementation inspired by the Surface Entropy Reduction methodology developed by Zygmunt Derewenda, David Eisenberg, and colleagues. If you use this tool in your research, please cite the foundational SERp method papers:

1. **Primary SERp Algorithm:**
   Goldschmidt, L., Cooper, D. R., Derewenda, Z. S., & Eisenberg, D. (2007). Toward rational protein crystallization: A Web server for the design of crystallizable protein variants. *Protein Science*, 16(8), 1569–1576. https://doi.org/10.1110/ps.072914007

2. **Foundational SER Strategy & Optimization:**
   * Longenecker, K. L., Garrard, S. M., Sheffield, P. J., & Derewenda, Z. S. (2001). Protein crystallization by rational mutagenesis of surface residues: Lys to Ala mutations promote crystallization of RhoGDI. *Acta Crystallographica Section D*, 57(5), 679–688.
   * Cooper, D. R., Boczek, T., Grelewska, K., Pinkowska, M., Sikorska, M., Zawadzki, M., & Derewenda, Z. S. (2007). Protein crystallization by surface entropy reduction: Optimization of the SER strategy. *Acta Crystallographica Section D*, 63(5), 636–645.

3. **Thermodynamic & Structural Scales Used:**
   * **Conformational Entropy:** Creamer, T. P. (2000). Side-chain conformational entropy in protein unfolded states. *Proteins*, 40(3), 443–450.
   * **Solvent Accessibility:** Shrake, A., & Rupley, J. A. (1973). Environment and exposure to solvent of protein atoms. *Journal of Molecular Biology*, 79(2), 351–371.
   * **Max SASA Normalization:** Tien, M. Z., Meyer, A. G., Sydykova, D. K., Spielman, S. J., & Wilke, C. O. (2013). Maximum allowed solvent accessibilities of residues in proteins. *PLoS ONE*, 8(11), e80635.

---

## 📄 License

This project is licensed under the **MIT License** — see the [LICENSE](LICENSE) file for details.
