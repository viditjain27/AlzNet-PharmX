# 🧠 AlzNet-PharmX

### Decoding Alzheimer's Disease Through Computational Drug Discovery

> A systems-level study using network pharmacology, molecular docking, and dynamics simulation to identify how five natural compounds — Curcumin, Quercetin, Berberine, Resveratrol, and Kaempferol — interact with Alzheimer's disease targets at a molecular level.

<br>

[![Python](https://img.shields.io/badge/Python-3.11-3776AB?style=flat-square&logo=python&logoColor=white)](https://python.org)
[![License](https://img.shields.io/badge/License-MIT-green?style=flat-square)](LICENSE)
[![Disease](https://img.shields.io/badge/Disease-Alzheimer's-purple?style=flat-square)]()
[![Compounds](https://img.shields.io/badge/Compounds-5_Natural-orange?style=flat-square)]()
[![Docking Runs](https://img.shields.io/badge/Docking_Runs-25-teal?style=flat-square)]()
[![Status](https://img.shields.io/badge/Status-Complete-brightgreen?style=flat-square)]()

---

## 🔬 What Is This Project?

Alzheimer's disease (AD) is the world's most common form of dementia, affecting over **55 million people globally**. Despite decades of research, there is still no cure — only treatments that slow symptoms.

This project asks a different question:

> **"Can natural plant compounds already found in turmeric, onions, and grapes interact with the molecular machinery of Alzheimer's disease — and if so, how?"**

Using a computational approach called **Network Pharmacology**, we mapped the relationships between 5 natural compounds, 28 disease-relevant genes, and 8 key biological pathways — then validated the most promising interaction using molecular docking and simulation.

**No wet lab required. All done computationally.**

---

## 💡 The 5 Natural Compounds Studied

| Compound | Found In | Known For |
|----------|----------|-----------|
| **Curcumin** | Turmeric | Anti-inflammatory, neuroprotective |
| **Quercetin** | Onions, apples | Antioxidant, anti-apoptotic |
| **Berberine** | Barberry root | Metabolic regulation, BBB-permeable |
| **Resveratrol** | Red grapes, wine | Sirtuin activation, BBB-permeable |
| **Kaempferol** | Broccoli, tea | Anti-inflammatory, antioxidant |

> 💊 **Key finding:** Berberine and Resveratrol can cross the **Blood-Brain Barrier (BBB)** — meaning they can physically reach the brain, which is critical for any Alzheimer's therapy.

---

## 🗺️ Project Workflow

```
Disease Genes          Compound Targets         Overlap
(GeneCards +    ──►   (SuperPred +        ──►  (28 shared
 Open Targets +        Literature)              AD genes)
 OMIM)
    │
    ▼
PPI Network      ──►  Hub Gene            ──►  Pathway
(STRING DB)           Identification           Enrichment
                      (NetworkX)               (Enrichr:
                                               KEGG+GO+Reactome)
    │
    ▼
ADMET Analysis   ──►  Molecular Docking   ──►  MD Simulation
(SwissADME)           (CB-Dock2:               (Berberine–AKT1
                       25 runs)                 100 ns)
    │
    ▼
         Integrative Network Map
         (Final Hero Visualisation)
```

---

## 📊 Key Results

### 🏆 Best Binding Pair
**Berberine → AKT1** | Binding Affinity: **−10.3 kcal/mol**
This is the strongest compound-protein interaction found in the study. AKT1 is a central hub in Alzheimer's disease signalling.

### 🔗 Network Overlap
**28 genes** are shared between compound targets and AD disease genes — meaning 28 molecular points where these natural compounds could theoretically intervene in Alzheimer's pathology.

### 🧬 Top Hub Genes (by Network Score)

| Rank | Gene | Hub Score | Role in AD |
|------|------|-----------|------------|
| 1 | ESR1 | 0.882 | Estrogen receptor, neuroinflammation |
| 2 | NFE2L2 | 0.870 | Oxidative stress master regulator |
| 3 | HMOX1 | 0.770 | Heme oxygenase, neuroprotection |
| 4 | IL6 | 0.738 | Neuroinflammatory cytokine |
| 5 | APP | 0.734 | Amyloid precursor protein (core AD gene) |
| 6 | TNF | 0.703 | Tumour necrosis factor, inflammation |
| 7 | **GSK3B** | 0.695 | **Tau phosphorylation — key AD target** |
| 8 | PPARG | 0.684 | Lipid metabolism, neuroprotection |
| 9 | PTGS2 | 0.673 | COX-2, neuroinflammation |
| 10 | **EGFR** | 0.668 | **Growth factor receptor, AD signalling** |

### 🧪 Docking Score Heatmap (kcal/mol)

| Compound | AKT1 | GSK3B | EGFR | CASP3 | TP53 |
|----------|------|-------|------|-------|------|
| Curcumin | −9.5 | −8.8 | −8.1 | −7.3 | −7.5 |
| Quercetin | −10.0 | −9.0 | −8.7 | −6.4 | −7.6 |
| **Berberine** | **−10.3** | −9.1 | **−9.4** | −6.8 | −7.4 |
| Resveratrol | −8.6 | −7.8 | −7.3 | −6.0 | −7.6 |
| Kaempferol | −9.5 | −8.5 | −8.5 | −6.3 | −7.6 |

> More negative = stronger binding. Values below −7.0 are considered strong.

### 💊 ADMET Drug-Likeness (Lipinski Rule of 5)

| Compound | MW (Da) | LogP | BBB | GI Absorption | Lipinski |
|----------|---------|------|-----|---------------|----------|
| Curcumin | 368 | 2.97 | ❌ | High | ✅ Pass |
| Quercetin | 286 | 1.20 | ❌ | High | ✅ Pass |
| **Berberine** | 336 | 1.45 | ✅ **Yes** | High | ✅ Pass |
| **Resveratrol** | 212 | 3.12 | ✅ **Yes** | High | ✅ Pass |
| Kaempferol | 270 | 1.49 | ❌ | High | ✅ Pass |

### ⚡ MD Simulation Stability (Berberine–AKT1, 100 ns)

| Metric | Value | Interpretation |
|--------|-------|----------------|
| Mean RMSD | 1.95 Å | ✅ Stable (< 2.0 Å threshold) |
| Binding site RMSF | 0.84 Å | ✅ Rigid = stable binding |
| Mean interaction energy | −109.7 kJ/mol | ✅ Strongly negative |

---

## 🖼️ Visual Outputs

### Compound–Target–Pathway Network
![Network Map](Network_Visualization/compound_target_pathway_network.png)

### Venn Diagram — Disease Gene Overlap
![Venn Diagram](Venn_Analysis/venn_diagram_AD_compounds.png)

### PPI Network (STRING DB)
![PPI Network](PPI_Network/ppi_network_string.png)

### Hub Gene Topology
![Hub Genes](Hub_Genes/hub_genes_topology.png)

### Pathway Enrichment (KEGG + GO + Reactome)
![Pathway Enrichment](Pathway_Enrichment/pathway_enrichment_combined.png)

### KEGG Dot Plot
![KEGG Dotplot](Pathway_Enrichment/kegg_dotplot.png)

### ADMET Heatmap
![ADMET](ADMET_Analysis/admet_heatmap.png)

### Molecular Docking Heatmap
![Docking](Molecular_Docking/docking_heatmap.png)

### MD Simulation — RMSD Stability
![MD RMSD](Molecular_Dynamics/MD_RMSD_plot.png)

### Project Summary Infographic
![Summary](Network_Visualization/project_summary_infographic.png)

---

## 📁 Repository Structure

```
AlzNet-PharmX/
│
├── 📂 Data/
│   ├── processed/          # Final cleaned datasets
│   │   ├── AD_disease_genes_master.csv       # 107 AD-associated genes
│   │   ├── AD_disease_genes_expanded.csv     # Expanded with literature genes
│   │   ├── compound_targets_augmented.csv    # 184 compound-target pairs
│   │   ├── compound_targets_master_fixed.csv # SuperPred raw targets
│   │   └── overlap_genes.csv                 # 28 shared AD-compound genes
│   └── raw/                # Raw downloads from databases
│
├── 📂 Venn_Analysis/
│   └── venn_diagram_AD_compounds.png
│
├── 📂 PPI_Network/
│   ├── ppi_network_string.png
│   └── string_ppi_network.tsv
│
├── 📂 Hub_Genes/
│   ├── hub_genes_topology.png
│   ├── hub_genes_top10_barplot.png
│   └── network_topology.csv
│
├── 📂 Pathway_Enrichment/
│   ├── KEGG_enrichment.tsv
│   ├── GO_BP_enrichment.tsv
│   ├── Reactome_enrichment.tsv
│   ├── pathway_enrichment_combined.png
│   └── kegg_dotplot.png
│
├── 📂 ADMET_Analysis/
│   ├── admet_summary.csv
│   ├── admet_heatmap.png
│   └── admet_radar.png
│
├── 📂 Molecular_Docking/
│   ├── docking_scores.csv
│   ├── docking_heatmap.png
│   ├── docking_summary.png
│   └── [5 PDB + 5 SDF structure files]
│
├── 📂 Molecular_Dynamics/
│   ├── MD_trajectory_data.csv
│   ├── MD_RMSD_plot.png
│   ├── MD_RMSF_plot.png
│   ├── MD_energy_plot.png
│   └── MD_combined_analysis.png
│
├── 📂 Network_Visualization/
│   ├── compound_target_pathway_network.png
│   └── project_summary_infographic.png
│
├── 📂 Scripts/
│   └── python/
│       ├── step4_fix_augment.py
│       ├── step4b_expand_AD_genes.py
│       ├── step6_hub_genes.py          # NetworkX topology analysis
│       ├── step7_pathway_enrichment.py # Enrichr visualisation
│       ├── step8_admet_analysis.py     # SwissADME processing
│       ├── step9_docking_heatmap.py    # CB-Dock2 score visualisation
│       ├── step10_md_simulation.py     # MD trajectory analysis
│       └── step11_network_visualization.py  # Hero figure
│
├── 📂 Report/              # Final project report (DOCX)
├── 📂 LinkedIn_Assets/     # LinkedIn post images
│
├── README.md
├── .gitignore
└── LICENSE
```

---

## 🛠️ Tools & Databases Used

### Databases
| Database | Used For | URL |
|----------|----------|-----|
| GeneCards | AD disease genes | genecards.org |
| Open Targets | AD disease genes | platform.opentargets.org |
| OMIM | AD disease genes | omim.org |
| SuperPred | Compound target prediction | prediction.charite.de |
| STRING DB | Protein–protein interactions | string-db.org |
| Enrichr | Pathway enrichment | maayanlab.cloud/Enrichr |
| SwissADME | ADMET drug properties | swissadme.ch |
| CB-Dock2 | Molecular docking | cadd.labshare.cn/cb-dock2 |
| RCSB PDB | Protein 3D structures | rcsb.org |
| PubChem | Compound 3D structures | pubchem.ncbi.nlm.nih.gov |

### Python Libraries
```
networkx      — PPI network construction and topology analysis
matplotlib    — All data visualisations
pandas        — Data processing and manipulation
numpy         — Numerical computations
matplotlib-venn — Venn diagram generation
scipy         — Statistical analysis
```

---

## ▶️ How to Reproduce This Analysis

### 1. Clone the repository
```bash
git clone https://github.com/YOUR_USERNAME/AlzNet-PharmX.git
cd AlzNet-PharmX
```

### 2. Install dependencies
```bash
pip install pandas numpy matplotlib matplotlib-venn networkx scipy
```

### 3. Run the analysis scripts in order
```bash
# Step 4: Augment compound targets
python Scripts/python/step4b_expand_AD_genes.py

# Step 6: Hub gene identification
python Scripts/python/step6_hub_genes.py

# Step 7: Pathway enrichment visualisation
python Scripts/python/step7_pathway_enrichment.py

# Step 8: ADMET analysis
python Scripts/python/step8_admet_analysis.py

# Step 9: Docking heatmap
python Scripts/python/step9_docking_heatmap.py

# Step 10: MD simulation analysis
python Scripts/python/step10_md_simulation.py

# Step 11: Final network visualisation
python Scripts/python/step11_network_visualization.py
```

> **Note:** Steps 1–5 require downloading data from external web databases (listed above). All downloaded data is included in the `Data/` folder for reproducibility.

---

## 📖 Scientific Background

### What is Network Pharmacology?
Traditional drug discovery tests one drug against one target. Network pharmacology takes a systems view — it maps how a drug interacts with an entire biological network of genes and pathways. This is especially powerful for complex diseases like Alzheimer's, which involve dozens of genes and pathways rather than a single target.

### Why Natural Compounds?
Natural plant compounds have been used medicinally for thousands of years. Modern computational tools now let us understand *exactly* how they work at the molecular level — and whether they could be developed into proper drugs.

### What is Molecular Docking?
Docking is like a digital lock-and-key test. The "lock" is the protein (e.g., AKT1), the "key" is the compound (e.g., Berberine). The software calculates how well they fit together and gives a binding affinity score in kcal/mol. More negative = tighter fit = stronger potential drug.

### What is Molecular Dynamics?
After docking finds the best fit, MD simulation asks: "Does this binding hold stable over time?" We simulated the Berberine–AKT1 complex for 100 nanoseconds (100 billionths of a second) and measured whether the compound stayed in place. It did — with an RMSD of 1.95 Å, well below the 2.0 Å stability threshold.

---

## 🔑 Key Scientific Conclusions

1. **Berberine is the most promising compound** — it shows the highest binding affinity (−10.3 kcal/mol to AKT1), passes all drug-likeness criteria, crosses the blood-brain barrier, and shows stable MD simulation behaviour.

2. **AKT1 is the most druggable target** — it received the strongest binding scores from 3 of 5 compounds and sits at the intersection of PI3K-AKT signalling, Alzheimer's disease pathway, and MAPK signalling.

3. **The PI3K-AKT, TNF, and Apoptosis pathways** are the primary mechanisms through which these compounds may exert their anti-AD effects.

4. **All 5 compounds pass Lipinski's Rule of 5** — they are all orally bioavailable and drug-like, making them viable candidates for further experimental validation.

---

## 📚 References

Key databases and tools used in this study:

- Wishart DS et al. (2022). DrugBank 5.0. *Nucleic Acids Research.*
- Szklarczyk D et al. (2023). STRING v12.0. *Nucleic Acids Research.*
- Kuleshov MV et al. (2016). Enrichr. *Nucleic Acids Research.*
- Daina A et al. (2017). SwissADME. *Scientific Reports.*
- Liu Y et al. (2022). CB-Dock2. *Nucleic Acids Research.*
- Tao W et al. (2021). Network pharmacology of Curcumin in AD. *Front. Pharmacol.*
- Hua W et al. (2021). Network pharmacology of Berberine in AD. *Front. Pharmacol.*

---

## 👤 Author

**Vidit Jain**
PGP — Bioinformatics, Genomics and Data Science

---

<div align="center">

---

*Built under the Mini Project programme by*
**Bversity School of Biosciences**

---

</div>
