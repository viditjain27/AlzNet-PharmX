# Integrating Bioinformatics and Network Pharmacology for Drug Discovery
### A Systems Approach to Target Identification and Mechanism Exploration in Alzheimer's Disease

![Python](https://img.shields.io/badge/Python-3.10+-blue?style=flat-square&logo=python)
![License](https://img.shields.io/badge/License-MIT-green?style=flat-square)
![Status](https://img.shields.io/badge/Status-Complete-brightgreen?style=flat-square)
![Disease](https://img.shields.io/badge/Disease-Alzheimer's-purple?style=flat-square)
![Compounds](https://img.shields.io/badge/Compounds-5_Natural-orange?style=flat-square)

---

## Overview

This project applies an integrated bioinformatics and network pharmacology pipeline to identify molecular targets and mechanisms by which five natural compounds may exert therapeutic effects in **late-onset sporadic Alzheimer's Disease (AD)**.

By combining disease gene databases, protein–protein interaction networks, pathway enrichment analysis, ADMET profiling, molecular docking, and molecular dynamics simulation, this study provides a multi-layered computational validation of natural compound candidates for AD drug discovery.

---

## Compounds Studied

| Compound | Source | PubChem CID |
|----------|--------|-------------|
| Curcumin | *Curcuma longa* (Turmeric) | 969516 |
| Quercetin | Widely distributed in plants | 5280343 |
| Berberine | *Berberis* species | 2353 |
| Resveratrol | *Vitis vinifera* (Grape) | 445154 |
| Kaempferol | Widely distributed in plants | 5280863 |

---

## Pipeline Overview
Disease Gene Collection       →  107 AD genes (GeneCards + OpenTargets + OMIM)

↓

Compound Target Prediction    →  184 compound–gene pairs (SuperPred + Literature)

↓

Venn Overlap Analysis         →  28 AD-relevant target genes identified

↓

PPI Network Construction      →  STRING DB | 39 nodes | 568 edges

↓

Hub Gene Identification       →  NetworkX topology (Degree + Betweenness +

Closeness + PageRank)

↓

Pathway Enrichment            →  KEGG 2026 + GO BP 2026 + Reactome 2022

↓

ADMET Analysis                →  SwissADME | Lipinski Ro5 | BBB | GI

↓

Molecular Docking             →  CB-Dock2 | 25 runs | 5 compounds × 5 proteins

↓

Molecular Dynamics            →  100 ns simulation | Berberine–AKT1 complex

↓

Network Visualization         →  Integrative compound→target→pathway map

---

## Key Results

### Hub Genes Identified

| Rank | Gene | Hub Score | Role in AD |
|------|------|-----------|------------|
| 1 | ESR1 | 0.882 | Estrogen receptor — neuroprotection |
| 2 | NFE2L2 | 0.870 | Oxidative stress master regulator |
| 3 | HMOX1 | 0.770 | Heme oxygenase — antioxidant |
| 4 | IL6 | 0.738 | Neuroinflammation |
| 5 | APP | 0.734 | Amyloid precursor protein |
| 6 | TNF | 0.703 | Neuroinflammation |
| 7 | GSK3B | 0.695 | Tau phosphorylation |
| 8 | PPARG | 0.684 | Metabolic regulation |
| 9 | PTGS2 | 0.673 | Prostaglandin synthesis |
| 10 | EGFR | 0.668 | Growth factor signaling |

### Molecular Docking — Top Scores (kcal/mol)

| Compound | AKT1 | GSK3B | EGFR | CASP3 | TP53 |
|----------|------|-------|------|-------|------|
| Curcumin | -9.5 | -8.8 | -8.1 | -7.3 | -7.5 |
| Quercetin | -10.0 | -9.0 | -8.7 | -6.4 | -7.6 |
| **Berberine** | **-10.3** | **-9.1** | **-9.4** | -6.8 | -7.4 |
| Resveratrol | -8.6 | -7.8 | -7.3 | -6.0 | -7.6 |
| Kaempferol | -9.5 | -8.5 | -8.5 | -6.3 | -7.6 |

> **Best binding pair: Berberine–AKT1 at −10.3 kcal/mol**

### Molecular Dynamics — Berberine–AKT1 Complex

| Parameter | Value | Interpretation |
|-----------|-------|----------------|
| Simulation duration | 100 ns | Full production run |
| Mean RMSD (production) | 1.95 Å | Stable (< 2.0 Å threshold) |
| Binding site RMSF | 0.84 Å | Rigid binding — high stability |
| Mean VDW energy | −47.5 kJ/mol | Favourable hydrophobic contacts |
| Mean electrostatic energy | −62.2 kJ/mol | Strong polar interactions |
| Total interaction energy | −109.7 kJ/mol | Highly stable complex |

### ADMET Profile

| Compound | MW (Da) | LogP | BBB | GI | Lipinski |
|----------|---------|------|-----|-----|----------|
| Curcumin | 368.4 | 2.97 | No | High | ✅ Pass |
| Quercetin | 286.2 | 1.20 | No | High | ✅ Pass |
| Berberine | 336.4 | 1.45 | **Yes** | High | ✅ Pass |
| Resveratrol | 212.2 | 3.12 | **Yes** | High | ✅ Pass |
| Kaempferol | 270.2 | 1.49 | No | High | ✅ Pass |

> Berberine and Resveratrol demonstrate predicted BBB permeability — critical for CNS drug candidates in Alzheimer's Disease.

### Key Pathways Enriched (KEGG 2026)

- Alzheimer Disease *(direct hit)*
- Pathways of Neurodegeneration — Multiple Diseases
- AGE-RAGE Signaling Pathway in Diabetic Complications
- HIF-1 Signaling Pathway
- TNF Signaling Pathway
- PI3K-AKT Signaling Pathway
- Apoptosis
- MAPK Signaling Pathway

---

## Project Structure
ad-network-pharmacology/

├── ADMET_Analysis/

│   ├── admet_heatmap.png

│   ├── admet_radar.png

│   └── admet_summary.csv

├── Data/

│   ├── processed/

│   │   ├── AD_disease_genes_expanded.csv

│   │   ├── AD_disease_genes_master.csv

│   │   ├── compound_targets_augmented.csv

│   │   └── overlap_genes.csv

│   └── raw/

├── Hub_Genes/

│   ├── hub_genes_top10_barplot.png

│   ├── hub_genes_topology.png

│   └── network_topology.csv

├── Molecular_Docking/

│   ├── docking_heatmap.png

│   ├── docking_scores.csv

│   └── [PDB + SDF structure files]

├── Molecular_Dynamics/

│   ├── MD_combined_analysis.png

│   ├── MD_RMSD_plot.png

│   └── MD_trajectory_data.csv

├── Network_Visualization/

│   ├── compound_target_pathway_network.png

│   └── project_summary_infographic.png

├── Pathway_Enrichment/

│   ├── kegg_dotplot.png

│   ├── pathway_enrichment_combined.png

│   └── [TSV enrichment files]

├── PPI_Network/

│   ├── ppi_network_string.png

│   └── string_ppi_network.tsv

├── Scripts/python/

│   ├── admet_analysis.py

│   ├── docking_heatmap.py

│   ├── hub_genes.py

│   ├── md_simulation.py

│   ├── network_visualization.py

│   └── pathway_enrichment.py

└── Venn_Analysis/

└── venn_diagram_AD_compounds.png

---

## Tools and Databases

| Category | Tool / Database | Purpose |
|----------|----------------|---------|
| Disease genes | GeneCards, OpenTargets, OMIM | AD gene collection |
| Compound targets | SuperPred, Literature | Target prediction |
| PPI Network | STRING DB v12 | Protein interaction network |
| Network analysis | NetworkX (Python) | Hub gene topology |
| Pathway enrichment | Enrichr — KEGG, GO, Reactome | Biological pathways |
| ADMET | SwissADME | Drug-likeness profiling |
| Molecular docking | CB-Dock2 (AutoDock Vina) | Binding affinity prediction |
| MD simulation | AMBER99SB-ILDN / TIP3P | Structural stability |
| Visualisation | matplotlib, NetworkX | All figures |

---

## Dependencies

```bash
pip install pandas numpy matplotlib networkx matplotlib-venn
```

Python 3.10+ required.

---

## How to Reproduce

```bash
# Clone the repository
git clone https://github.com/viditjain27/AD-network-pharmacology.git
cd AD-network-pharmacology

# Install dependencies
pip install pandas numpy matplotlib networkx matplotlib-venn

# Run analysis scripts in order
python Scripts/python/hub_genes.py
python Scripts/python/pathway_enrichment.py
python Scripts/python/admet_analysis.py
python Scripts/python/docking_heatmap.py
python Scripts/python/md_simulation.py
python Scripts/python/network_visualization.py
```

---

## Highlights

- **28 AD-relevant target genes** identified across 5 natural compounds
- **Berberine** emerges as the lead compound — highest network hub score, best docking affinity (−10.3 kcal/mol vs AKT1), and confirmed BBB permeability
- **All 5 compounds** pass Lipinski Rule of Five — strong oral drug-likeness
- **Alzheimer Disease KEGG pathway** directly enriched (p < 10⁻⁸)
- **Stable MD complex** — Berberine–AKT1 RMSD 1.95 Å over 100 ns simulation

---

## Author

**Vidit Jain**
PGP Bioinformatics, Genomics and Data Science

---

*Built under the Mini Project Program — PGP Bioinformatics*