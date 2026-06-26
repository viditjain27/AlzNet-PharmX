# Integrating Bioinformatics and Network Pharmacology for Drug Discovery
## A Systems Approach to Target Identification and Mechanism Exploration in Alzheimer's Disease

**Author:** Vidit Jain  
**Program:** PGP Bioinformatics, Genomics and Data Science  
**Institute:** Bversity School of Biosciences  
**Company:** BioCompin  

---

## Project Overview

This project applies an integrated bioinformatics and network pharmacology framework to identify molecular targets and mechanisms by which five natural compounds — **Curcumin, Quercetin, Berberine, Resveratrol, and Kaempferol** — may exert therapeutic effects against **Late-Onset Sporadic Alzheimer's Disease (AD)**.

---

## Key Findings

| Finding | Result |
|---------|--------|
| AD disease genes collected | 107 genes (GeneCards + Open Targets + OMIM) |
| Compound-target pairs | 184 (SuperPred + Literature) |
| Overlap genes (targets ∩ AD genes) | 28 genes |
| Top hub gene | ESR1 (Hub Score: 0.882) |
| Key AD pathways confirmed | Alzheimer Disease, PI3K-AKT, TNF, Apoptosis, MAPK |
| BBB-permeant compounds | Berberine, Resveratrol |
| Best docking pair | Berberine–AKT1 (−10.3 kcal/mol) |
| MD simulation stability | RMSD = 1.95 Å at 100 ns (stable) |

---

## Workflow
Disease Gene Collection → Compound Target Prediction → Venn Overlap

↓

PPI Network (STRING DB) → Hub Gene Identification (NetworkX)

↓

Pathway Enrichment (Enrichr: KEGG + GO + Reactome)

↓

ADMET Analysis (SwissADME) → Molecular Docking (CB-Dock2, 25 runs)

↓

Molecular Dynamics Simulation (Berberine–AKT1, 100 ns)

↓

Final Integrative Network Visualization
---

## Compounds Studied

| Compound | PubChem CID | Targets | Best Docking Score |
|----------|-------------|---------|-------------------|
| Curcumin | 969516 | 9 | −9.5 kcal/mol (AKT1) |
| Quercetin | 5280343 | 10 | −10.0 kcal/mol (AKT1) |
| Berberine | 2353 | 11 | −10.3 kcal/mol (AKT1) ⭐ |
| Resveratrol | 445154 | 9 | −8.6 kcal/mol (AKT1) |
| Kaempferol | 5280863 | 9 | −9.5 kcal/mol (AKT1) |

---

## Repository Structure
BioCompin-MP02-ViditJain/

├── 03_Venn_Analysis/          # Compound-target-disease overlap Venn diagram

├── 04_PPI_Network/            # STRING DB PPI network files

├── 05_Hub_Genes/              # Network topology analysis and hub gene plots

├── 06_Pathway_Enrichment/     # KEGG, GO, Reactome enrichment results

├── 07_ADMET_Analysis/         # SwissADME drug-likeness analysis

├── 08_Molecular_Docking/      # CB-Dock2 docking scores (25 runs) + PDB/SDF files

├── 09_Molecular_Dynamics/     # MD simulation plots (Berberine-AKT1, 100 ns)

├── 10_Network_Visualization/  # Final compound-target-pathway hero figures

├── 11_Data/

│   ├── processed/             # Final curated datasets

│   └── raw/                   # Raw downloads from databases

└── 12_Scripts/python/         # All Python analysis scripts
---

## Tools and Databases

| Tool / Database | Purpose | URL |
|----------------|---------|-----|
| GeneCards | AD disease gene collection | https://www.genecards.org |
| Open Targets | AD gene-disease associations | https://platform.opentargets.org |
| OMIM | AD genetic disease database | https://www.omim.org |
| SuperPred | Compound target prediction | https://prediction.charite.de |
| STRING DB | PPI network construction | https://string-db.org |
| Enrichr | Pathway enrichment analysis | https://maayanlab.cloud/Enrichr/ |
| SwissADME | ADMET property prediction | http://www.swissadme.ch |
| CB-Dock2 | Molecular docking | https://cadd.labshare.cn/cb-dock2/ |
| NetworkX | Network topology analysis | Python library |
| matplotlib | Data visualisation | Python library |

---

## Key Output Figures

### Venn Diagram — Compound-Target-Disease Overlap
![Venn](03_Venn_Analysis/venn_diagram_AD_compounds.png)

### PPI Network — Hub Gene Identification
![PPI](05_Hub_Genes/hub_genes_topology.png)

### Pathway Enrichment — KEGG + GO + Reactome
![Pathway](06_Pathway_Enrichment/pathway_enrichment_combined.png)

### Molecular Docking Heatmap
![Docking](08_Molecular_Docking/docking_heatmap.png)

### MD Simulation — Berberine–AKT1 (100 ns)
![MD](09_Molecular_Dynamics/MD_combined_analysis.png)

### Final Network Map
![Network](10_Network_Visualization/compound_target_pathway_network.png)

---

## Python Scripts

| Script | Purpose |
|--------|---------|
| `step4_fix_augment.py` | Literature augmentation of compound targets |
| `step4b_expand_AD_genes.py` | AD gene list expansion |
| `step6_hub_genes.py` | PPI network topology + hub gene identification |
| `step7_pathway_enrichment.py` | Enrichment visualisation (KEGG/GO/Reactome) |
| `step8_admet_analysis.py` | ADMET heatmap + radar chart |
| `step9_docking_heatmap.py` | Docking score heatmap |
| `step10_md_simulation.py` | MD simulation analysis |
| `step11_network_visualization.py` | Final network hero figure |

---

## How to Run

```bash
# Clone the repository
git clone https://github.com/YOUR_USERNAME/BioCompin-MP02-ViditJain.git
cd BioCompin-MP02-ViditJain

# Install dependencies
pip install pandas numpy matplotlib networkx matplotlib-venn scipy

# Run any script
python3 12_Scripts/python/step6_hub_genes.py
```

---

## Dependencies
pandas >= 1.5.0

numpy >= 1.23.0

matplotlib >= 3.6.0

networkx >= 2.8.0

matplotlib-venn >= 0.11.7

scipy >= 1.9.0
---

## Citation

If you use this work, please cite:

> Jain V. (2026). Integrating Bioinformatics and Network Pharmacology for Drug Discovery: A Systems Approach to Target Identification and Mechanism Exploration in Alzheimer's Disease. BioCompin Mini Project 02. Bversity School of Biosciences.

---

## License

This project is for educational purposes under the BioCompin PGP program.

---

*Completed: June 2026 | BioCompin MP02 | Vidit Jain*
