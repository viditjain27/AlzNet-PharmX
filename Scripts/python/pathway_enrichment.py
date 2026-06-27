# ============================================================
# step7_pathway_enrichment.py
# Project: BioCompin_MP02_ViditJain — Alzheimer's Disease
# Purpose: Visualise KEGG + GO BP + Reactome enrichment
# ============================================================

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
import os
import warnings
warnings.filterwarnings('ignore')

# ============================================================
# SECTION 1 — FILE PATHS
# ============================================================

BASE    = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
ENR_DIR = os.path.join(BASE, "06_Pathway_Enrichment")

KEGG_FILE     = os.path.join(ENR_DIR, "KEGG_enrichment.tsv")
GO_FILE       = os.path.join(ENR_DIR, "GO_BP_enrichment.tsv")
REACTOME_FILE = os.path.join(ENR_DIR, "Reactome_enrichment.tsv")

COMBINED_PNG  = os.path.join(ENR_DIR, "pathway_enrichment_combined.png")
DOTPLOT_PNG   = os.path.join(ENR_DIR, "kegg_dotplot.png")

os.makedirs(ENR_DIR, exist_ok=True)

# ============================================================
# SECTION 2 — LOAD FILES
# All 3 files have identical format: term, p-value, q-value
# ============================================================

print("=" * 60)
print("STEP 7 — Pathway Enrichment Visualisation")
print("=" * 60)

def load_enrichr_tsv(filepath, source_name):
    df = pd.read_csv(filepath, sep=',')
    df.columns = ['Pathway', 'P_value', 'Q_value']
    df['P_value']  = pd.to_numeric(df['P_value'],  errors='coerce')
    df['Q_value']  = pd.to_numeric(df['Q_value'],  errors='coerce')
    df['log10P']   = -np.log10(df['P_value'].clip(lower=1e-320))
    df['Source']   = source_name
    df = df.dropna(subset=['P_value']).sort_values('P_value').reset_index(drop=True)
    print(f"    {source_name}: {len(df)} pathways loaded")
    return df

print("\n[1] Loading enrichment files...")
df_kegg     = load_enrichr_tsv(KEGG_FILE,     "KEGG")
df_go       = load_enrichr_tsv(GO_FILE,       "GO_BP")
df_reactome = load_enrichr_tsv(REACTOME_FILE, "Reactome")

# ============================================================
# SECTION 3 — CLEAN DISPLAY NAMES
# ============================================================

def clean_kegg(name):
    """Title-case KEGG name, fix acronyms, truncate."""
    n = name.strip().title()
    fixes = {
        'Pi3K-Akt': 'PI3K-AKT', 'Pi3K': 'PI3K', 'Akt': 'AKT',
        'Mapk': 'MAPK', 'Jak-Stat': 'JAK-STAT', 'Jak': 'JAK',
        'Stat': 'STAT', 'Hif-1': 'HIF-1', 'Hif': 'HIF',
        'Nf-Kappa B': 'NF-κB', 'Nf-Kappa': 'NF-κ',
        'Foxo': 'FOXO', 'Mtor': 'mTOR', 'Tnf': 'TNF',
        'Age-Rage': 'AGE-RAGE', 'Rage': 'RAGE',
        'Erbb': 'ErbB', 'Dna': 'DNA', 'Rna': 'RNA',
        'Covid-19': 'COVID-19', 'Il-17': 'IL-17',
        'Vegf': 'VEGF', 'Ampk': 'AMPK', 'Wnt': 'WNT',
        'P53': 'p53', 'Pd-L1': 'PD-L1', 'Pd-1': 'PD-1',
    }
    for old, new in fixes.items():
        n = n.replace(old, new)
    return n[:52] + '…' if len(n) > 52 else n

def clean_go(name):
    """Remove GO ID, title-case, truncate."""
    import re
    n = re.sub(r'\s*\(GO:\d+\)', '', name).strip().title()
    return n[:52] + '…' if len(n) > 52 else n

def clean_reactome(name):
    n = name.strip()
    return n[:52] + '…' if len(n) > 52 else n

df_kegg['Display']     = df_kegg['Pathway'].apply(clean_kegg)
df_go['Display']       = df_go['Pathway'].apply(clean_go)
df_reactome['Display'] = df_reactome['Pathway'].apply(clean_reactome)

# ============================================================
# SECTION 4 — FLAG AD-RELEVANT KEGG PATHWAYS
# ============================================================

AD_KEGG_KEYWORDS = [
    "ALZHEIMER", "NEURODEGENERATION", "PARKINSON", "HUNTINGTON",
    "PRION", "ALS", "AMYOTROPHIC",
    "PI3K-AKT", "PI3K", "MAPK", "TNF", "APOPTOSIS",
    "P53", "JAK-STAT", "HIF-1", "NF-KAPPA", "FOXO",
    "NEUROTROPHIN", "INSULIN RESISTANCE", "AGE-RAGE",
    "REACTIVE OXYGEN", "MTOR", "ESTROGEN", "ERBB",
    "AUTOPHAGY", "CELL CYCLE", "SEROTONERGIC", "DOPAMINERGIC",
]

def is_ad_relevant(pathway_name):
    name_upper = pathway_name.upper()
    return any(kw in name_upper for kw in AD_KEGG_KEYWORDS)

df_kegg['AD_Relevant'] = df_kegg['Pathway'].apply(is_ad_relevant)

# ============================================================
# SECTION 5 — FIGURE 1: COMBINED 3-PANEL FIGURE
# ============================================================

print("\n[2] Generating combined enrichment figure...")

fig = plt.figure(figsize=(24, 16))
fig.patch.set_facecolor('#0d1117')
gs = GridSpec(2, 2, figure=fig, hspace=0.50, wspace=0.38)

# ─────────────────────────────────────────────────────────────
# PANEL A — KEGG Top 15 (full width, top row)
# ─────────────────────────────────────────────────────────────
ax1 = fig.add_subplot(gs[0, :])
ax1.set_facecolor('#161b22')

kegg15 = df_kegg.head(15).copy()
bar_colors_kegg = ['#FFD700' if r else '#4ECDC4'
                   for r in kegg15['AD_Relevant']]

bars = ax1.barh(
    kegg15['Display'][::-1].values,
    kegg15['log10P'][::-1].values,
    color=bar_colors_kegg[::-1],
    edgecolor='#0d1117',
    linewidth=0.6,
    height=0.68
)

ax1.axvline(x=1.301, color='#FF6B35', linestyle='--',
            linewidth=1.8, alpha=0.85)
ax1.text(1.32, -0.7, 'p=0.05', color='#FF6B35',
         fontsize=9, va='bottom')

for bar in bars:
    w = bar.get_width()
    ax1.text(w + 0.15, bar.get_y() + bar.get_height()/2,
             f'{w:.1f}', va='center', color='white', fontsize=8.5)

ax1.set_xlabel('-log₁₀(p-value)', color='white', fontsize=12)
ax1.set_title(
    'KEGG 2026 Pathway Enrichment — Top 15 Pathways\n'
    'Input: ESR1 · NFE2L2 · HMOX1 · IL6 · APP · TNF · GSK3B · PPARG · PTGS2 · EGFR · AKT1 · CASP3 · STAT3 · TP53 · BCL2',
    color='white', fontsize=13, fontweight='bold', pad=12
)
ax1.tick_params(colors='white', labelsize=9.5)
ax1.xaxis.label.set_color('white')
for sp in ['top', 'right']:
    ax1.spines[sp].set_visible(False)
for sp in ['bottom', 'left']:
    ax1.spines[sp].set_color('#4a5568')

legend_kegg = [
    mpatches.Patch(color='#FFD700',
                   label='AD / Neurodegeneration / Key Signaling'),
    mpatches.Patch(color='#4ECDC4',
                   label='Other significant pathways'),
]
ax1.legend(handles=legend_kegg, loc='lower right',
           facecolor='#2d3748', edgecolor='#4a5568',
           labelcolor='white', fontsize=10, framealpha=0.9)

# ─────────────────────────────────────────────────────────────
# PANEL B — GO Biological Process Top 12
# ─────────────────────────────────────────────────────────────
ax2 = fig.add_subplot(gs[1, 0])
ax2.set_facecolor('#161b22')

go12 = df_go.head(12).copy()
go_colors = plt.cm.YlGn(np.linspace(0.35, 0.85, len(go12)))[::-1]

ax2.barh(
    go12['Display'][::-1].values,
    go12['log10P'][::-1].values,
    color=go_colors,
    edgecolor='#0d1117',
    linewidth=0.5,
    height=0.68
)

ax2.axvline(x=1.301, color='#FF6B35', linestyle='--',
            linewidth=1.5, alpha=0.7)

ax2.set_xlabel('-log₁₀(p-value)', color='white', fontsize=11)
ax2.set_title('GO Biological Process 2026\nTop 12 Terms',
              color='white', fontsize=12, fontweight='bold')
ax2.tick_params(colors='white', labelsize=8.5)
ax2.xaxis.label.set_color('white')
for sp in ['top', 'right']:
    ax2.spines[sp].set_visible(False)
for sp in ['bottom', 'left']:
    ax2.spines[sp].set_color('#4a5568')

# ─────────────────────────────────────────────────────────────
# PANEL C — Reactome Top 12
# ─────────────────────────────────────────────────────────────
ax3 = fig.add_subplot(gs[1, 1])
ax3.set_facecolor('#161b22')

react12 = df_reactome.head(12).copy()
react_colors = plt.cm.BuPu(np.linspace(0.35, 0.85, len(react12)))[::-1]

ax3.barh(
    react12['Display'][::-1].values,
    react12['log10P'][::-1].values,
    color=react_colors,
    edgecolor='#0d1117',
    linewidth=0.5,
    height=0.68
)

ax3.axvline(x=1.301, color='#FF6B35', linestyle='--',
            linewidth=1.5, alpha=0.7)

ax3.set_xlabel('-log₁₀(p-value)', color='white', fontsize=11)
ax3.set_title('Reactome 2022 Pathway Enrichment\nTop 12 Terms',
              color='white', fontsize=12, fontweight='bold')
ax3.tick_params(colors='white', labelsize=8.5)
ax3.xaxis.label.set_color('white')
for sp in ['top', 'right']:
    ax3.spines[sp].set_visible(False)
for sp in ['bottom', 'left']:
    ax3.spines[sp].set_color('#4a5568')

fig.suptitle(
    'Multi-Database Pathway Enrichment Analysis — Alzheimer\'s Disease Network Pharmacology\n'
    'Curcumin · Quercetin · Berberine · Resveratrol · Kaempferol',
    color='white', fontsize=15, fontweight='bold', y=1.015
)

plt.savefig(COMBINED_PNG, dpi=300, bbox_inches='tight',
            facecolor='#0d1117', edgecolor='none')
plt.close()
print(f"    Combined figure → {COMBINED_PNG}")

# ============================================================
# SECTION 6 — FIGURE 2: AD-SPECIFIC KEGG DOT PLOT
# ============================================================

print("\n[3] Generating AD-specific KEGG dot plot...")

# Pick AD-relevant pathways only + fill to 15 total
ad_only  = df_kegg[df_kegg['AD_Relevant']].head(15).copy()
non_ad   = df_kegg[~df_kegg['AD_Relevant']].head(max(0, 15 - len(ad_only))).copy()
dot_df   = pd.concat([ad_only, non_ad]).sort_values('P_value').head(15)
dot_df   = dot_df.sort_values('log10P').reset_index(drop=True)

fig2, ax = plt.subplots(figsize=(15, 9))
fig2.patch.set_facecolor('#0d1117')
ax.set_facecolor('#161b22')

dot_colors = ['#FFD700' if r else '#4ECDC4' for r in dot_df['AD_Relevant']]
dot_sizes  = dot_df['log10P'] * 22

scatter = ax.scatter(
    dot_df['log10P'],
    range(len(dot_df)),
    s=dot_sizes * 3.5,
    c=dot_colors,
    edgecolors='white',
    linewidths=0.9,
    alpha=0.92,
    zorder=3
)

for i in range(len(dot_df)):
    ax.axhline(y=i, color='#2d3748', linewidth=0.5,
               linestyle='--', alpha=0.4, zorder=1)

ax.axvline(x=1.301, color='#FF6B35', linestyle='--',
           linewidth=1.8, alpha=0.85, zorder=2)
ax.text(1.35, -0.8, 'p = 0.05', color='#FF6B35',
        fontsize=9.5, va='bottom', fontweight='bold')

ax.set_yticks(range(len(dot_df)))
ax.set_yticklabels(dot_df['Display'].values, color='white', fontsize=10.5)
ax.set_xlabel('-log₁₀(p-value)   [dot size ∝ significance]',
              color='white', fontsize=12)
ax.set_title(
    'AD-Relevant KEGG Pathway Enrichment — Dot Plot\n'
    'Alzheimer\'s Disease | Network Pharmacology Study',
    color='white', fontsize=14, fontweight='bold', pad=15
)
ax.tick_params(colors='white')
ax.xaxis.label.set_color('white')
for sp in ['top', 'right']:
    ax.spines[sp].set_visible(False)
for sp in ['bottom', 'left']:
    ax.spines[sp].set_color('#4a5568')

legend_dot = [
    mpatches.Patch(color='#FFD700',
                   label='AD / Neurodegeneration / Key Signaling pathways'),
    mpatches.Patch(color='#4ECDC4',
                   label='Other significant pathways'),
    plt.Line2D([0], [0], color='#FF6B35', linestyle='--',
               linewidth=2, label='p = 0.05 threshold'),
]
ax.legend(handles=legend_dot, loc='lower right',
          facecolor='#2d3748', edgecolor='#4a5568',
          labelcolor='white', fontsize=10.5, framealpha=0.9)

plt.tight_layout()
plt.savefig(DOTPLOT_PNG, dpi=300, bbox_inches='tight',
            facecolor='#0d1117', edgecolor='none')
plt.close()
print(f"    Dot plot → {DOTPLOT_PNG}")

# ============================================================
# SECTION 7 — PRINT KEY PATHWAY CONFIRMATIONS
# ============================================================

print("\n" + "=" * 60)
print("STEP 7 COMPLETE — KEY PATHWAY CONFIRMATIONS")
print("=" * 60)

key_checks = [
    ("ALZHEIMER DISEASE",                          "KEGG",     df_kegg),
    ("PATHWAYS OF NEURODEGENERATION",              "KEGG",     df_kegg),
    ("PI3K-AKT SIGNALING PATHWAY",                "KEGG",     df_kegg),
    ("TNF SIGNALING PATHWAY",                     "KEGG",     df_kegg),
    ("APOPTOSIS",                                  "KEGG",     df_kegg),
    ("P53 SIGNALING PATHWAY",                     "KEGG",     df_kegg),
    ("MAPK SIGNALING PATHWAY",                    "KEGG",     df_kegg),
    ("KEAP1-NFE2L2 Pathway",                      "Reactome", df_reactome),
    ("PIP3 Activates AKT Signaling",              "Reactome", df_reactome),
    ("Intrinsic Pathway for Apoptosis",           "Reactome", df_reactome),
]

print(f"\n  {'Source':<10} {'p-value':<12} Pathway")
print(f"  {'------':<10} {'-------':<12} -------")
for pathway, source, df in key_checks:
    mask = df['Pathway'].str.upper().str.contains(
        pathway.upper().split()[0], na=False
    )
    hit = df[mask]
    if not hit.empty:
        p = hit.iloc[0]['P_value']
        name = hit.iloc[0]['Pathway'][:50]
        print(f"  {source:<10} p={p:.2e}  {name}")
    else:
        print(f"  {source:<10}             {pathway}")

print(f"\n  Output files:")
print(f"  → pathway_enrichment_combined.png")
print(f"  → kegg_dotplot.png")
