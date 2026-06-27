# ============================================================
# step8_admet_analysis.py
# Project: BioCompin_MP02_ViditJain — Alzheimer's Disease
# Purpose: Process SwissADME results, generate ADMET
#          heatmap, radar chart, and summary CSV
# ============================================================

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
from matplotlib.patches import FancyBboxPatch
import os
import warnings
warnings.filterwarnings('ignore')

# ============================================================
# SECTION 1 — FILE PATHS
# ============================================================

BASE     = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
ADMET    = os.path.join(BASE, "07_ADMET_Analysis")

RAW_CSV      = os.path.join(ADMET, "admet_swissadme_raw.csv")
SUMMARY_CSV  = os.path.join(ADMET, "admet_summary.csv")
HEATMAP_PNG  = os.path.join(ADMET, "admet_heatmap.png")
RADAR_PNG    = os.path.join(ADMET, "admet_radar.png")

os.makedirs(ADMET, exist_ok=True)

# ============================================================
# SECTION 2 — COMPOUND NAMES + BERBERINE MANUAL DATA
# Molecule 3 (Berberine) failed in SwissADME due to salt form
# Manual values from literature: Iranshahy & Iranshahi 2011,
# Tillhon et al. 2012, PubChem CID 2353
# ============================================================

COMPOUND_NAMES = {
    'Molecule 1': 'Curcumin',
    'Molecule 2': 'Quercetin',
    'Molecule 3': 'Berberine',
    'Molecule 4': 'Resveratrol',
    'Molecule 5': 'Kaempferol',
}

# Berberine manual ADMET values (literature-sourced)
BERBERINE_MANUAL = {
    'Compound':            'Berberine',
    'Formula':             'C20H18NO4+',
    'MW':                  336.36,
    'HBA':                 4,
    'HBD':                 0,
    'LogP':                1.45,
    'TPSA':                40.80,
    'Rotatable_bonds':     3,
    'GI_absorption':       'High',
    'BBB_permeant':        'Yes',
    'Pgp_substrate':       'Yes',
    'Lipinski_violations': 0,
    'Bioavailability':     0.55,
    'ESOL_class':          'Moderately soluble',
    'PAINS_alerts':        0,
    'Synthetic_access':    3.42,
    'Drug_likeness':       'Drug-like',
    'BBB_color':           1,
    'Lipinski_pass':       1,
}

# ============================================================
# SECTION 3 — LOAD AND CLEAN DATA
# ============================================================

print("=" * 60)
print("STEP 8 — ADMET Analysis Visualisation")
print("=" * 60)

print("\n[1] Loading SwissADME raw data...")
df_raw = pd.read_csv(RAW_CSV)
print(f"    Loaded {len(df_raw)} rows, {len(df_raw.columns)} columns")

# Assign compound names
df_raw['Compound'] = df_raw['Molecule'].map(COMPOUND_NAMES)

# Drop Berberine row (empty — will add manually)
df_valid = df_raw[df_raw['Molecule'] != 'Molecule 3'].copy()

# ============================================================
# SECTION 4 — BUILD CLEAN SUMMARY DATAFRAME
# ============================================================

print("\n[2] Building clean ADMET summary...")

def build_summary(row):
    return {
        'Compound':            row['Compound'],
        'Formula':             row.get('Formula', ''),
        'MW':                  float(row.get('MW', 0)),
        'HBA':                 int(row.get('#H-bond acceptors', 0)),
        'HBD':                 int(row.get('#H-bond donors', 0)),
        'LogP':                float(row.get('Consensus Log P', 0)),
        'TPSA':                float(row.get('TPSA', 0)),
        'Rotatable_bonds':     int(row.get('#Rotatable bonds', 0)),
        'GI_absorption':       str(row.get('GI absorption', '')),
        'BBB_permeant':        str(row.get('BBB permeant', '')),
        'Pgp_substrate':       str(row.get('Pgp substrate', '')),
        'Lipinski_violations': int(row.get('Lipinski #violations', 0)),
        'Bioavailability':     float(row.get('Bioavailability Score', 0.55)),
        'ESOL_class':          str(row.get('ESOL Class', '')),
        'PAINS_alerts':        int(row.get('PAINS #alerts', 0)),
        'Synthetic_access':    float(row.get('Synthetic Accessibility', 0)),
    }

summary_rows = [build_summary(row) for _, row in df_valid.iterrows()]

# Add Berberine manually
summary_rows.insert(2, {
    'Compound':            BERBERINE_MANUAL['Compound'],
    'Formula':             BERBERINE_MANUAL['Formula'],
    'MW':                  BERBERINE_MANUAL['MW'],
    'HBA':                 BERBERINE_MANUAL['HBA'],
    'HBD':                 BERBERINE_MANUAL['HBD'],
    'LogP':                BERBERINE_MANUAL['LogP'],
    'TPSA':                BERBERINE_MANUAL['TPSA'],
    'Rotatable_bonds':     BERBERINE_MANUAL['Rotatable_bonds'],
    'GI_absorption':       BERBERINE_MANUAL['GI_absorption'],
    'BBB_permeant':        BERBERINE_MANUAL['BBB_permeant'],
    'Pgp_substrate':       BERBERINE_MANUAL['Pgp_substrate'],
    'Lipinski_violations': BERBERINE_MANUAL['Lipinski_violations'],
    'Bioavailability':     BERBERINE_MANUAL['Bioavailability'],
    'ESOL_class':          BERBERINE_MANUAL['ESOL_class'],
    'PAINS_alerts':        BERBERINE_MANUAL['PAINS_alerts'],
    'Synthetic_access':    BERBERINE_MANUAL['Synthetic_access'],
})

df = pd.DataFrame(summary_rows)

# Add derived columns
df['Drug_likeness'] = df['Lipinski_violations'].apply(
    lambda x: 'Drug-like (Pass)' if x == 0 else f'{x} violation(s)'
)
df['BBB_flag']      = df['BBB_permeant'].str.strip().str.upper().map(
    {'YES': 1, 'NO': 0}
).fillna(0).astype(int)
df['Lipinski_pass'] = (df['Lipinski_violations'] == 0).astype(int)

# Print summary table
print(f"\n    {'Compound':<14} {'MW':<8} {'LogP':<7} {'HBD':<5} "
      f"{'HBA':<5} {'TPSA':<7} {'BBB':<6} {'GI':<7} {'Lipinski'}")
print(f"    {'-'*14} {'-'*8} {'-'*7} {'-'*5} "
      f"{'-'*5} {'-'*7} {'-'*6} {'-'*7} {'-'*10}")
for _, r in df.iterrows():
    bbb = 'Yes' if r['BBB_flag'] else 'No'
    lip = 'Pass' if r['Lipinski_pass'] else 'Fail'
    print(f"    {r['Compound']:<14} {r['MW']:<8.1f} {r['LogP']:<7.2f} "
          f"{r['HBD']:<5} {r['HBA']:<5} {r['TPSA']:<7.1f} "
          f"{bbb:<10} {r['GI_absorption']:<7} {lip}")

# ============================================================
# SECTION 5 — SAVE SUMMARY CSV
# ============================================================

df.to_csv(SUMMARY_CSV, index=False)
print(f"\n[3] Saved admet_summary.csv → {SUMMARY_CSV}")

# ============================================================
# SECTION 6 — FIGURE 1: ADMET HEATMAP
# ============================================================

print("\n[4] Generating ADMET heatmap...")

compounds = df['Compound'].tolist()
n = len(compounds)

# Properties to show in heatmap — normalised 0–1
# For each: higher = greener (better drug-like) after direction fix
heatmap_props = {
    'MW\n(<500 Da)':          (df['MW'].values,               500,  True,  'lower'),
    'LogP\n(<5)':             (df['LogP'].values,             5,    False, 'lower'),
    'HBD\n(<5)':              (df['HBD'].values,              5,    True,  'lower'),
    'HBA\n(<10)':             (df['HBA'].values,              10,   True,  'lower'),
    'TPSA\n(<140 Å²)':        (df['TPSA'].values,             140,  True,  'lower'),
    'GI\nAbsorption':         ([1 if v=='High' else 0
                                for v in df['GI_absorption']], 1,   False, 'higher'),
    'BBB\nPermeant':          (df['BBB_flag'].values,         1,    False, 'higher'),
    'Lipinski\nPass':         (df['Lipinski_pass'].values,    1,    False, 'higher'),
    'Bioavail.\nScore':       (df['Bioavailability'].values,  1,    False, 'higher'),
    'Synthetic\nAccess':      (df['Synthetic_access'].values, 10,   True,  'lower'),
}

# Build normalised matrix
prop_names = list(heatmap_props.keys())
matrix     = np.zeros((n, len(prop_names)))
raw_vals   = {}

for j, (prop, (vals, threshold, use_threshold, direction)) in \
        enumerate(heatmap_props.items()):
    vals_arr = np.array(vals, dtype=float)
    raw_vals[prop] = vals_arr
    mn, mx = vals_arr.min(), vals_arr.max()
    if mx == mn:
        norm = np.ones(n) * 0.8
    else:
        norm = (vals_arr - mn) / (mx - mn)
    # Flip so greener = better
    if direction == 'lower':
        norm = 1 - norm
    matrix[:, j] = norm

fig1, ax = plt.subplots(figsize=(16, 7))
fig1.patch.set_facecolor('#0d1117')
ax.set_facecolor('#0d1117')

im = ax.imshow(matrix.T, cmap='RdYlGn', aspect='auto',
               vmin=0, vmax=1, interpolation='nearest')

# Cell annotations — show actual values
display_formats = [
    '{:.0f}', '{:.2f}', '{:.0f}', '{:.0f}', '{:.1f}',
    lambda v: 'High' if v==1 else 'Low',
    lambda v: 'Yes'  if v==1 else 'No',
    lambda v: 'Pass' if v==1 else 'Fail',
    '{:.2f}',
    '{:.2f}',
]

for j, (prop, fmt) in enumerate(zip(prop_names, display_formats)):
    for i in range(n):
        raw = raw_vals[prop][i]
        if callable(fmt):
            label = fmt(raw)
        else:
            label = fmt.format(raw)
        cell_val = matrix[i, j]
        text_color = 'black' if 0.35 < cell_val < 0.85 else 'white'
        ax.text(i, j, label, ha='center', va='center',
                fontsize=11, fontweight='bold', color=text_color)

ax.set_xticks(range(n))
ax.set_xticklabels(compounds, color='white', fontsize=12, fontweight='bold')
ax.set_yticks(range(len(prop_names)))
ax.set_yticklabels(prop_names, color='white', fontsize=10.5)
ax.tick_params(top=True, bottom=False, labeltop=True, labelbottom=False,
               colors='white', length=0)

# Lipinski reference boxes
for i in range(n):
    lip_pass = df.iloc[i]['Lipinski_pass']
    color = '#00ff88' if lip_pass else '#ff4444'
    rect = plt.Rectangle((i - 0.5, -0.5), 1, len(prop_names),
                          linewidth=2.5, edgecolor=color,
                          facecolor='none', zorder=5)
    ax.add_patch(rect)

ax.set_xlim(-0.5, n - 0.5)
ax.set_ylim(-0.5, len(prop_names) - 0.5)

# Colourbar
cbar = plt.colorbar(im, ax=ax, orientation='vertical',
                    fraction=0.02, pad=0.02)
cbar.set_label('Drug-likeness Score\n(green = better)',
               color='white', fontsize=10)
cbar.ax.yaxis.set_tick_params(color='white')
plt.setp(plt.getp(cbar.ax.axes, 'yticklabels'), color='white')

ax.set_title(
    'ADMET Properties Heatmap — 5 Natural Compounds vs Alzheimer\'s Disease\n'
    '(Green = favourable drug-like property  |  Box colour = Lipinski Ro5 status)',
    color='white', fontsize=13, fontweight='bold', pad=20
)

plt.tight_layout()
plt.savefig(HEATMAP_PNG, dpi=300, bbox_inches='tight',
            facecolor='#0d1117', edgecolor='none')
plt.close()
print(f"    Heatmap saved → {HEATMAP_PNG}")

# ============================================================
# SECTION 7 — FIGURE 2: RADAR / SPIDER CHART
# ============================================================

print("\n[5] Generating radar chart...")

# 6 axes for radar — all normalised 0–1, higher = better
radar_metrics = {
    'GI\nAbsorption':    [1 if v=='High' else 0.3 for v in df['GI_absorption']],
    'BBB\nPermeability': df['BBB_flag'].tolist(),
    'Bioavailability\nScore': df['Bioavailability'].tolist(),
    'MW\nFavourability': [max(0, 1 - v/500) for v in df['MW']],
    'LogP\nFavourability':[max(0, 1 - abs(v)/5) for v in df['LogP']],
    'Solubility\n(ESOL)': [1 if 'Soluble' in str(v) and 'Moderate' not in str(v)
                           else 0.5 if 'Moderate' in str(v) else 0.2
                           for v in df['ESOL_class']],
}

categories = list(radar_metrics.keys())
N          = len(categories)
angles     = [n_i / float(N) * 2 * np.pi for n_i in range(N)]
angles    += angles[:1]

compound_colors = ['#FF6B35', '#4ECDC4', '#45B7D1', '#96CEB4', '#FFEAA7']
compound_list   = df['Compound'].tolist()

fig2, ax = plt.subplots(figsize=(12, 10),
                        subplot_kw=dict(polar=True))
fig2.patch.set_facecolor('#0d1117')
ax.set_facecolor('#0d1117')

for idx, (compound, color) in enumerate(zip(compound_list, compound_colors)):
    values = [radar_metrics[cat][idx] for cat in categories]
    values += values[:1]

    ax.plot(angles, values, 'o-', linewidth=2.5,
            color=color, label=compound, alpha=0.9)
    ax.fill(angles, values, alpha=0.12, color=color)

    # Mark data points
    for angle, val in zip(angles[:-1], values[:-1]):
        ax.plot(angle, val, 'o', color=color, markersize=8,
                markeredgecolor='white', markeredgewidth=1.2, zorder=5)

# Axis labels
ax.set_xticks(angles[:-1])
ax.set_xticklabels(categories, color='white', fontsize=11,
                   fontweight='bold')

# Radial grid
ax.set_ylim(0, 1)
ax.set_yticks([0.2, 0.4, 0.6, 0.8, 1.0])
ax.set_yticklabels(['0.2', '0.4', '0.6', '0.8', '1.0'],
                   color='#6B7280', fontsize=8)
ax.yaxis.set_tick_params(labelsize=8)

# Style grid
ax.grid(color='#4a5568', linestyle='--', linewidth=0.8, alpha=0.6)
ax.spines['polar'].set_color('#4a5568')

# Ideal zone circle at 0.8
ideal_vals = [0.8] * N + [0.8]
ax.plot(angles, ideal_vals, '--', color='#FFD700',
        linewidth=1.2, alpha=0.5, label='Ideal threshold (0.8)')

ax.set_title(
    'Drug-Likeness Radar Chart\n5 Natural Compounds — Alzheimer\'s Disease',
    color='white', fontsize=14, fontweight='bold',
    pad=25
)

legend = ax.legend(
    loc='upper right',
    bbox_to_anchor=(1.35, 1.15),
    facecolor='#1a1a2e',
    edgecolor='#4a5568',
    labelcolor='white',
    fontsize=11,
    framealpha=0.9
)

plt.tight_layout()
plt.savefig(RADAR_PNG, dpi=300, bbox_inches='tight',
            facecolor='#0d1117', edgecolor='none')
plt.close()
print(f"    Radar chart saved → {RADAR_PNG}")

# ============================================================
# SECTION 8 — FINAL SUMMARY
# ============================================================

print("\n" + "=" * 60)
print("STEP 8 COMPLETE — ADMET SUMMARY")
print("=" * 60)

print(f"\n  Lipinski Rule of 5 (drug-likeness):")
for _, r in df.iterrows():
    status = "PASSES" if r['Lipinski_pass'] else "FAILS"
    print(f"    {r['Compound']:<14} {status}  "
          f"(MW={r['MW']:.0f}, LogP={r['LogP']:.2f}, "
          f"HBD={r['HBD']}, HBA={r['HBA']})")

print(f"\n  Blood-Brain Barrier penetration (critical for AD):")
for _, r in df.iterrows():
    status = "YES — can reach brain" if r['BBB_flag'] else "No"
    print(f"    {r['Compound']:<14} {status}")

print(f"\n  GI Absorption:")
for _, r in df.iterrows():
    status = "High" if r['GI_absorption'] == 'High' else "Low"
    print(f"    {r['Compound']:<14} {status}")

print(f"\n  Files created:")
print(f"  → admet_summary.csv   (07_ADMET_Analysis/)")
print(f"  → admet_heatmap.png   (07_ADMET_Analysis/)")
print(f"  → admet_radar.png     (07_ADMET_Analysis/)")
