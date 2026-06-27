# ============================================================
# step9_docking_heatmap.py
# Project: BioCompin_MP02_ViditJain — Alzheimer's Disease
# Purpose: Visualise molecular docking scores as heatmap
#          + best binding pair annotation
# ============================================================

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
import os

# ============================================================
# SECTION 1 — FILE PATHS
# ============================================================

BASE     = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DOCK_DIR = os.path.join(BASE, "08_Molecular_Docking")

SCORES_CSV   = os.path.join(DOCK_DIR, "docking_scores.csv")
HEATMAP_PNG  = os.path.join(DOCK_DIR, "docking_heatmap.png")
SUMMARY_PNG  = os.path.join(DOCK_DIR, "docking_summary.png")

os.makedirs(DOCK_DIR, exist_ok=True)

# ============================================================
# SECTION 2 — LOAD SCORES
# ============================================================

print("=" * 60)
print("STEP 9 — Molecular Docking Visualisation")
print("=" * 60)

df = pd.read_csv(SCORES_CSV)
df = df.set_index('Compound')

compounds = df.index.tolist()
proteins  = ['AKT1\n(4EJN)', 'GSK3B\n(1Q5K)',
             'EGFR\n(1IVO)', 'CASP3\n(2J30)', 'TP53\n(2OCJ)']
df.columns = proteins

matrix = df.values.astype(float)

print(f"\n  Docking scores loaded: {len(compounds)} compounds × {len(proteins)} proteins")
print(f"\n  {'Compound':<14}", end="")
for p in ['AKT1','GSK3B','EGFR','CASP3','TP53']:
    print(f"  {p:<8}", end="")
print()
print(f"  {'-'*14}", end="")
for _ in proteins:
    print(f"  {'-'*8}", end="")
print()
for i, comp in enumerate(compounds):
    print(f"  {comp:<14}", end="")
    for j in range(len(proteins)):
        print(f"  {matrix[i,j]:<8.1f}", end="")
    print()

# Best overall
best_idx   = np.unravel_index(np.argmin(matrix), matrix.shape)
best_comp  = compounds[best_idx[0]]
best_prot  = proteins[best_idx[1]].replace('\n', ' ')
best_score = matrix[best_idx]
print(f"\n  BEST BINDING: {best_comp} vs {best_prot} = {best_score} kcal/mol")
print(f"  → This complex goes to Step 10 (MD Simulation)")

# ============================================================
# SECTION 3 — FIGURE 1: DOCKING SCORE HEATMAP
# ============================================================

print("\n[1] Generating docking score heatmap...")

fig, ax = plt.subplots(figsize=(14, 7))
fig.patch.set_facecolor('#0d1117')
ax.set_facecolor('#0d1117')

# Custom colormap: dark red (weak) → gold → dark green (strong)
from matplotlib.colors import LinearSegmentedColormap
colors_list = ['#8B0000', '#CC2200', '#FF6B35',
               '#FFD700', '#90EE90', '#006400']
cmap = LinearSegmentedColormap.from_list('docking', colors_list, N=256)

# Scores are negative — more negative = stronger = "better"
# Reverse: flip sign so stronger = higher number = greener
im = ax.imshow(-matrix, cmap=cmap, aspect='auto',
               vmin=6.0, vmax=10.5)

# Annotate every cell
for i in range(len(compounds)):
    for j in range(len(proteins)):
        score = matrix[i, j]
        # White text on dark cells, black on bright
        norm_val = (-score - 6.0) / (10.5 - 6.0)
        txt_color = 'white' if norm_val < 0.55 else 'black'

        # Mark best score with star
        is_best = (i == best_idx[0] and j == best_idx[1])
        label = f"{score}\n★" if is_best else f"{score}"
        weight = 'bold' if is_best else 'normal'
        size   = 13 if is_best else 12

        ax.text(j, i, label, ha='center', va='center',
                color=txt_color, fontsize=size,
                fontweight=weight)

# Axis labels
ax.set_xticks(range(len(proteins)))
ax.set_xticklabels(proteins, color='white', fontsize=11,
                   fontweight='bold')
ax.set_yticks(range(len(compounds)))
ax.set_yticklabels(compounds, color='white', fontsize=12,
                   fontweight='bold')
ax.tick_params(top=True, bottom=False,
               labeltop=True, labelbottom=False,
               colors='white', length=0)

# Highlight best cell with bright border
best_rect = plt.Rectangle(
    (best_idx[1] - 0.5, best_idx[0] - 0.5), 1, 1,
    linewidth=4, edgecolor='white',
    facecolor='none', zorder=5
)
ax.add_patch(best_rect)

# Colourbar
cbar = plt.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
cbar.set_label('Binding Affinity\n(darker = stronger binding)',
               color='white', fontsize=10)
cbar.ax.yaxis.set_tick_params(color='white')
# Relabel ticks to show actual negative values
ticks = cbar.get_ticks()
cbar.set_ticklabels([f'−{t:.1f}' for t in ticks])
plt.setp(plt.getp(cbar.ax.axes, 'yticklabels'), color='white')

ax.set_title(
    'Molecular Docking Binding Affinity Heatmap (kcal/mol)\n'
    'Alzheimer\'s Disease | 5 Natural Compounds × 5 Hub Gene Proteins\n'
    '★ = Best binding pair → selected for MD Simulation',
    color='white', fontsize=13, fontweight='bold', pad=20
)

# Grid lines between cells
for x in np.arange(-0.5, len(proteins), 1):
    ax.axvline(x, color='#0d1117', linewidth=2)
for y in np.arange(-0.5, len(compounds), 1):
    ax.axhline(y, color='#0d1117', linewidth=2)

plt.tight_layout()
plt.savefig(HEATMAP_PNG, dpi=300, bbox_inches='tight',
            facecolor='#0d1117', edgecolor='none')
plt.close()
print(f"    Heatmap saved → {HEATMAP_PNG}")

# ============================================================
# SECTION 4 — FIGURE 2: SUMMARY BAR CHART
# ============================================================

print("\n[2] Generating docking summary bar chart...")

fig2, axes = plt.subplots(1, 2, figsize=(20, 8))
fig2.patch.set_facecolor('#0d1117')

compound_colors = ['#FF6B35','#4ECDC4','#45B7D1','#96CEB4','#FFEAA7']
protein_colors  = ['#FF6B35','#4ECDC4','#45B7D1','#96CEB4','#FFEAA7']

# ── LEFT: Best score per compound ────────────────────────────
ax1 = axes[0]
ax1.set_facecolor('#161b22')

best_per_compound = [-matrix[i].min() for i in range(len(compounds))]
sorted_idx = np.argsort(best_per_compound)[::-1]

bars1 = ax1.bar(
    range(len(compounds)),
    [best_per_compound[i] for i in sorted_idx],
    color=[compound_colors[i] for i in sorted_idx],
    edgecolor='#2d3748', linewidth=0.8, width=0.6
)

for bar in bars1:
    ax1.text(bar.get_x() + bar.get_width()/2,
             bar.get_height() + 0.05,
             f'−{bar.get_height():.1f}',
             ha='center', va='bottom',
             color='white', fontsize=12, fontweight='bold')

ax1.set_xticks(range(len(compounds)))
ax1.set_xticklabels([compounds[i] for i in sorted_idx],
                    color='white', fontsize=11,
                    rotation=15, ha='right')
ax1.set_ylabel('Best Binding Affinity (−kcal/mol)',
               color='white', fontsize=11)
ax1.set_title('Best Binding Score per Compound\n(higher = stronger)',
              color='white', fontsize=12, fontweight='bold')
ax1.tick_params(colors='white')
ax1.yaxis.label.set_color('white')
ax1.set_ylim(0, 12)
for sp in ['top','right']:
    ax1.spines[sp].set_visible(False)
for sp in ['bottom','left']:
    ax1.spines[sp].set_color('#4a5568')

# ── RIGHT: Average score per protein ─────────────────────────
ax2 = axes[1]
ax2.set_facecolor('#161b22')

avg_per_protein = [-matrix[:, j].mean() for j in range(len(proteins))]
prot_labels     = ['AKT1','GSK3B','EGFR','CASP3','TP53']
sorted_p_idx    = np.argsort(avg_per_protein)[::-1]

bars2 = ax2.bar(
    range(len(proteins)),
    [avg_per_protein[i] for i in sorted_p_idx],
    color=[protein_colors[i] for i in sorted_p_idx],
    edgecolor='#2d3748', linewidth=0.8, width=0.6
)

for bar in bars2:
    ax2.text(bar.get_x() + bar.get_width()/2,
             bar.get_height() + 0.05,
             f'−{bar.get_height():.2f}',
             ha='center', va='bottom',
             color='white', fontsize=12, fontweight='bold')

ax2.set_xticks(range(len(proteins)))
ax2.set_xticklabels([prot_labels[i] for i in sorted_p_idx],
                    color='white', fontsize=11)
ax2.set_ylabel('Average Binding Affinity (−kcal/mol)',
               color='white', fontsize=11)
ax2.set_title('Average Binding Score per Protein\n(higher = better target)',
              color='white', fontsize=12, fontweight='bold')
ax2.tick_params(colors='white')
ax2.yaxis.label.set_color('white')
ax2.set_ylim(0, 12)
for sp in ['top','right']:
    ax2.spines[sp].set_visible(False)
for sp in ['bottom','left']:
    ax2.spines[sp].set_color('#4a5568')

fig2.suptitle(
    'Molecular Docking Analysis Summary\n'
    'Alzheimer\'s Disease — 5 Natural Compounds × 5 Hub Gene Proteins',
    color='white', fontsize=14, fontweight='bold', y=1.01
)

plt.tight_layout()
plt.savefig(SUMMARY_PNG, dpi=300, bbox_inches='tight',
            facecolor='#0d1117', edgecolor='none')
plt.close()
print(f"    Summary chart saved → {SUMMARY_PNG}")

# ============================================================
# SECTION 5 — FINAL SUMMARY
# ============================================================

print("\n" + "=" * 60)
print("STEP 9 COMPLETE — DOCKING SUMMARY")
print("=" * 60)
print(f"\n  Best binding pair: {best_comp} vs {best_prot}")
print(f"     Binding affinity:  {best_score} kcal/mol")
print(f"     → Use this complex for Step 10 (MD Simulation)")
print(f"\n  Top 3 binding pairs overall:")
flat  = [(matrix[i,j], compounds[i],
          proteins[j].replace(chr(10),' '))
         for i in range(len(compounds))
         for j in range(len(proteins))]
flat.sort(key=lambda x: x[0])
for score, comp, prot in flat[:3]:
    print(f"    {comp:<14} vs {prot:<15} = {score:.1f} kcal/mol")
print(f"\n  Files created:")
print(f"  → docking_scores.csv     (08_Molecular_Docking/)")
print(f"  → docking_heatmap.png    (08_Molecular_Docking/)")
print(f"  → docking_summary.png    (08_Molecular_Docking/)")
