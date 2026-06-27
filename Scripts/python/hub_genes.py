# ============================================================
# step6_hub_genes.py
# Project: BioCompin_MP02_ViditJain — Alzheimer's Disease
# Purpose: Identify hub genes from PPI network using
#          4 topology metrics: Degree, Betweenness,
#          Closeness Centrality, PageRank
# Input:   04_PPI_Network/string_ppi_network.tsv
# Output:  05_Hub_Genes/network_topology.csv
#          05_Hub_Genes/hub_genes_topology.png
#          05_Hub_Genes/hub_genes_top10_barplot.png
# ============================================================

import pandas as pd
import numpy as np
import networkx as nx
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

BASE     = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
PPI_DIR  = os.path.join(BASE, "04_PPI_Network")
OUT_DIR  = os.path.join(BASE, "05_Hub_Genes")

TSV_FILE        = os.path.join(PPI_DIR, "string_ppi_network.tsv")
TOPOLOGY_CSV    = os.path.join(OUT_DIR,  "network_topology.csv")
NETWORK_PNG     = os.path.join(OUT_DIR,  "hub_genes_topology.png")
BARPLOT_PNG     = os.path.join(OUT_DIR,  "hub_genes_top10_barplot.png")

os.makedirs(OUT_DIR, exist_ok=True)

# ============================================================
# SECTION 2 — LOAD PPI NETWORK
# ============================================================

print("=" * 60)
print("STEP 6 — Hub Gene Identification via Network Topology")
print("=" * 60)

print("\n[1] Loading STRING PPI network...")
df_ppi = pd.read_csv(TSV_FILE, sep='\t')

# The first column is named '#node1' — rename it cleanly
df_ppi.columns = [c.replace('#', '').strip() for c in df_ppi.columns]
print(f"    Loaded {len(df_ppi)} interactions")
print(f"    Columns: {list(df_ppi.columns)}")

# Use combined_score as edge weight (0–1 scale)
# STRING scores are already 0–1000 normalized to 0–1 in this export
# Check the range first
score_max = df_ppi['combined_score'].max()
if score_max > 1:
    df_ppi['weight'] = df_ppi['combined_score'] / 1000.0
    print(f"    Score range: 0–{score_max:.0f} → normalising to 0–1")
else:
    df_ppi['weight'] = df_ppi['combined_score']
    print(f"    Score range: 0–1 (already normalised)")

# ============================================================
# SECTION 3 — BUILD NETWORKX GRAPH
# ============================================================

print("\n[2] Building NetworkX graph...")
G = nx.Graph()

for _, row in df_ppi.iterrows():
    G.add_edge(row['node1'], row['node2'], weight=row['weight'])

print(f"    Nodes (genes): {G.number_of_nodes()}")
print(f"    Edges (interactions): {G.number_of_edges()}")
print(f"    Network density: {nx.density(G):.4f}")

# ============================================================
# SECTION 4 — CALCULATE TOPOLOGY METRICS
# ============================================================

print("\n[3] Calculating topology metrics (this may take ~30s)...")

# Degree — number of direct interactions
degree_dict = dict(G.degree())
print("    Degree calculated")

# Betweenness Centrality — how often a node lies on shortest paths
betweenness_dict = nx.betweenness_centrality(G, weight='weight', normalized=True)
print("    Betweenness centrality calculated")

# Closeness Centrality — how close a node is to all others
closeness_dict = nx.closeness_centrality(G, distance='weight')
print("    Closeness centrality calculated")

# PageRank — network influence score
pagerank_dict = nx.pagerank(G, weight='weight', alpha=0.85)
print("    PageRank calculated")

# ============================================================
# SECTION 5 — BUILD TOPOLOGY DATAFRAME
# ============================================================

print("\n[4] Building topology dataframe...")

nodes = list(G.nodes())
df_topology = pd.DataFrame({
    'Gene':                  nodes,
    'Degree':                [degree_dict[n]       for n in nodes],
    'Betweenness_Centrality':[betweenness_dict[n]  for n in nodes],
    'Closeness_Centrality':  [closeness_dict[n]    for n in nodes],
    'PageRank':              [pagerank_dict[n]      for n in nodes],
})

# Normalise each metric to 0–1 for composite scoring
def norm(series):
    mn, mx = series.min(), series.max()
    if mx == mn:
        return series * 0
    return (series - mn) / (mx - mn)

df_topology['Degree_norm']      = norm(df_topology['Degree'])
df_topology['Betweenness_norm'] = norm(df_topology['Betweenness_Centrality'])
df_topology['Closeness_norm']   = norm(df_topology['Closeness_Centrality'])
df_topology['PageRank_norm']    = norm(df_topology['PageRank'])

# Composite Hub Score = equal weight average of all 4 normalised metrics
df_topology['Hub_Score'] = (
    df_topology['Degree_norm']      * 0.25 +
    df_topology['Betweenness_norm'] * 0.25 +
    df_topology['Closeness_norm']   * 0.25 +
    df_topology['PageRank_norm']    * 0.25
)

# Rank by Hub Score
df_topology = df_topology.sort_values('Hub_Score', ascending=False).reset_index(drop=True)
df_topology['Rank'] = df_topology.index + 1

# Tag top 10 as hub genes
df_topology['Is_Hub'] = df_topology['Rank'] <= 10

print(f"\n    ── TOP 10 HUB GENES ──────────────────────────────")
print(f"    {'Rank':<5} {'Gene':<14} {'Degree':<8} {'Hub_Score':<10}")
print(f"    {'----':<5} {'----':<14} {'------':<8} {'---------':<10}")
for _, row in df_topology[df_topology['Is_Hub']].iterrows():
    marker = " ★" if row['Gene'] in ['AKT1','TP53','EGFR','CASP3','GSK3B'] else ""
    print(f"    {int(row['Rank']):<5} {row['Gene']:<14} {int(row['Degree']):<8} {row['Hub_Score']:.4f}{marker}")

print(f"\n    ── PROJECT'S 5 KEY TARGETS ───────────────────────")
key_targets = ['AKT1', 'TP53', 'EGFR', 'CASP3', 'GSK3B']
for gene in key_targets:
    row = df_topology[df_topology['Gene'] == gene]
    if not row.empty:
        r = row.iloc[0]
        print(f"    {gene:<10} Rank #{int(r['Rank']):<4} Degree={int(r['Degree']):<4} Hub_Score={r['Hub_Score']:.4f}")
    else:
        print(f"    {gene:<10} ← NOT FOUND IN NETWORK")

# ============================================================
# SECTION 6 — SAVE TOPOLOGY CSV
# ============================================================

# Round floats for readability
cols_to_round = ['Betweenness_Centrality','Closeness_Centrality',
                 'PageRank','Hub_Score',
                 'Degree_norm','Betweenness_norm','Closeness_norm','PageRank_norm']
df_topology[cols_to_round] = df_topology[cols_to_round].round(6)

# Reorder columns for report
final_cols = ['Rank','Gene','Degree','Betweenness_Centrality',
              'Closeness_Centrality','PageRank','Hub_Score','Is_Hub']
df_topology[final_cols].to_csv(TOPOLOGY_CSV, index=False)

print(f"\n[5] Saved network_topology.csv ({len(df_topology)} genes)\n    → {TOPOLOGY_CSV}")

# ============================================================
# SECTION 7 — VISUALISATION 1: NETWORK PLOT
# ============================================================

print("\n[6] Generating hub gene network visualisation...")

fig = plt.figure(figsize=(20, 16))
fig.patch.set_facecolor('#0d1117')

# Use top 20 genes for a readable network plot
top20 = df_topology.head(20)['Gene'].tolist()
G_sub = G.subgraph(top20).copy()

# Layout
pos = nx.spring_layout(G_sub, seed=42, k=2.5)

# Node sizes scaled by Hub_Score
hub_scores = {row['Gene']: row['Hub_Score']
              for _, row in df_topology[df_topology['Gene'].isin(top20)].iterrows()}
node_sizes = [hub_scores.get(n, 0.1) * 6000 + 500 for n in G_sub.nodes()]

# Node colours — key targets get gold, top 10 get teal, rest get grey
def node_color(gene):
    if gene in ['AKT1', 'TP53', 'EGFR', 'CASP3', 'GSK3B']:
        return '#FFD700'   # gold — project's 5 key targets
    elif df_topology[df_topology['Gene'] == gene]['Rank'].values[0] <= 10:
        return '#4ECDC4'   # teal — top 10 hub genes
    else:
        return '#6B7280'   # grey — ranks 11–20

node_colors = [node_color(n) for n in G_sub.nodes()]

# Edge weights for width
edge_weights = [G_sub[u][v]['weight'] for u, v in G_sub.edges()]
edge_widths  = [w * 4 for w in edge_weights]
edge_colors  = [plt.cm.YlOrRd(w) for w in edge_weights]

# Draw
ax = fig.add_subplot(111)
ax.set_facecolor('#0d1117')

nx.draw_networkx_edges(
    G_sub, pos, ax=ax,
    width=edge_widths,
    edge_color=edge_colors,
    alpha=0.6
)

nx.draw_networkx_nodes(
    G_sub, pos, ax=ax,
    node_size=node_sizes,
    node_color=node_colors,
    edgecolors='white',
    linewidths=1.5,
    alpha=0.95
)

nx.draw_networkx_labels(
    G_sub, pos, ax=ax,
    font_size=10,
    font_color='white',
    font_weight='bold'
)

# Legend
legend_elements = [
    mpatches.Patch(color='#FFD700', label='5 Key AD Targets (AKT1, TP53, EGFR, CASP3, GSK3B)'),
    mpatches.Patch(color='#4ECDC4', label='Top 10 Hub Genes'),
    mpatches.Patch(color='#6B7280', label='Ranks 11–20'),
]
ax.legend(
    handles=legend_elements,
    loc='lower left',
    facecolor='#1a1a2e',
    edgecolor='#4a5568',
    labelcolor='white',
    fontsize=11,
    framealpha=0.9
)

ax.set_title(
    'PPI Hub Gene Network — Top 20 Genes by Composite Hub Score\n'
    'Alzheimer\'s Disease | Network Pharmacology Analysis',
    color='white', fontsize=16, fontweight='bold', pad=20
)
ax.axis('off')

plt.tight_layout()
plt.savefig(NETWORK_PNG, dpi=300, bbox_inches='tight',
            facecolor='#0d1117', edgecolor='none')
plt.close()
print(f"    Network plot saved → {NETWORK_PNG}")

# ============================================================
# SECTION 8 — VISUALISATION 2: TOP 10 BAR PLOT
# ============================================================

print("\n[7] Generating top 10 hub genes bar chart...")

top10 = df_topology.head(10)
fig, axes = plt.subplots(2, 2, figsize=(18, 12))
fig.patch.set_facecolor('#0d1117')

metrics = [
    ('Degree',                 'Number of Interactions', '#FF6B35'),
    ('Betweenness_Centrality', 'Betweenness Centrality', '#4ECDC4'),
    ('Closeness_Centrality',   'Closeness Centrality',   '#45B7D1'),
    ('Hub_Score',              'Composite Hub Score',    '#FFD700'),
]

for ax, (metric, ylabel, color) in zip(axes.flat, metrics):
    ax.set_facecolor('#161b22')

    # Highlight project's 5 key targets in gold
    bar_colors = [
        '#FFD700' if g in ['AKT1','TP53','EGFR','CASP3','GSK3B'] else color
        for g in top10['Gene']
    ]

    bars = ax.barh(
        top10['Gene'][::-1],
        top10[metric][::-1],
        color=bar_colors[::-1],
        edgecolor='#2d3748',
        linewidth=0.8,
        height=0.65
    )

    # Value labels on bars
    for bar in bars:
        val = bar.get_width()
        label = f'{val:.0f}' if metric == 'Degree' else f'{val:.4f}'
        ax.text(val * 1.01, bar.get_y() + bar.get_height()/2,
                label, va='center', color='white', fontsize=9)

    ax.set_xlabel(ylabel, color='white', fontsize=11)
    ax.set_title(f'Top 10 Genes — {ylabel}',
                 color='white', fontsize=12, fontweight='bold')
    ax.tick_params(colors='white', labelsize=10)
    ax.xaxis.label.set_color('white')
    for spine in ['top', 'right']:
        ax.spines[spine].set_visible(False)
    for spine in ['bottom', 'left']:
        ax.spines[spine].set_color('#4a5568')
    ax.set_facecolor('#161b22')

fig.suptitle(
    'Hub Gene Topology Analysis — Alzheimer\'s Disease PPI Network\n'
    'Curcumin · Quercetin · Berberine · Resveratrol · Kaempferol',
    color='white', fontsize=15, fontweight='bold', y=1.01
)

plt.tight_layout()
plt.savefig(BARPLOT_PNG, dpi=300, bbox_inches='tight',
            facecolor='#0d1117', edgecolor='none')
plt.close()
print(f"    Bar plot saved → {BARPLOT_PNG}")

# ============================================================
# SECTION 9 — FINAL SUMMARY
# ============================================================

print("\n" + "=" * 60)
print("STEP 6 COMPLETE — HUB GENE SUMMARY")
print("=" * 60)
print(f"\n  Files created:")
print(f"  → network_topology.csv        (05_Hub_Genes/)")
print(f"  → hub_genes_topology.png      (05_Hub_Genes/)")
print(f"  → hub_genes_top10_barplot.png (05_Hub_Genes/)")
print(f"\n  Network: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges")
print(f"\n  TOP 10 HUB GENES (your final hub genes for Steps 7–9):")
for _, row in df_topology.head(10).iterrows():
    marker = " ◄ KEY TARGET" if row['Gene'] in key_targets else ""
    print(f"    #{int(row['Rank']):<3} {row['Gene']:<14} Hub_Score={row['Hub_Score']:.4f}{marker}")
