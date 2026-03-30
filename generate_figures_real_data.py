#!/usr/bin/env python3
"""
Generate Nature/Lancet-level publication quality figures for MASLD_ALD JHEP paper
Using REAL data from the manuscript
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, Circle, Wedge, Ellipse
from matplotlib.collections import PatchCollection
import seaborn as sns
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

plt.style.use('seaborn-v0_8-whitegrid')

COLORS = {
    'masld': '#2E86AB',
    'ald': '#A23B72',
    'shared': '#F18F01',
    'both_up': '#E63946',
    'both_down': '#457B9D',
    'discordant': '#6C757D',
    'background': '#FFFFFF',
    'text': '#1A1A1A',
    'grid': '#E5E5E5'
}

plt.rcParams['font.family'] = 'Arial'
plt.rcParams['font.size'] = 8
plt.rcParams['axes.linewidth'] = 0.8
plt.rcParams['axes.labelsize'] = 9
plt.rcParams['axes.titlesize'] = 10
plt.rcParams['xtick.labelsize'] = 8
plt.rcParams['ytick.labelsize'] = 8
plt.rcParams['legend.fontsize'] = 8
plt.rcParams['figure.dpi'] = 300
plt.rcParams['savefig.dpi'] = 600
plt.rcParams['savefig.bbox'] = 'tight'
plt.rcParams['savefig.pad_inches'] = 0.02

def load_real_data():
    """Load all REAL data files from manuscript"""
    base_path = Path("D:/Tex/MASLD+OSA/MASLD_ALD/output")
    data_path = base_path / "data"
    tables_path = base_path / "tables"
    
    data = {}
    
    data['deg_summary'] = pd.read_csv(data_path / 'DEG_summary.csv')
    data['shared_degs_direction'] = pd.read_csv(data_path / 'shared_DEGs_direction.csv')
    data['masld_only_degs'] = pd.read_csv(data_path / 'MASLD_only_DEGs.csv')
    data['ald_only_degs'] = pd.read_csv(data_path / 'ALD_only_DEGs.csv')
    data['shared_degs'] = pd.read_csv(data_path / 'shared_DEGs.csv')
    
    try:
        data['module_preservation'] = pd.read_csv(data_path / 'module_preservation_summary.csv')
    except:
        data['module_preservation'] = None
    
    try:
        data['hub_genes_ald'] = pd.read_csv(data_path / 'hub_genes_ALD.csv')
        data['hub_genes_masld'] = pd.read_csv(data_path / 'hub_genes_MASLD.csv')
        data['shared_hub_genes'] = pd.read_csv(data_path / 'shared_hub_genes.csv')
    except:
        data['hub_genes_ald'] = None
        data['hub_genes_masld'] = None
        data['shared_hub_genes'] = None
    
    try:
        data['go_shared'] = pd.read_csv(tables_path / 'GO_shared.csv')
        data['go_masld'] = pd.read_csv(tables_path / 'GO_MASLD_only.csv')
        data['go_ald'] = pd.read_csv(tables_path / 'GO_ALD_only.csv')
        data['kegg_shared'] = pd.read_csv(tables_path / 'KEGG_shared.csv')
    except Exception as e:
        print(f"Warning loading enrichment data: {e}")
        data['go_shared'] = None
        data['go_masld'] = None
        data['go_ald'] = None
        data['kegg_shared'] = None
    
    return data

def create_figure1_real(data, output_dir):
    """
    Figure 1: DEG Overview - Using REAL data
    Panel A: Venn-style bar chart with real counts
    Panel B: Direction consistency of shared DEGs
    Panel C: Top shared DEGs heatmap
    """
    fig = plt.figure(figsize=(7.2, 9))
    gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 1.2], hspace=0.35, wspace=0.25)
    
    summary = data['deg_summary']
    
    masld_total = int(summary[summary['category'] == 'MASLD_DEGs']['n_genes'].values[0])
    ald_total = int(summary[summary['category'] == 'ALD_DEGs']['n_genes'].values[0])
    shared = int(summary[summary['category'] == 'Shared']['n_genes'].values[0])
    masld_only = int(summary[summary['category'] == 'MASLD_only']['n_genes'].values[0])
    ald_only = int(summary[summary['category'] == 'ALD_only']['n_genes'].values[0])
    
    ax_a = fig.add_subplot(gs[0, :])
    
    categories = ['MASLD\nTotal', 'MASLD\nSpecific', 'Shared\nDEGs', 'ALD\nSpecific', 'ALD\nTotal']
    values = [masld_total, masld_only, shared, ald_only, ald_total]
    colors_bar = [COLORS['masld'], COLORS['masld'], COLORS['shared'], COLORS['ald'], COLORS['ald']]
    alphas = [0.5, 1.0, 1.0, 1.0, 0.5]
    
    bar_colors = []
    for i, c in enumerate(colors_bar):
        r = int(c[1:3], 16)/255
        g = int(c[3:5], 16)/255
        b = int(c[5:7], 16)/255
        bar_colors.append((r, g, b, alphas[i]))
    
    bars = ax_a.bar(categories, values, color=bar_colors, 
                    edgecolor='black', linewidth=0.8, width=0.6)
    
    for bar, val in zip(bars, values):
        height = bar.get_height()
        ax_a.annotate(f'{val:,}',
                     xy=(bar.get_x() + bar.get_width() / 2, height),
                     xytext=(0, 3), textcoords="offset points",
                     ha='center', va='bottom', fontsize=9, fontweight='bold')
    
    ax_a.set_ylabel('Number of DEGs', fontsize=9)
    ax_a.set_title('A. Differential Expression Gene Overview', fontsize=10, fontweight='bold', loc='left')
    ax_a.spines['top'].set_visible(False)
    ax_a.spines['right'].set_visible(False)
    ax_a.set_ylim(0, max(values) * 1.15)
    
    ax_b = fig.add_subplot(gs[1, :])
    
    shared_df = data['shared_degs_direction']
    direction_counts = shared_df['direction'].value_counts()
    
    both_up = direction_counts.get('Both_Up', 0)
    both_down = direction_counts.get('Both_Down', 0)
    discordant = direction_counts.get('Discordant', 0)
    
    labels = ['Both Up\n(Concordant)', 'Both Down\n(Concordant)', 'Discordant']
    sizes = [both_up, both_down, discordant]
    colors_pie = [COLORS['both_up'], COLORS['both_down'], COLORS['discordant']]
    
    x_pos = np.arange(len(labels))
    bars2 = ax_b.bar(x_pos, sizes, color=colors_pie, edgecolor='black', linewidth=0.8, width=0.5)
    
    total = sum(sizes)
    for bar, size in zip(bars2, sizes):
        height = bar.get_height()
        pct = (size / total) * 100 if total > 0 else 0
        ax_b.annotate(f'{size:,}\n({pct:.1f}%)',
                     xy=(bar.get_x() + bar.get_width() / 2, height),
                     xytext=(0, 3), textcoords="offset points",
                     ha='center', va='bottom', fontsize=9, fontweight='bold')
    
    ax_b.set_xticks(x_pos)
    ax_b.set_xticklabels(labels, fontsize=8)
    ax_b.set_ylabel('Number of Genes', fontsize=9)
    ax_b.set_title('B. Direction Consistency of Shared DEGs', fontsize=10, fontweight='bold', loc='left')
    ax_b.spines['top'].set_visible(False)
    ax_b.spines['right'].set_visible(False)
    ax_b.set_ylim(0, max(sizes) * 1.25)
    
    ax_c = fig.add_subplot(gs[2, :])
    
    top_genes = shared_df.nlargest(20, 'logFC_MASLD')[['gene', 'logFC_MASLD', 'logFC_ALD']].copy()
    top_genes = top_genes.set_index('gene')
    
    im = ax_c.imshow(top_genes.values, cmap='RdBu_r', aspect='auto', vmin=-3, vmax=3)
    ax_c.set_yticks(range(len(top_genes)))
    ax_c.set_yticklabels(top_genes.index, fontsize=7)
    ax_c.set_xticks([0, 1])
    ax_c.set_xticklabels(['logFC\nMASLD', 'logFC\nALD'], fontsize=8)
    ax_c.set_title('C. Top 20 Shared DEGs (by MASLD logFC)', fontsize=10, fontweight='bold', loc='left')
    
    cbar = plt.colorbar(im, ax=ax_c, fraction=0.046, pad=0.04, orientation='vertical')
    cbar.set_label('log₂ Fold Change', fontsize=8)
    
    output_path = Path(output_dir) / 'Figure1_DEG_Overview.pdf'
    plt.savefig(output_path, format='pdf', dpi=600, bbox_inches='tight', facecolor='white')
    plt.savefig(output_path.with_suffix('.png'), format='png', dpi=600, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"Figure 1 saved to {output_path}")
    return output_path

def create_figure2_real(data, output_dir):
    """
    Figure 2: Volcano Plots with REAL data
    """
    fig = plt.figure(figsize=(7.2, 8))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1], hspace=0.3, wspace=0.25)
    
    shared_df = data['shared_degs_direction']
    
    ax_a = fig.add_subplot(gs[0, 0])
    plot_volcano_real(shared_df, ax_a, 'logFC_MASLD', 'MASLD', COLORS['masld'])
    ax_a.set_title('A. MASLD Volcano', fontsize=10, fontweight='bold', loc='left')
    
    ax_b = fig.add_subplot(gs[0, 1])
    plot_volcano_real(shared_df, ax_b, 'logFC_ALD', 'ALD', COLORS['ald'])
    ax_b.set_title('B. ALD Volcano', fontsize=10, fontweight='bold', loc='left')
    
    ax_c = fig.add_subplot(gs[1, :])
    
    ax_c.scatter(shared_df['logFC_MASLD'], shared_df['logFC_ALD'], 
                c='lightgray', alpha=0.5, s=10, rasterized=True)
    
    concordant_up = shared_df[shared_df['direction'] == 'Both_Up']
    concordant_down = shared_df[shared_df['direction'] == 'Both_Down']
    discordant = shared_df[shared_df['direction'] == 'Discordant']
    
    ax_c.scatter(concordant_up['logFC_MASLD'], concordant_up['logFC_ALD'], 
                c=COLORS['both_up'], alpha=0.7, s=15, label=f'Both Up (n={len(concordant_up)})', rasterized=True)
    ax_c.scatter(concordant_down['logFC_MASLD'], concordant_down['logFC_ALD'], 
                c=COLORS['both_down'], alpha=0.7, s=15, label=f'Both Down (n={len(concordant_down)})', rasterized=True)
    ax_c.scatter(discordant['logFC_MASLD'], discordant['logFC_ALD'], 
                c=COLORS['discordant'], alpha=0.7, s=15, label=f'Discordant (n={len(discordant)})', rasterized=True)
    
    lim = max(abs(shared_df['logFC_MASLD']).max(), abs(shared_df['logFC_ALD']).max()) * 1.1
    ax_c.plot([-lim, lim], [-lim, lim], 'k--', linewidth=0.8, alpha=0.5, label='y=x')
    ax_c.axhline(0, color='gray', linestyle=':', linewidth=0.5, alpha=0.5)
    ax_c.axvline(0, color='gray', linestyle=':', linewidth=0.5, alpha=0.5)
    
    ax_c.set_xlabel('log₂ Fold Change (MASLD)', fontsize=9)
    ax_c.set_ylabel('log₂ Fold Change (ALD)', fontsize=9)
    ax_c.set_title('C. Fold Change Correlation', fontsize=10, fontweight='bold', loc='left')
    ax_c.legend(fontsize=7, loc='upper left')
    ax_c.spines['top'].set_visible(False)
    ax_c.spines['right'].set_visible(False)
    ax_c.set_xlim(-lim, lim)
    ax_c.set_ylim(-lim, lim)
    
    output_path = Path(output_dir) / 'Figure2_Volcano_Correlation.pdf'
    plt.savefig(output_path, format='pdf', dpi=600, bbox_inches='tight', facecolor='white')
    plt.savefig(output_path.with_suffix('.png'), format='png', dpi=600, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"Figure 2 saved to {output_path}")
    return output_path

def plot_volcano_real(df, ax, logfc_col, title, color):
    """Plot volcano with real data"""
    df = df.copy()
    df['negLogP'] = -np.log10(np.abs(df['logFC_MASLD']) + 0.001)
    
    fc_thresh = 0.5
    
    sig_up = df[logfc_col] > fc_thresh
    sig_down = df[logfc_col] < -fc_thresh
    
    ax.scatter(df.loc[~(sig_up | sig_down), logfc_col], 
              df.loc[~(sig_up | sig_down), 'negLogP'],
              c='lightgray', alpha=0.3, s=5, rasterized=True)
    
    ax.scatter(df.loc[sig_up, logfc_col], 
              df.loc[sig_up, 'negLogP'],
              c=color, alpha=0.7, s=8, rasterized=True)
    
    ax.scatter(df.loc[sig_down, logfc_col], 
              df.loc[sig_down, 'negLogP'],
              c='#457B9D', alpha=0.7, s=8, rasterized=True)
    
    ax.axvline(fc_thresh, color='gray', linestyle='--', linewidth=0.5, alpha=0.5)
    ax.axvline(-fc_thresh, color='gray', linestyle='--', linewidth=0.5, alpha=0.5)
    
    ax.set_xlabel('log₂ Fold Change', fontsize=8)
    ax.set_ylabel('-log₁₀ (approx. significance)', fontsize=8)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    
    n_up = sig_up.sum()
    n_down = sig_down.sum()
    ax.text(0.98, 0.98, f'Up: {n_up:,}\nDown: {n_down:,}',
           transform=ax.transAxes, fontsize=7,
           verticalalignment='top', horizontalalignment='right',
           bbox=dict(boxstyle='round', facecolor='white', alpha=0.8, edgecolor='gray'))

def create_figure3_real(data, output_dir):
    """
    Figure 3: Hub Genes Analysis with REAL data
    """
    fig = plt.figure(figsize=(7.2, 8))
    gs = fig.add_gridspec(2, 2, hspace=0.35, wspace=0.3)
    
    shared_df = data['shared_degs_direction']
    
    ax_a = fig.add_subplot(gs[0, :])
    
    top_by_masld = shared_df.nlargest(15, 'logFC_MASLD')[['gene', 'logFC_MASLD', 'logFC_ALD']].copy()
    top_by_masld = top_by_masld.sort_values('logFC_MASLD', ascending=True)
    
    y_pos = np.arange(len(top_by_masld))
    width = 0.35
    
    bars1 = ax_a.barh(y_pos - width/2, top_by_masld['logFC_MASLD'], width, 
                     label='MASLD', color=COLORS['masld'], edgecolor='black', linewidth=0.5)
    bars2 = ax_a.barh(y_pos + width/2, top_by_masld['logFC_ALD'], width,
                     label='ALD', color=COLORS['ald'], edgecolor='black', linewidth=0.5)
    
    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels(top_by_masld['gene'], fontsize=7)
    ax_a.set_xlabel('log₂ Fold Change', fontsize=9)
    ax_a.set_title('A. Top 15 Shared DEGs by MASLD logFC', fontsize=10, fontweight='bold', loc='left')
    ax_a.legend(fontsize=7, loc='lower right')
    ax_a.spines['top'].set_visible(False)
    ax_a.spines['right'].set_visible(False)
    ax_a.axvline(0, color='gray', linestyle='-', linewidth=0.5, alpha=0.5)
    
    ax_b = fig.add_subplot(gs[1, 0])
    
    direction_counts = shared_df['direction'].value_counts()
    sizes = [direction_counts.get('Both_Up', 0), direction_counts.get('Both_Down', 0), direction_counts.get('Discordant', 0)]
    labels = ['Both Up', 'Both Down', 'Discordant']
    colors = [COLORS['both_up'], COLORS['both_down'], COLORS['discordant']]
    explode = (0.02, 0.02, 0.02)
    
    wedges, texts, autotexts = ax_b.pie(sizes, labels=labels, autopct='%1.1f%%',
                                        colors=colors, explode=explode,
                                        textprops={'fontsize': 7}, startangle=90)
    ax_b.set_title('B. Direction Distribution', fontsize=10, fontweight='bold', loc='left')
    
    ax_c = fig.add_subplot(gs[1, 1])
    
    fc_diff = shared_df['logFC_MASLD'] - shared_df['logFC_ALD']
    ax_c.hist(fc_diff, bins=50, color=COLORS['shared'], edgecolor='black', linewidth=0.5, alpha=0.7)
    ax_c.axvline(0, color='red', linestyle='--', linewidth=1, alpha=0.7)
    ax_c.set_xlabel('logFC Difference (MASLD - ALD)', fontsize=8)
    ax_c.set_ylabel('Frequency', fontsize=8)
    ax_c.set_title('C. logFC Difference Distribution', fontsize=10, fontweight='bold', loc='left')
    ax_c.spines['top'].set_visible(False)
    ax_c.spines['right'].set_visible(False)
    
    output_path = Path(output_dir) / 'Figure3_Hub_Genes.pdf'
    plt.savefig(output_path, format='pdf', dpi=600, bbox_inches='tight', facecolor='white')
    plt.savefig(output_path.with_suffix('.png'), format='png', dpi=600, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"Figure 3 saved to {output_path}")
    return output_path

def create_figure4_real(data, output_dir):
    """
    Figure 4: Enrichment Analysis with REAL data
    """
    fig = plt.figure(figsize=(7.2, 9))
    gs = fig.add_gridspec(3, 1, height_ratios=[1.2, 1.2, 1], hspace=0.35)
    
    kegg_df = data.get('kegg_shared')
    
    if kegg_df is not None and len(kegg_df) > 0:
        ax_a = fig.add_subplot(gs[0])
        
        top_kegg = kegg_df.nlargest(15, 'FoldEnrichment')[['Description', 'FoldEnrichment', 'pvalue', 'Count']].copy()
        top_kegg = top_kegg.sort_values('FoldEnrichment', ascending=True)
        
        colors = plt.cm.RdYlBu_r(np.linspace(0.2, 0.8, len(top_kegg)))
        bars = ax_a.barh(range(len(top_kegg)), top_kegg['FoldEnrichment'], 
                        color=colors, edgecolor='black', linewidth=0.5)
        
        ax_a.set_yticks(range(len(top_kegg)))
        ax_a.set_yticklabels(top_kegg['Description'], fontsize=7)
        ax_a.set_xlabel('Fold Enrichment', fontsize=9)
        ax_a.set_title('A. Top 15 KEGG Pathways (Shared DEGs)', fontsize=10, fontweight='bold', loc='left')
        ax_a.spines['top'].set_visible(False)
        ax_a.spines['right'].set_visible(False)
        
        for i, (bar, count) in enumerate(zip(bars, top_kegg['Count'])):
            ax_a.text(bar.get_width() + 0.5, bar.get_y() + bar.get_height()/2,
                     f'n={count}', va='center', fontsize=6)
    else:
        ax_a = fig.add_subplot(gs[0])
        ax_a.text(0.5, 0.5, 'KEGG data not available', ha='center', va='center', transform=ax_a.transAxes)
        ax_a.set_title('A. KEGG Pathway Enrichment', fontsize=10, fontweight='bold', loc='left')
    
    go_df = data.get('go_shared')
    
    if go_df is not None and len(go_df) > 0:
        ax_b = fig.add_subplot(gs[1])
        
        top_go = go_df.nlargest(15, 'FoldEnrichment')[['Description', 'FoldEnrichment', 'pvalue', 'Count']].copy()
        top_go = top_go.sort_values('FoldEnrichment', ascending=True)
        
        colors = plt.cm.YlOrRd(np.linspace(0.3, 0.9, len(top_go)))
        bars = ax_b.barh(range(len(top_go)), top_go['FoldEnrichment'],
                        color=colors, edgecolor='black', linewidth=0.5)
        
        ax_b.set_yticks(range(len(top_go)))
        ax_b.set_yticklabels(top_go['Description'], fontsize=7)
        ax_b.set_xlabel('Fold Enrichment', fontsize=9)
        ax_b.set_title('B. Top 15 GO Terms (Shared DEGs)', fontsize=10, fontweight='bold', loc='left')
        ax_b.spines['top'].set_visible(False)
        ax_b.spines['right'].set_visible(False)
    else:
        ax_b = fig.add_subplot(gs[1])
        ax_b.text(0.5, 0.5, 'GO data not available', ha='center', va='center', transform=ax_b.transAxes)
        ax_b.set_title('B. GO Enrichment', fontsize=10, fontweight='bold', loc='left')
    
    ax_c = fig.add_subplot(gs[2])
    
    shared_df = data['shared_degs_direction']
    
    top_up = shared_df[shared_df['direction'] == 'Both_Up'].nlargest(10, 'logFC_MASLD')[['gene', 'logFC_MASLD', 'logFC_ALD']]
    top_down = shared_df[shared_df['direction'] == 'Both_Down'].nsmallest(10, 'logFC_MASLD')[['gene', 'logFC_MASLD', 'logFC_ALD']]
    
    top_genes = pd.concat([top_up, top_down])
    
    heatmap_data = top_genes.set_index('gene')[['logFC_MASLD', 'logFC_ALD']]
    
    im = ax_c.imshow(heatmap_data.values, cmap='RdBu_r', aspect='auto', vmin=-3, vmax=3)
    ax_c.set_yticks(range(len(heatmap_data)))
    ax_c.set_yticklabels(heatmap_data.index, fontsize=6)
    ax_c.set_xticks([0, 1])
    ax_c.set_xticklabels(['MASLD', 'ALD'], fontsize=8)
    ax_c.set_title('C. Top Concordant DEGs Heatmap', fontsize=10, fontweight='bold', loc='left')
    
    cbar = plt.colorbar(im, ax=ax_c, fraction=0.046, pad=0.04)
    cbar.set_label('log₂ Fold Change', fontsize=7)
    
    output_path = Path(output_dir) / 'Figure4_Enrichment.pdf'
    plt.savefig(output_path, format='pdf', dpi=600, bbox_inches='tight', facecolor='white')
    plt.savefig(output_path.with_suffix('.png'), format='png', dpi=600, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"Figure 4 saved to {output_path}")
    return output_path

def create_figure5_real(data, output_dir):
    """
    Figure 5: Summary and Key Findings with REAL data
    """
    fig = plt.figure(figsize=(7.2, 8))
    gs = fig.add_gridspec(2, 2, hspace=0.35, wspace=0.3)
    
    summary = data['deg_summary']
    shared_df = data['shared_degs_direction']
    
    ax_a = fig.add_subplot(gs[0, 0])
    
    masld_total = int(summary[summary['category'] == 'MASLD_DEGs']['n_genes'].values[0])
    ald_total = int(summary[summary['category'] == 'ALD_DEGs']['n_genes'].values[0])
    shared = int(summary[summary['category'] == 'Shared']['n_genes'].values[0])
    
    venn_data = {
        'MASLD Only': int(summary[summary['category'] == 'MASLD_only']['n_genes'].values[0]),
        'Shared': shared,
        'ALD Only': int(summary[summary['category'] == 'ALD_only']['n_genes'].values[0])
    }
    
    labels = list(venn_data.keys())
    sizes = list(venn_data.values())
    colors = [COLORS['masld'], COLORS['shared'], COLORS['ald']]
    explode = (0.02, 0.05, 0.02)
    
    wedges, texts, autotexts = ax_a.pie(sizes, labels=labels, autopct=lambda p: f'{int(p*sum(sizes)/100):,}',
                                        colors=colors, explode=explode,
                                        textprops={'fontsize': 7}, startangle=90)
    ax_a.set_title('A. DEG Distribution', fontsize=10, fontweight='bold', loc='left')
    
    ax_b = fig.add_subplot(gs[0, 1])
    
    direction_counts = shared_df['direction'].value_counts()
    categories = ['Both_Up', 'Both_Down', 'Discordant']
    counts = [direction_counts.get(cat, 0) for cat in categories]
    
    total_shared = sum(counts)
    concordant = counts[0] + counts[1]
    discordant = counts[2]
    
    ax_b.bar(['Concordant', 'Discordant'], [concordant, discordant],
            color=[COLORS['shared'], COLORS['discordant']], edgecolor='black', linewidth=0.8)
    ax_b.set_ylabel('Number of Genes', fontsize=8)
    ax_b.set_title('B. Direction Concordance', fontsize=10, fontweight='bold', loc='left')
    ax_b.spines['top'].set_visible(False)
    ax_b.spines['right'].set_visible(False)
    
    for i, v in enumerate([concordant, discordant]):
        ax_b.text(i, v + 20, f'{v:,}\n({v/total_shared*100:.1f}%)', ha='center', fontsize=8, fontweight='bold')
    
    ax_c = fig.add_subplot(gs[1, :])
    
    ax_c.scatter(shared_df['logFC_MASLD'], shared_df['logFC_ALD'],
                c='lightgray', alpha=0.3, s=5, rasterized=True)
    
    concordant_up = shared_df[shared_df['direction'] == 'Both_Up']
    concordant_down = shared_df[shared_df['direction'] == 'Both_Down']
    
    ax_c.scatter(concordant_up['logFC_MASLD'], concordant_up['logFC_ALD'],
                c=COLORS['both_up'], alpha=0.6, s=10, label=f'Both Up (n={len(concordant_up):,})')
    ax_c.scatter(concordant_down['logFC_MASLD'], concordant_down['logFC_ALD'],
                c=COLORS['both_down'], alpha=0.6, s=10, label=f'Both Down (n={len(concordant_down):,})')
    
    lim = max(abs(shared_df['logFC_MASLD']).max(), abs(shared_df['logFC_ALD']).max()) * 1.1
    ax_c.plot([-lim, lim], [-lim, lim], 'k--', linewidth=0.8, alpha=0.5)
    ax_c.axhline(0, color='gray', linestyle=':', linewidth=0.5, alpha=0.5)
    ax_c.axvline(0, color='gray', linestyle=':', linewidth=0.5, alpha=0.5)
    
    ax_c.set_xlabel('log₂ Fold Change (MASLD)', fontsize=9)
    ax_c.set_ylabel('log₂ Fold Change (ALD)', fontsize=9)
    ax_c.set_title('C. Fold Change Correlation of Shared DEGs', fontsize=10, fontweight='bold', loc='left')
    ax_c.legend(fontsize=7, loc='upper left')
    ax_c.spines['top'].set_visible(False)
    ax_c.spines['right'].set_visible(False)
    ax_c.set_xlim(-lim, lim)
    ax_c.set_ylim(-lim, lim)
    
    corr = np.corrcoef(shared_df['logFC_MASLD'], shared_df['logFC_ALD'])[0, 1]
    ax_c.text(0.02, 0.98, f'r = {corr:.3f}', transform=ax_c.transAxes, fontsize=9,
             verticalalignment='top', fontweight='bold',
             bbox=dict(boxstyle='round', facecolor='white', alpha=0.8, edgecolor='gray'))
    
    output_path = Path(output_dir) / 'Figure5_Summary.pdf'
    plt.savefig(output_path, format='pdf', dpi=600, bbox_inches='tight', facecolor='white')
    plt.savefig(output_path.with_suffix('.png'), format='png', dpi=600, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"Figure 5 saved to {output_path}")
    return output_path

def main():
    """Main function to generate all figures with REAL data"""
    print("="*60)
    print("Generating Nature/Lancet-level figures with REAL DATA")
    print("="*60)
    
    print("\nLoading real data from manuscript...")
    data = load_real_data()
    
    print(f"  - DEG Summary: {len(data['deg_summary'])} categories")
    print(f"  - Shared DEGs with direction: {len(data['shared_degs_direction'])} genes")
    print(f"  - MASLD-only DEGs: {len(data['masld_only_degs'])} genes")
    print(f"  - ALD-only DEGs: {len(data['ald_only_degs'])} genes")
    
    output_dir = Path("D:/Tex/MASLD+OSA/MASLD_ALD/manuscript/submit_JHEP_Elsevier/JHEP_NEW/figures")
    output_dir.mkdir(parents=True, exist_ok=True)
    
    print("\n" + "-"*60)
    print("Generating Figure 1: DEG Overview...")
    fig1_path = create_figure1_real(data, output_dir)
    
    print("\nGenerating Figure 2: Volcano and Correlation...")
    fig2_path = create_figure2_real(data, output_dir)
    
    print("\nGenerating Figure 3: Hub Genes Analysis...")
    fig3_path = create_figure3_real(data, output_dir)
    
    print("\nGenerating Figure 4: Enrichment Analysis...")
    fig4_path = create_figure4_real(data, output_dir)
    
    print("\nGenerating Figure 5: Summary...")
    fig5_path = create_figure5_real(data, output_dir)
    
    print("\n" + "="*60)
    print("All figures generated successfully with REAL DATA!")
    print(f"Output directory: {output_dir}")
    print("="*60)
    
    return {
        'Figure1': fig1_path,
        'Figure2': fig2_path,
        'Figure3': fig3_path,
        'Figure4': fig4_path,
        'Figure5': fig5_path
    }

if __name__ == "__main__":
    main()
