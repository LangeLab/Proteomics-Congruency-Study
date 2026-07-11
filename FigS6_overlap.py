import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import os
import glob
import pandas as pd

# Run ncORFs_dataprocessing before
# To change before running
can_reports="/path/to/canonical/reports/" # Folder with all ProteinQuant reports for canonical analysis 
nc_reports="/path/to/non-canonical/reports/" # Folder with all ProteinQuant reports for non-canonical analysis 
CAPS_csv="/path/to/CAPS_csv.csv" # File with CAPS genes (CAPs_V2.csv)
out_path="/output/figures/" # Output path

def overlap_plot(df_1, df_2, output):

    CELL_LINES = ['IMR32','SKNAS','MED8A','D341','MNNG','C1R','M07E']
    SITES = ['BC', 'QC', 'SK', 'SJ']

    SITE_COLORS = {
        "BC": "#009E73",
        "QC": "#0072B2",
        "SK": "#E69F00",  
        "SJ": "#CC79A7",  
    }


    common_data, only1_data, only2_data = [], [], []
    x_labels = []

    for cl in CELL_LINES:
        for site in SITES:
            s1 = set(df_1.get(site, {}).get(cl, []))
            s2 = set(df_2.get(site, {}).get(cl, []))
            common_data.append(len(s1 & s2))
            only1_data.append(len(s1 - s2))
            only2_data.append(len(s2 - s1))
            x_labels.append(f"{cl}\n{site}")

    common_data = np.array(common_data)
    only1_data  = np.array(only1_data)
    only2_data  = np.array(only2_data)


    n = len(x_labels)
    x = np.arange(n)
    width = 0.65

    fig, ax = plt.subplots(figsize=(18, 6))

    for i, site in enumerate(SITES):
        idx = [j for j in range(n) if x_labels[j].endswith(f"\n{site}")]

        ax.bar(x[idx], common_data[idx], width, label=None,
            color=SITE_COLORS[site], alpha=1.0, edgecolor='white')
        ax.bar(x[idx], only1_data[idx],  width, bottom=common_data[idx], label=None,
            color=SITE_COLORS[site], alpha=0.7, edgecolor='white')
        ax.bar(x[idx], only2_data[idx],  width,
            bottom=common_data[idx] + only1_data[idx], label=None,
            color=SITE_COLORS[site], alpha=0.4, edgecolor='white')


    for i in range(1, len(CELL_LINES)):
        ax.axvline(i * len(SITES) - 0.5, color='gray', linewidth=0.8, linestyle='--', alpha=0.4)


    for i, cl in enumerate(CELL_LINES):
        center = i * len(SITES) + (len(SITES) - 1) / 2
        ax.text(center, ax.get_ylim()[1] * 1.01, cl,
                ha='center', va='bottom', fontsize=10, fontweight='bold')

    # %
    for i in range(n):
        total = common_data[i] + only1_data[i] + only2_data[i]
        if common_data[i] > 0 and total > 0:
            pct = common_data[i] / total * 100
            ax.text(x[i], common_data[i] / 2, f'{pct:.1f}%',
                    ha='center', va='center', fontsize=7, color='white', fontweight='bold')

    ax.set_xticks(x)
    ax.set_xticklabels([lbl.split('\n')[1] for lbl in x_labels], fontsize=8)
    ax.set_ylabel('Identification', fontsize=11)
    ax.spines[['top', 'right']].set_visible(False)

    # legend
    color_patches = [
        mpatches.Patch(color='black', alpha=1.0, label='Common between analysis'),
        mpatches.Patch(color='grey', alpha=1.0, label='Only in original analysis'),
        mpatches.Patch(color='grey', alpha=0.2, label='Only in nc analysis'),
    ]

    leg1 = ax.legend(handles=color_patches, loc='upper left', frameon=False, fontsize=9)
    ax.add_artist(leg1)

    plt.tight_layout()
    plt.savefig(output, dpi=150, bbox_inches='tight', facecolor='white')


def get_analysis_dets(reports_path):
    analysis = {}

    for fpath in glob.glob(os.path.join(reports_path, "*.tsv")):
        fname    = os.path.basename(fpath)
        parts    = fname.split("_")
        celltype = parts[1]
        site     = parts[0].upper()

        if celltype == 'A673':
            continue

        convert = {'JY':'JV', 'MEB-MED-8A':'MED8A', 'SK-N-AS':'SKNAS'}
        if celltype in convert:
            celltype = convert[celltype]

        try:
            dat = pd.read_csv(fpath, sep="\t")
        except Exception as e:
            print(f"Could not read {fname}: {e}")
            continue

        genes = [g for g in ';'.join(dat['PG.Genes'].dropna().astype(str)).split(';') if g.strip()]

        if site not in analysis:
            analysis[site] = {celltype: genes}
        else:
            analysis[site][celltype] = genes
    
    return analysis

can_results = get_analysis_dets(can_reports)
nc_results = get_analysis_dets(nc_reports)

d = pd.read_csv(CAPS_csv)
CAPS = list(d['pediatric cancer associated genes'])

cap_can = {}
for s in can_results:
    cap_can[s] = {}
    for cl, genes in can_results[s].items():
        cap_can[s][cl] = [gene for gene in genes if gene in CAPS]

cap_nc = {}
for s in nc_results:
    cap_nc[s] = {}
    for cl, genes in nc_results[s].items():
        cap_nc[s][cl] = [gene for gene in genes if gene in CAPS]

overlap_plot(can_results, nc_results, f'{out_path}Total_overlap.svg')
overlap_plot(cap_can, cap_nc, f'{out_path}CAPs_overlap.svg')