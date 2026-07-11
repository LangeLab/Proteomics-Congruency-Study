import seaborn as sns
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde
import numpy as np
import pandas as pd

# Run ncORFs_dataprocessing before
# To change before running
all_nc_pep = '/output/from/ncORF_dataprocessing.py' # all_nc_pep.tsv
canon_df = '/output/from/ncORF_dataprocessing.py' # can_det.tsv
tier_csv = 'tsv/from/Table1' # This is a manually curated table.
output = '/output/figures/' # Output path

def boxplot(all_nc_pep, output): # Panel A
    n_replicates = all_nc_pep["R.Replicate"].nunique()

    completeness = (all_nc_pep.groupby(["PEP.StrippedSequence", "Cell Line", "Site"])["R.Replicate"]
                            .nunique()
                            .reset_index()
                            .rename(columns={"R.Replicate": "n_rep_detected"}))

    complete_peptides = completeness[completeness["n_rep_detected"] == n_replicates]

    df_complete = all_nc_pep.merge(
        complete_peptides[["PEP.StrippedSequence", "Cell Line", "Site"]],
        on=["PEP.StrippedSequence", "Cell Line", "Site"],
        how="inner"
    )

    SITE_COLORS = {
        "BC": "#009E73",
        "QC": "#0072B2",
        "SK": "#E69F00",
        "SJ": "#CC79A7",
    }

    df_complete['EG.GlobalCV'] = df_complete['EG.GlobalCV'].astype(str).str.replace(',', '.').astype(float)

    cv_per_seq = (
        df_complete.groupby(['Site', 'PEP.StrippedSequence'])['EG.GlobalCV']
        .mean()
        .reset_index()
    )

    fig, ax = plt.subplots(figsize=(3, 5))

    sns.boxplot(
        data=cv_per_seq,
        x='Site',
        y='EG.GlobalCV',
        palette=SITE_COLORS,
        width=0.4,     
        showfliers=False,
        boxprops=dict(alpha=0.5),
        whiskerprops=dict(alpha=0.5),
        capprops=dict(alpha=0.5),
        medianprops=dict(alpha=1, color='black'), 
        ax=ax
    )

    sns.swarmplot(
        data=cv_per_seq,
        x='Site',
        y='EG.GlobalCV',
        palette=SITE_COLORS, 
        size=2.5,
        alpha=1,
        edgecolor='black',
        linewidth=0.4,
        ax=ax
    )

    ax.set_xlabel("Site", fontsize=11)
    ax.set_ylabel("EG.GlobalCV", fontsize=11)
    ax.spines[["top", "right"]].set_visible(False)

    plt.tight_layout()
    plt.savefig(output, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close()

def histogram(df, output): # Panel B

    for site in ['BC','QC','SK','SJ']:
        df_s = df[df['site'] == site]

        if len(df_s) == 0:
            print(df_s, site)

        def robust_scale(x):
            med = np.median(x)
            iqr = np.percentile(x, 75) - np.percentile(x, 25)
            if iqr == 0:
                iqr = 1
            return (x - med) / iqr

        def scale_group(df_in):
            df_in = df_in.copy()
            df_in["scaled"] = robust_scale(df_in["log10_int"].values)
            return df_in

        df_f = df_s.groupby(["site", "celltype"], group_keys=False).apply(scale_group)

        if len(df_f) == 0:
            print(df_f, site)

        fig, ax = plt.subplots(figsize=(7, 5))
        palette = {"canonical": "#1f77b4", "non canonicals": "#d62728", "tier filter": "#00b20c"}

        x_min = df_f["scaled"].min()
        x_max = df_f["scaled"].max()
        x_grid = np.linspace(x_min, x_max, 500)

        for kind, color in palette.items():
            nc_site = df_f[df_f["kind"] == kind]["scaled"].dropna().values
            if len(nc_site) == 0:
                continue
            kde = gaussian_kde(nc_site, bw_method=0.3)
            ax.plot(x_grid, kde(x_grid), color=color, label=kind, linewidth=2)
            ax.fill_between(x_grid, kde(x_grid), alpha=0.25, color=color)

        ax.set_xlabel("log10 PEP.Quantity", fontsize=11)
        ax.set_ylabel("Density", fontsize=11)
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(title="kind")

        plt.tight_layout()
        plt.savefig(output, dpi=150, bbox_inches="tight", facecolor="white")
        plt.close()


def stacked_bar(tiers_sites, output): # Panel C
    sites = list(tiers_sites.keys())
    tiers = ['1', '2', '3']

    counts = {tier: [len(tiers_sites[site].get(tier, [])) for site in sites] for tier in tiers}

    fig, ax = plt.subplots(figsize=(7, 5))

    colors = {'1': '#4E79A7', '2': '#F28E2B', '3': '#59A14F'}
    bottom = np.zeros(len(sites))

    for tier in tiers:
        vals = np.array(counts[tier])
        bars = ax.bar(sites, vals, bottom=bottom, label=f"Tier {tier}", color=colors[tier])

        for bar, val, b in zip(bars, vals, bottom):
            if val > 0:
                ax.text(bar.get_x() + bar.get_width()/2, b + val/2, str(int(val)),
                        ha='center', va='center', fontsize=9, color='white', fontweight='bold')

        bottom += vals

    ax.set_ylabel("ncORF detected", fontsize=11)
    ax.set_xlabel("Site", fontsize=11)
    ax.set_title("ncORF identifications", fontsize=12)
    ax.legend(title="Tier", frameon=False)
    ax.spines[["top", "right"]].set_visible(False)

    plt.tight_layout()
    plt.savefig(output, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close()

def nc_pep_upgrade(all_nc_pep):
    all_nc_pep['PEP.Quantity'] = all_nc_pep['PEP.Quantity'].astype(str).str.replace(',', '.').astype(float)

    # max PEP.Quantity per (Site, Cell Line, Sequence, Replicate)
    rep_max = (
        all_nc_pep.groupby(['Site', 'Cell Line', 'PEP.StrippedSequence', 'R.Replicate'])['PEP.Quantity']
            .max()
            .reset_index()
    )

    # Completness
    rep_counts = (
        rep_max.groupby(['Site', 'Cell Line', 'PEP.StrippedSequence'])['R.Replicate']
            .nunique()
            .reset_index(name='n_reps')
    )

    valid_keys = rep_counts[rep_counts['n_reps'] == 3][['Site', 'Cell Line', 'PEP.StrippedSequence']]

    rep_max_valid = rep_max.merge(valid_keys, on=['Site', 'Cell Line', 'PEP.StrippedSequence'], how='inner')

    # Log10 of mean
    result = (
        rep_max_valid.groupby(['Site', 'Cell Line', 'PEP.StrippedSequence'])['PEP.Quantity']
                    .mean()
                    .reset_index()
    )
    result['log10_int'] = np.log10(result['PEP.Quantity'])


    type_map = all_nc_pep.drop_duplicates(subset=['PEP.StrippedSequence'])[['PEP.StrippedSequence', 'Type']]
    result = result.merge(type_map, on='PEP.StrippedSequence', how='left')

    # Rename columns
    final_df = result.rename(columns={
        'Site': 'site',
        'Cell Line': 'celltype',
        'Type': 'kind',
        'PEP.StrippedSequence': 'label'
    })[['site', 'celltype', 'log10_int', 'kind', 'label']]

    final_df['kind'] = final_df['kind'].str.lower()

    final_df = final_df.reset_index(drop=True)
    return final_df

def tiers_per_site(tiers_df):
    tiers_sites = {'BC':{"1":[],"2":[],"3":[]},
               'QC':{"1":[],"2":[],"3":[]},
               'SK':{"1":[],"2":[],"3":[]},
               'SJ':{"1":[],"2":[],"3":[]}}

    a = {}

    for i, line in tiers_df.iterrows():
        s= line['EXP'].split('_')[1]
        t = int(line['Tier'])
        p = line['Gene Name']
        n = f"{p}_{s}"

        if n in a:
            if a[n] > t:
                a[n] = t
        else:
            a[n] = t

    for n, t in a.items():
        t = str(t)
        p = n.split('_')[0]
        s = n.split('_')[1]
        tiers_sites[s][t] = list(set(tiers_sites[s][t] + [p]))
    
    return tiers_sites


nc_detections = nc_pep_upgrade(all_nc_pep)

# Get information from tiers
tiers_df = pd.read_csv(tier_csv, sep='\t')
tiers_sites = tiers_per_site(tiers_df)

pep_tier = [f"{line['detected peptide']}_{line['EXP']}" for i, line in tiers_df.iterrows() if int(line['Tier']) in [1,2]]
tier_df = nc_detections[(nc_detections['label'] + '_' + nc_detections['celltype'] + '_' + nc_detections['site']).isin(pep_tier)]
tier_df['kind'] = 'tier filter'

all_int = pd.concat([nc_detections, canon_df, tier_df], ignore_index=True)


boxplot(all_nc_pep, output)
histogram(all_int, output)
stacked_bar(tiers_sites, output)