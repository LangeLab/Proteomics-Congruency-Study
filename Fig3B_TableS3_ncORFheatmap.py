

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.patches import Patch
from Bio import SeqIO

# Run ncORFs_dataprocessing before
# To change before running
ncORF_db = "path/to/ref_cat.fa" # Database used for search (ref_cat.fa)
all_nc_pep = '/output/from/ncORF_dataprocessing.py' # all_nc_pep.tsv
tier_csv = 'tsv/from/Table1' # This is a manually curated table.
output = '/output/figures/' # Output path

def get_ncORF_seq(ncORF_db):
    nc_sequences = {}
    for record in SeqIO.parse(ncORF_db, "fasta"):
        if record.id.startswith('sp|') == False:
            nc_sequences[record.id]=str(record.seq)
    return nc_sequences

def get_prots(pep, nc_sequences):
    prots = []
    for nc_orf, seq in nc_sequences.items():
        if pep in seq:
            prots.append(nc_orf)
    return prots

def get_tier(orf, site, cl, tiers_df):
    lines = tiers_df[(tiers_df['Protein']==orf) & (tiers_df['EXP']==f"{cl}_{site}")]
    if len(lines) > 1:
        print('Problem', orf, site, cl, lines)
    if len(lines) == 0: # Not in 3 replicate (not in tier csv)
        return 3
    return min(list(lines['Tier']))

def get_prot_df(df, nc_sequences):

    all_prot_df = pd.DataFrame()

    for i, line in df.iterrows():
        for prot in get_prots(line['PEP.StrippedSequence'], nc_sequences):
            l = pd.DataFrame([line])
            l['Protein'] = prot

            all_prot_df = pd.concat([all_prot_df, l])
    return all_prot_df

nc_sequences=get_ncORF_seq(ncORF_db)
prot_df = get_prot_df(all_nc_pep, nc_sequences)
tiers_df = pd.read_csv(tier_csv, sep='\t')

prot_df['Tier'] = prot_df.apply(
    lambda row: get_tier(row['Protein'], row['Site'], row['Cell Line']), tiers_df,
    axis=1
)

prot_df = (
    prot_df.sort_values("Protein")
           .drop_duplicates(
               subset=['R.FileName', 'R.Replicate', 'PEP.StrippedSequence', 'PEP.Quantity',
                       'EG.Qvalue', 'EG.GlobalCV', 'Cell Line', 'Site'],
               keep='first'
           )
)

prot_df.to_csv(f'{output}TablseS3_ncORF_detections.tsv', sep='\t', index=False)

prot_df["ORF_type"] = prot_df["Protein"].apply(lambda x: x.split(':')[-1])

prot_df["detected"] = 1

n_replicates = prot_df["R.Replicate"].nunique()
cell_lines   = ['IMR32','SKNAS','MED8A','D341','MNNG','C1R','M07E']

pivot = (prot_df.groupby(["Protein", "Cell Line"])["detected"]
           .sum()
           .reset_index()
           .pivot(index="Protein", columns="Cell Line", values="detected")
           .reindex(columns=cell_lines)
           .fillna(0))

pivot = pivot.clip(upper=n_replicates)
pivot = pivot[pivot.max(axis=1) > 0]

tier_min_per_protein = prot_df.groupby("Protein")["Tier"].min().reindex(pivot.index)

n_lineages = pivot.sum(axis=1)
sort_df = pd.DataFrame({
    "Tier": tier_min_per_protein,
    "n_lineages": n_lineages
})
sort_order = sort_df.sort_values(by=["Tier", "n_lineages"], ascending=[True, False]).index

pivot = pivot.loc[sort_order]
pivot_plot = pivot.replace(0, np.nan)

site_per_peptide = (prot_df.groupby("Protein")["Site"]
                      .apply(lambda x: sorted(x.unique().tolist()))
                      .reindex(pivot_plot.index))

all_sites   = sorted(prot_df["Site"].unique().tolist())
site_colors = {
    "BC": "#009E73",
    "QC": "#0072B2",
    "SK": "#CC79A7",
    "SJ": "#E69F00",
}
type_per_peptide = (prot_df.groupby("Protein")["ORF_type"]
                      .apply(lambda x: sorted(x.unique().tolist()))
                      .reindex(pivot_plot.index))

all_types   = sorted(prot_df["ORF_type"].unique().tolist())
type_palette = ["#4E79A7", "#F28E2B", "#E15759", "#76B7B2",
                "#59A14F", "#EDC948", "#B07AA1", "#FF9DA7",
                "#9C755F", "#BAB0AC"]
type_colors = {t: type_palette[i % len(type_palette)] for i, t in enumerate(all_types)}

tier_per_peptide = tier_min_per_protein.reindex(pivot_plot.index)

tier_colors = {
    1: "#D4AF37",
    2: "#A8A8A8",
    3: "#CD7F32",
}
tier_labels = {1: "Or (Tier 1)", 2: "Argent (Tier 2)", 3: "Bronze (Tier 3)"}
tiers_present = sorted(tier_per_peptide.dropna().unique().astype(int).tolist())

cmap = mcolors.LinearSegmentedColormap.from_list(
    "detection",
    ["#FFFBE6", "#FDD882", "#F4873A", "#B22222", "#6B0000"],
    N=256
)
cmap.set_bad(color="white")
vmin, vmax = 1.0, float(n_replicates)

n_peptides = len(pivot_plot)
fig_height = max(8, n_peptides * 0.18)
n_cols     = len(cell_lines)

fig, (ax, ax_site, ax_type, ax_tier) = plt.subplots(
    1, 4,
    figsize=(max(6, n_cols * 1.2) + 3.5, fig_height),
    gridspec_kw={"width_ratios": [n_cols, 0.5, 0.5, 0.5], "wspace": 0.08}
)

im = ax.imshow(pivot_plot.values, aspect="auto", cmap=cmap,
               vmin=vmin, vmax=vmax, interpolation="nearest")

ax.set_xticks(range(n_cols))
ax.set_xticklabels(cell_lines, fontsize=9)
ax.set_yticks(range(n_peptides))
ax.set_yticklabels(pivot_plot.index, fontsize=6.5)
ax.xaxis.set_label_position("bottom")
ax.xaxis.tick_bottom()
ax.set_xlabel("Cell Lines", fontsize=10, labelpad=8)
ax.set_ylabel("Peptides", fontsize=10, labelpad=8)
ax.set_title("Average Replicate Detection across Cell Lines", fontsize=11, pad=12)

ax.set_xticks(np.arange(-0.5, n_cols, 1), minor=True)
ax.set_yticks(np.arange(-0.5, n_peptides, 1), minor=True)
ax.grid(which="minor", color="white", linewidth=0.8)
ax.tick_params(which="minor", length=0)
ax.spines[:].set_visible(False)

# Site sidebar 
ax_site.set_xlim(0, 1)
ax_site.set_ylim(n_peptides - 0.5, -0.5)
ax_site.set_aspect("auto")

for i, pep in enumerate(pivot_plot.index):
    sites_for_pep = site_per_peptide[pep]
    n_s = len(sites_for_pep)
    strip_w = 1.0 / n_s
    for k, site in enumerate(sites_for_pep):
        rect = plt.Rectangle((k * strip_w, i - 0.5), strip_w, 1.0, color=site_colors[site], linewidth=0)
        ax_site.add_patch(rect)

ax_site.set_xticks([0.5])
ax_site.set_xticklabels(["Site"], fontsize=8, rotation=90)
ax_site.set_yticks([])
ax_site.xaxis.tick_bottom()
ax_site.xaxis.set_label_position("bottom")
ax_site.spines[:].set_visible(False)

# ORF type sidebar
ax_type.set_xlim(0, 1)
ax_type.set_ylim(n_peptides - 0.5, -0.5)
ax_type.set_aspect("auto")

for i, pep in enumerate(pivot_plot.index):
    types_for_pep = type_per_peptide[pep]
    n_t = len(types_for_pep)
    strip_w = 1.0 / n_t
    for k, t in enumerate(types_for_pep):
        rect = plt.Rectangle((k * strip_w, i - 0.5), strip_w, 1.0, color=type_colors[t], linewidth=0)
        ax_type.add_patch(rect)

ax_type.set_xticks([0.5])
ax_type.set_xticklabels(["ORF type"], fontsize=8, rotation=90)
ax_type.set_yticks([])
ax_type.xaxis.tick_bottom()
ax_type.xaxis.set_label_position("bottom")
ax_type.spines[:].set_visible(False)

#Tier sidebar (The split blocks were manually added with Table1 information)
ax_tier.set_xlim(0, 1)
ax_tier.set_ylim(n_peptides - 0.5, -0.5)
ax_tier.set_aspect("auto")

for i, pep in enumerate(pivot_plot.index):
    t = tier_per_peptide[pep]
    if pd.isna(t):
        continue
    rect = plt.Rectangle((0, i - 0.5), 1.0, 1.0, color=tier_colors[int(t)], linewidth=0)
    ax_tier.add_patch(rect)

ax_tier.set_xticks([0.5])
ax_tier.set_xticklabels(["Tier"], fontsize=8, rotation=90)
ax_tier.set_yticks([])
ax_tier.xaxis.tick_bottom()
ax_tier.xaxis.set_label_position("bottom")
ax_tier.spines[:].set_visible(False)


site_patches = [Patch(color=site_colors[s], label=s) for s in all_sites]
site_legend = ax_site.legend(
    handles=site_patches, fontsize=7, loc="upper left", bbox_to_anchor=(1.3, 1.0),
    frameon=True, framealpha=0.9, edgecolor="#D3D1C7", title="Site", title_fontsize=8
)
ax_site.add_artist(site_legend)

type_patches = [Patch(color=type_colors[t], label=t) for t in all_types]
type_legend = ax_type.legend(
    handles=type_patches, fontsize=7, loc="upper left", bbox_to_anchor=(1.3, 1.0),
    frameon=True, framealpha=0.9, edgecolor="#D3D1C7", title="ORF type", title_fontsize=8
)
ax_type.add_artist(type_legend)

tier_patches = [Patch(color=tier_colors[t], label=tier_labels[t]) for t in tiers_present]
ax_tier.legend(
    handles=tier_patches, fontsize=7, loc="upper left", bbox_to_anchor=(1.3, 1.0),
    frameon=True, framealpha=0.9, edgecolor="#D3D1C7", title="Tier", title_fontsize=8
)

cbar = fig.colorbar(im, ax=ax_tier, fraction=0.6, pad=1.4, shrink=0.35, anchor=(0.0, 0.0))
cbar.set_ticks(np.arange(vmin, vmax + 0.25, 0.25))
cbar.ax.tick_params(labelsize=8)
cbar.outline.set_visible(False)

plt.savefig(f"{output}heatmap_types_tier.svg", dpi=150, bbox_inches="tight",
            facecolor="white")
plt.close()
print(f"Saved → {output}heatmap_types_tier.svg  ({n_peptides} peptides × {n_cols} cell lines × {len(all_sites)} sites × {len(all_types)} ORF types × {len(tiers_present)} tiers)")