from Bio import SeqIO
import pandas as pd
from pathlib import Path
import os
import glob
import numpy as np

# To change before running
ncORF_db = "path/to/ref_cat.fa" # Database used for search (ref_cat.fa)
digested_ncORF_db = "path/to/digested_ref_cat.fa" # Digested database 
reports_path = "/path/to/canonical/reports/" # Folder with all ProteinQuant reports for canonical analysis 
output = "/output/figures/" # Output path


def get_ncORF_seq(ncORF_db):
    nc_sequences = {}
    for record in SeqIO.parse(ncORF_db, "fasta"):
        if record.id.startswith('sp|') == False:
            nc_sequences[record.id]=str(record.seq)
    return nc_sequences

def get_ncORF_pep(digested_ncORF_db):
    nc_pep = []
    for record in SeqIO.parse(digested_ncORF_db, "fasta"):
        if record.id.startswith('N_'):
            nc_pep.append(record.seq)
    return nc_pep

def get_nc_peps(tsv, fdr, nc_pep):  # Get detected ncORF peptides
    detections = {}
    df = pd.read_csv(tsv, sep='\t')
    df['EG.Qvalue'] = df['EG.Qvalue'].astype(str).str.replace(',', '.').astype(float)
    nc_lines = df[(df['PEP.StrippedSequence'].isin(nc_pep)) & (df['EG.Qvalue']<= fdr)]
    for i, line in nc_lines.iterrows():
        pep = line['PEP.StrippedSequence']
        rep = line['R.Replicate']
        if pep not in detections:
            detections[pep] = [rep]
        else:
            detections[pep].append(rep)
    return detections

def report_iteration(reports_path, nc_pep):    # Reports folders structures like in the drive (cell_line/pep_CV/*.tsv)
    cell_lines = ['SKNAS', 'IMR32', 'D341', 'M07E', 'MED8A', 'C1R', 'JV', 'MNNG']
    sites = ['BC', 'QC', 'SJ', 'SK']

    all_dfs = []

    for cl in cell_lines:
        for site in sites:
            tsv = f'{reports_path}/{cl}/pep_CV/{cl}_{site}_Report.tsv'
            df = pd.read_csv(tsv, sep='\t')
            df['EG.Qvalue'] = df['EG.Qvalue'].astype(str).str.replace(',', '.').astype(float)

            can_df = df[(~df['PEP.StrippedSequence'].isin(nc_pep)) & (df['EG.Qvalue'] <= 0.01)].copy()
            can_df['Cell Line'] = cl
            can_df['Site'] = site

            all_dfs.append(can_df)

    can_detections = pd.concat(all_dfs, ignore_index=True)

    return can_detections

def get_detections(reports_path, nc_pep):       # Reports folders structures like in the drive (cell_line/pep_CV/*.tsv)
    cell_lines = ['SKNAS', 'IMR32', 'D341', 'M07E', 'MED8A', 'C1R', 'JV', 'MNNG']
    sites = ['BC','QC','SJ','SK']

    all_det_1 = {}
    all_det_01 = {}
    for cl in cell_lines:
        all_det_1[cl] = {}
        all_det_01[cl] = {}
        for site in sites:
            tsv = f'{reports_path}/{cl}/pep_CV/{cl}_{site}_Report.tsv'
            all_det_1[cl][site] = {}
            all_det_01[cl][site] = {}
            if Path(tsv).is_file() == False:
                print(f'{tsv} missing')
                continue

            all_det_1[cl][site] = get_nc_peps(tsv, 0.01, nc_pep)
            all_det_01[cl][site] = get_nc_peps(tsv, 0.001, nc_pep)
    return all_det_1, all_det_01

def get_prots(pep, nc_sequences):
    prots = []
    for nc_orf, seq in nc_sequences.items():
        if pep in seq:
            prots.append(nc_orf)
    return prots


def orf_detetions(df, nc_sequences):
    orf_dets = {}

    for cl, sites in df.items():
        orf_dets[cl] = {}
        for s, detections in sites.items():
            orf_dets[cl][s] = {}
            for pep in detections:
                for prot in get_prots(pep, nc_sequences):
                    if prot in orf_dets[cl][s]:
                        orf_dets[cl][s][prot] += [pep]
                    else:
                        orf_dets[cl][s][prot] = [pep]
    return orf_dets

def rescue(proteins_detections, all_det_1, nc_sequences):
    all_prots_det = []
    for cl, sites in proteins_detections.items():
        for s, prots in sites.items():
            all_prots_det += list(prots.keys())

    all_rescued = []

    for cl, sites in all_det_1.items():
        for s, detections in sites.items():
            for pep in detections:
                for prot in get_prots(pep, nc_sequences):
                    if prot in all_prots_det:
                        all_rescued.append(pep)

    return all_prots_det, all_rescued

def get_rescued(df, nc_sequences, all_prots_det):
    pep_to_keep = []
    for pep in df['PEP.StrippedSequence']:
        for prot in get_prots(pep, nc_sequences):
            if prot in all_prots_det:
                pep_to_keep.append(pep)

    return df[df['PEP.StrippedSequence'].isin(pep_to_keep)]


def get_nc_df(tsv, nc_pep, nc_sequences, all_prots_det):
    df = pd.read_csv(tsv, sep='\t')
    df['EG.Qvalue'] = df['EG.Qvalue'].astype(str).str.replace(',', '.').astype(float)
    nc_lines = df[(df['PEP.StrippedSequence'].isin(nc_pep)) & (df['EG.Qvalue']<= 0.001)]
    r_df = get_rescued(df[(df['PEP.StrippedSequence'].isin(nc_pep)) & (df['EG.Qvalue']<= 0.01)], nc_sequences, all_prots_det)
    return nc_lines, r_df

def can_detections(reports_path):
    canon_records = []

    for fpath in glob.glob(os.path.join(reports_path, "*", "prot_pep", "*.tsv")):
        fname    = os.path.basename(fpath)
        parts    = fname.split("_")
        celltype = parts[0]       
        site     = parts[1].upper() 

        try:
            dat = pd.read_csv(fpath, sep="\t")
        except Exception as e:
            print(f"Could not read {fname}: {e}")
            continue

        for col in dat.columns:
            if dat[col].dtype == object:
                try:
                    dat[col] = dat[col].str.replace(",", ".", regex=False)
                except Exception:
                    pass

        pep_qty_cols = [c for c in dat.columns if c.endswith("PEP.Quantity")]
        pg_qty_cols  = [c for c in dat.columns if c.endswith("PG.Quantity")]

        if not pep_qty_cols and not pg_qty_cols:
            print(f"No quantity cols in {fname} — first cols: {list(dat.columns[:5])}")
            continue

        qty_cols = pep_qty_cols if pep_qty_cols else pg_qty_cols
        dat[qty_cols] = dat[qty_cols].apply(pd.to_numeric, errors="coerce")

        if "PG.Genes" in dat.columns:
            group_col = "PG.Genes"
        else:
            print(f"No protein group column found in {fname}")
            continue

        agg_max = dat.groupby(group_col)[qty_cols].max().reset_index()

        agg_max["mean_int"] = agg_max[qty_cols].mean(axis=1)

        agg = agg_max[agg_max["mean_int"] > 0].dropna(subset=["mean_int"])
        agg = agg[agg["PG.Genes"].astype(str).str.strip().ne("")]

        print(f"Loaded {len(agg)} proteins — {fname}  (site={site}, celltype={celltype})")

        for _, row in agg.iterrows():
            canon_records.append({
                "site":     site,
                "celltype": celltype,
                "log10_int": np.log10(row["mean_int"]),
                "kind":     "canonical",
                "label":    str(row["PG.Genes"]),
            })

    if not canon_records:
        raise ValueError("No canonical proteins loaded — check CANONICAL_DIR and TSV columns.")

    canon_df = pd.DataFrame(canon_records)
    return canon_df


cell_lines = ['SKNAS', 'IMR32', 'D341', 'M07E', 'MED8A', 'C1R', 'JV', 'MNNG']
sites = ['BC','QC','SJ','SK']

all_nc_pep = pd.DataFrame()


nc_sequences = get_ncORF_seq(ncORF_db)
nc_pep = get_ncORF_pep(digested_ncORF_db)
all_det_1, all_det_01 = get_detections(reports_path, nc_pep)
orf_dets = orf_detetions(all_det_01, nc_sequences)

all_prots_det, all_rescued = rescue(orf_dets, all_det_1, nc_sequences)

for cl in cell_lines:
    for site in sites:
        tsv = f'{reports_path}/{cl}/pep_CV/{cl}_{site}_Report.tsv'
        if Path(tsv).is_file() == False:
            print(f'{tsv} missing')
            continue
        
        nc_lines, r_df = get_nc_df(tsv, all_rescued,  nc_sequences, all_prots_det)
        nc_lines['Cell Line'] = cl
        nc_lines['Site'] = site

        r_df['Cell Line'] = cl
        r_df['Site'] = site

        all_nc_pep = pd.concat([nc_lines, r_df, all_nc_pep])

all_nc_pep.sort_values(by='PEP.StrippedSequence').to_csv(f'{output}all_nc_pep.tsv', sep='\t', index=False)

can_detections(reports_path).to_csv(f'{output}can_det.tsv', sep='\t', index=False)