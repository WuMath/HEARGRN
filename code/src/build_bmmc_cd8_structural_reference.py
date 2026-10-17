"""Build the pre-specified CD8 structural-reference intervals after locking parameters."""

from heargrn.paths import data_path, cellline_path
import csv
import gzip
import json
from collections import defaultdict
from pathlib import Path

import h5py
import numpy as np
from pyliftover import LiftOver

from prepare_bmmc_case import decode, selected_rows
from prepare_bmmc_motif_hic_reference import convert_interval
from run_bmmc_differential_case import SOURCE, TARGETS, TFS

ROOT=Path("result/bmmc_cd8_holdout")
DATA=data_path('')

def write_tsv(path, rows, fields):
    with path.open("w",newline="",encoding="utf-8") as stream:
        writer=csv.DictWriter(stream,fieldnames=fields,delimiter="\t")
        writer.writeheader();writer.writerows(rows)

def main(contact_column="tCD8", lock_path="result/parameter_search_bmmc/locked_config.json"):
    if not Path(lock_path).exists():
        raise RuntimeError("parameter config must be locked before CD8 labels are built")
    lo=LiftOver(str(DATA/"hg19ToHg38.over.chain.gz"))
    contacts=[]
    mapped={}
    seen=set()
    with gzip.open(DATA/"PCHiC_peak_matrix_cutoff5.txt.gz","rt",newline="") as stream:
        for row in csv.DictReader(stream,delimiter="\t"):
            targets=set(row["baitName"].split(";")) & set(TARGETS)
            if not targets or row["oeName"]!="." or row["dist"]=="NA":
                continue
            if abs(float(row["dist"]))<10000 or float(row[contact_column])<5:
                continue
            key=(row["oeChr"],int(row["oeStart"]),int(row["oeEnd"]))
            if key not in mapped:
                mapped[key]=convert_interval(lo,*key)
            coord=mapped[key]
            if coord is None:
                continue
            chrom,start,end=coord
            for target in targets:
                edge=(target,row["baitID"],row["oeID"])
                if edge in seen:
                    continue
                seen.add(edge)
                contacts.append({"target":target,"baitID":row["baitID"],"oeID":row["oeID"],
                                 "source_chr":row["oeChr"],"source_start":row["oeStart"],
                                 "source_end":row["oeEnd"],"fragment_id":f"{chrom}:{start}-{end}",
                                 "chr":chrom,"start":start,"end":end,
                                 "hic_score":float(row[contact_column])})
    write_tsv(ROOT/"hic_contacts_lifted.tsv",contacts,list(contacts[0]))
    with h5py.File(SOURCE) as h:
        ids=decode(h["obs"]["_index"][:])
        cell_index={c:i for i,c in enumerate(ids)}
        features=decode(h["var"]["_index"][:])
        is_atac=h["var"]["feature_types"][:]==0
        atac=np.flatnonzero(is_atac)
        gex={features[i]:int(i) for i in np.flatnonzero(~is_atac)}
        with (ROOT/"heldout_cells.tsv").open(newline="") as stream:
            held=list(csv.DictReader(stream,delimiter="\t"))
        donor_counts={}
        tf_detection=[]
        for donor in sorted({x["donor"] for x in held}):
            rows=np.array([cell_index[x["cell_id"]] for x in held if x["donor"]==donor])
            raw=selected_rows(h["layers"]["counts"],rows)
            donor_counts[donor]=raw[:,atac].getnnz(axis=0)
            for tf in TFS:
                count=np.asarray(raw[:,gex[tf]].todense()).ravel()
                tf_detection.append({"tf":tf,"donor":donor,"n_cells":len(rows),
                                     "detected_cells":int((count>0).sum()),
                                     "detection_fraction":float((count>0).mean())})
        available=np.ones(len(atac),dtype=bool)
        for counts in donor_counts.values():
            available &= counts>=2
        peaks_by_chr=defaultdict(list)
        donors=sorted(donor_counts)
        for j,feature_index in enumerate(atac):
            if not available[j]:
                continue
            name=features[feature_index]
            try:
                chrom,a,b=name.rsplit("-",2)
                a,b=int(a),int(b)
            except ValueError:
                continue
            peaks_by_chr[chrom].append((a,b,name,int(donor_counts[donors[0]][j]),
                                       int(donor_counts[donors[1]][j])))
        for chrom in peaks_by_chr:
            peaks_by_chr[chrom].sort()
    write_tsv(ROOT/"heldout_tf_detection.tsv",tf_detection,list(tf_detection[0]))
    peak_contacts=[]
    for row in contacts:
        chrom,start,end=row["chr"],row["start"],row["end"]
        for a,b,name,n1,n2 in peaks_by_chr[chrom]:
            if a>end:
                break
            if b<start:
                continue
            peak_contacts.append({**row,"peak_id":name,"peak_chr":chrom,
                                  "peak_start":a,"peak_end":b,
                                  "accessible_cells_donor_1":n1,
                                  "accessible_cells_donor_2":n2})
    write_tsv(ROOT/"hic_heldout_peak_contacts.tsv",peak_contacts,list(peak_contacts[0]))
    unique=sorted({(r["peak_id"],r["peak_chr"],r["peak_start"],r["peak_end"])
                   for r in peak_contacts})
    with (ROOT/"hic_heldout_unique_peaks.tsv").open("w",newline="",encoding="utf-8") as stream:
        writer=csv.writer(stream,delimiter="\t")
        writer.writerow(["peak_id","chr","start","end"])
        writer.writerows(unique)
    print("contacts",len(contacts),"peak contacts",len(peak_contacts),
          "unique peaks",len(unique),"targets",len({r["target"] for r in peak_contacts}))

if __name__=="__main__":
    main()
