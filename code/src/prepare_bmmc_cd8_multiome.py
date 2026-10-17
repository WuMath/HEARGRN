"""Export reserved CD8 training RNA/ATAC in the same format as prior baselines."""
import csv
import gzip
from pathlib import Path

import h5py
import numpy as np
from scipy.io import mmwrite

from prepare_bmmc_case import decode, selected_rows
from prepare_pando_bmmc import annotations
from run_bmmc_differential_case import SOURCE, TFS, TARGETS

ROOT=Path("result/bmmc_cd8_holdout")

def main():
    genes=TFS+TARGETS
    ann=annotations(set(genes))
    with h5py.File(SOURCE) as h:
        cells_all=decode(h["obs"]["_index"][:])
        lookup={c:i for i,c in enumerate(cells_all)}
        with (ROOT/"input"/"ExpressionData.csv").open(newline="",encoding="utf-8") as stream:
            cells=next(csv.reader(stream))[1:]
        rows=np.array(sorted(lookup[c] for c in cells),dtype=int)
        features=decode(h["var"]["_index"][:])
        feature_type=h["var"]["feature_types"][:]
        gex={features[i]:int(i) for i in np.flatnonzero(feature_type==1)}
        atac=np.flatnonzero(feature_type==0)
        windows=[]
        for gene in TARGETS:
            chrom,start,end,strand,_=ann[gene]
            tss=start if strand=="+" else end
            windows.append((chrom,tss-100000,tss+100000))
        near=[]
        for index in atac:
            try:
                chrom,a,b=features[index].rsplit("-",2)
                a,b=int(a),int(b)
            except ValueError:
                continue
            if any(chrom==c and b>=lo and a<=hi for c,lo,hi in windows):
                near.append(int(index))
        raw=selected_rows(h["layers"]["counts"],rows)
        for subfolder,peaks in (("pando_input",near),("figr_input",list(map(int,atac)))):
            dest=ROOT/subfolder
            dest.mkdir(parents=True,exist_ok=True)
            with gzip.open(dest/"rna.mtx.gz","wb") as stream:
                mmwrite(stream,raw[:,[gex[g] for g in genes]].T)
            with gzip.open(dest/"atac.mtx.gz","wb") as stream:
                mmwrite(stream,raw[:,peaks].T)
            (dest/"genes.txt").write_text("\n".join(genes)+"\n",encoding="utf-8")
            (dest/"peaks.txt").write_text("\n".join(features[j] for j in peaks)+"\n",encoding="utf-8")
            (dest/"cells.txt").write_text("\n".join(cells_all[i] for i in rows)+"\n",encoding="utf-8")
            with (dest/"gene_annotations.tsv").open("w",newline="",encoding="utf-8") as stream:
                writer=csv.writer(stream,delimiter="\t")
                writer.writerow(["gene","chrom","start","end","strand","gene_id"])
                writer.writerows((g,*ann[g]) for g in genes)
            print(subfolder,"cells",len(rows),"peaks",len(peaks),flush=True)

if __name__=="__main__":
    main()
