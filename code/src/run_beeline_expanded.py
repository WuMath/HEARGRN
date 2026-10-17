"""Fit the remaining BEELINE generating networks under explicit TF policies.

GSD/HSC and dyn-BF-500 already have frozen predictions and are not refitted.
Curated mCAD/VSC use exact-name JASPAR motif TFs, like GSD/HSC.
Synthetic dyn-* use all observed genes because synthetic g1,... labels have no
independent motif annotation. The generating network is never used for TF choice.
"""

from heargrn.paths import data_path, cellline_path

from dataclasses import replace
from pathlib import Path

from heargrn.pipeline import Config, jaspar_tf_names, run_dataset


ROOT = Path(__file__).resolve().parents[1]
DATA = data_path('BEELINE-data/inputs')
OUT = ROOT / "result" / "beeline_expanded_2026-10-07"
MOTIFS = data_path('JASPAR2026_CORE_vertebrates_non-redundant_pfms.meme')
CFG = replace(Config(), screen_repeats=3, bootstraps=3, modules=2,
              tau_module=1 / 3, tau_gene=1 / 3)


def main() -> None:
    motif_tfs = jaspar_tf_names(MOTIFS)
    jobs = [("Curated", family, 2000, motif_tfs)
            for family in ("mCAD", "VSC")]
    jobs += [("Synthetic", family, 500, None)
             for family in ("dyn-BFC", "dyn-CY", "dyn-LI", "dyn-LL", "dyn-TF")]
    for source, family, cells, tf_names in jobs:
        for repeat in range(1, 11):
            tag = f"{family}-{cells}-{repeat}"
            key = f"{source}_{family}_{tag}"
            dest = OUT / key
            if (dest / "predicted_edges.csv").exists():
                print(f"skip {key}: prediction already exists", flush=True)
                continue
            summary = run_dataset(DATA / source / family / tag, dest, CFG,
                                  tf_names=tf_names)
            print(f"{key}: pairs={summary['evaluation_pairs']} "
                  f"AP={summary['average_precision']:.4f}", flush=True)


if __name__ == "__main__":
    main()
