"""Run reproducible exploratory AbductGRN experiments on local BEELINE data."""

from heargrn.paths import data_path, cellline_path

import argparse
import csv
import json
from dataclasses import replace
from pathlib import Path

from heargrn import Config, run_dataset
from heargrn.pipeline import jaspar_tf_names


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-root", type=Path, default=data_path('BEELINE-data/inputs'))
    parser.add_argument("--output", type=Path, default=Path("result/pilot"))
    parser.add_argument("--dataset", action="append", required=True,
                        help="Folder such as Synthetic/dyn-BF/dyn-BF-100-1")
    parser.add_argument("--seed", type=int, default=20261006)
    parser.add_argument("--screen-repeats", type=int, default=3)
    parser.add_argument("--bootstraps", type=int, default=3)
    parser.add_argument("--tau-module", type=float, default=1 / 3)
    parser.add_argument("--tau-gene", type=float, default=1 / 3)
    parser.add_argument("--modules", type=int, default=2)
    parser.add_argument("--compare-static", action="store_true",
                        help="Measure a same-screening static full-evidence comparator")
    parser.add_argument("--calibration-fraction", type=float, default=0.0,
                        help="Untouched fraction of I for predictive loss tests and BY correction")
    parser.add_argument("--jaspar-meme", type=Path,
                        help="Derive an independent exact-name TF list from a MEME motif file")
    parser.add_argument("--tf-list-csv", type=Path,
                        help="External TF annotation CSV with a TF column, such as BEELINE human-tfs.csv")
    args = parser.parse_args()
    if args.jaspar_meme and args.tf_list_csv:
        parser.error("Use either --jaspar-meme or --tf-list-csv")
    cfg = replace(Config(), seed=args.seed, screen_repeats=args.screen_repeats,
                  bootstraps=args.bootstraps, tau_module=args.tau_module,
                  tau_gene=args.tau_gene, modules=args.modules,
                  compare_static=args.compare_static,
                  calibration_fraction=args.calibration_fraction)
    if args.jaspar_meme:
        tf_names = jaspar_tf_names(args.jaspar_meme)
    elif args.tf_list_csv:
        with args.tf_list_csv.open(newline="", encoding="utf-8-sig") as stream:
            rows = csv.DictReader(stream)
            if "TF" not in (rows.fieldnames or []):
                raise ValueError("TF list CSV requires a TF column")
            tf_names = {row["TF"].upper() for row in rows if row["TF"]}
    else:
        tf_names = None
    summaries = []
    for dataset in args.dataset:
        path = args.data_root / dataset
        destination = args.output / dataset.replace("/", "_").replace("\\", "_")
        summary = run_dataset(path, destination, cfg, tf_names=tf_names)
        summaries.append(summary)
        print(json.dumps({k: summary[k] for k in (
            "dataset", "average_precision", "prevalence", "candidate_recall",
            "supported_edges", "supported_precision", "evidence_cost")}, ensure_ascii=False), flush=True)
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / "summaries.json").write_text(json.dumps(summaries, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
