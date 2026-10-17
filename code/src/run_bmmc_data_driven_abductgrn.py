"""Re-fit AbductGRN on the 20 TF x 100 target pilot, not the full panel."""
import argparse
import json
from pathlib import Path

from heargrn.pipeline import Config, run_dataset

ROOT = Path("result/bmmc_data_driven_panel")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cell-type", required=True)
    args = parser.parse_args()
    panel = json.loads((ROOT / "benchmark_panel.json").read_text())
    if args.cell_type not in panel["selection"]:
        raise ValueError(f"Unknown cell type: {args.cell_type}")
    chosen = panel["selection"][args.cell_type]
    folder = ROOT / args.cell_type.replace(" ", "_").replace("+", "plus")
    cfg = Config(modules=3, lambda_ratio=.1, max_real_tfs=20, max_real_targets=100,
                 parent_expansion="screened", edge_score_mode="gain_rank",
                 nested_penalty_policy="shared_full", compare_static=False)
    summary = run_dataset(folder / "input", folder / "abductgrn", cfg,
                          tf_names={x.upper() for x in chosen["tfs"]})
    print(args.cell_type, summary["evaluation_pairs"], "candidate", summary["candidate_edges"],
          "supported", summary["supported_edges"], flush=True)


if __name__ == "__main__":
    main()
