"""Run matched Arboreto GENIE3/GRNBoost2 for added BEELINE networks."""

import argparse
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "result" / "beeline_expanded_trees_2026-10-07"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--network", action="append",
                        help="Limit to one or more network families; omitted runs all")
    args = parser.parse_args()
    groups = [("Curated", family, 2000, False)
              for family in ("mCAD", "VSC")]
    groups += [("Synthetic", family, 500, True)
               for family in ("dyn-BF", "dyn-BFC", "dyn-CY", "dyn-LI", "dyn-LL", "dyn-TF")]
    for source, family, cells, all_gene in groups:
        if args.network and family not in args.network:
            continue
        for repeat in range(1, 11):
            tag = f"{family}-{cells}-{repeat}"
            path = f"{source}/{family}/{tag}"
            dest = OUT / path.replace("/", "_")
            if (dest / "genie3_edges.csv").exists() and (dest / "grnboost2_edges.csv").exists():
                print(f"skip {path}: both baselines already exist", flush=True)
                continue
            cmd = [sys.executable, str(ROOT / "src" / "run_tree_baselines.py"),
                   "--dataset", path, "--output", str(OUT)]
            if all_gene:
                cmd.append("--all-gene-regulators")
            subprocess.run(cmd, check=True, cwd=ROOT)


if __name__ == "__main__":
    main()
