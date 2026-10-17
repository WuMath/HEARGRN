"""Run the three BEELINE families with recorded settings, without retuning.

Frozen benchmark plotting does not need this command. For a fresh full run,
prepare the BEELINE layout and independent JASPAR motif list first.
"""
import argparse
from dataclasses import replace
import json
from pathlib import Path
import subprocess
import sys

from heargrn.paths import data_path
from heargrn.pipeline import Config, jaspar_tf_names, run_dataset

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--families', nargs='+', choices=['GSD', 'HSC', 'dyn-CY'], default=['GSD', 'HSC', 'dyn-CY'])
    parser.add_argument('--repeats', nargs='+', type=int, choices=range(1, 11), default=list(range(1, 11)))
    parser.add_argument('--trees', action='store_true', help='Also run GENIE3 and GRNBoost2 (arboreto required)')
    parser.add_argument('--dry-run', action='store_true')
    args = parser.parse_args()
    manifest = json.loads((ROOT / 'configs/recorded/beeline_runs.json').read_text())
    jobs = [j for j in manifest if j['config'].rsplit('_', 1)[0] in args.families
            and int(j['config'].rsplit('_', 1)[1].split('.')[0]) in args.repeats]
    for job in jobs:
        folder = data_path('BEELINE-data/inputs') / job['input']
        dest = ROOT / 'code/result' / job['output']
        print(f"RNA: {job['input']} -> {dest}", flush=True)
        cfg = replace(Config(), **json.loads((ROOT / 'configs/recorded' / job['config']).read_text()))
        if not args.dry_run:
            if (dest / 'summary.json').is_file() and (dest / 'predicted_edges.csv').is_file():
                print('Existing complete fit reused. Use a separate checkout for a fresh comparison.')
            else:
                tfs = (None if job['input'].startswith('Synthetic/') else
                       jaspar_tf_names(data_path('JASPAR2026_CORE_vertebrates_non-redundant_pfms.meme')))
                run_dataset(folder, dest, cfg, tf_names=tfs)
        if args.trees:
            synthetic = job['input'].startswith('Synthetic/')
            out = ('result/beeline_expanded_trees_2026-10-07' if synthetic else 'result/followup_tree_baselines')
            command = [sys.executable, str(ROOT / 'code/src/run_tree_baselines.py'),
                       '--dataset', job['input'], '--output', out]
            if synthetic:
                command.append('--all-gene-regulators')
            print('TREE:', subprocess.list2cmdline(command), flush=True)
            if not args.dry_run:
                subprocess.run(command, cwd=ROOT / 'code', check=True)


if __name__ == '__main__':
    main()
