"""Run the RNA core on a supplied gene-by-cell expression matrix."""
import argparse
import csv
import json
from dataclasses import fields, replace
from pathlib import Path

from .pipeline import Config, read_beeline_expression, run_dataset


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True, help='Directory containing ExpressionData.csv')
    parser.add_argument('--output', type=Path, required=True)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--tfs', type=Path, help='Independent TF list, one gene symbol per line')
    group.add_argument('--all-genes', action='store_true', help='Diagnostic mode for anonymous synthetic genes only')
    parser.add_argument('--config', type=Path, help='JSON object with Config fields')
    parser.add_argument('--force', action='store_true', help='Allow overwriting output files')
    args = parser.parse_args()
    values = json.loads(args.config.read_text(encoding='utf-8')) if args.config else {}
    if not isinstance(values, dict):
        parser.error('Config must be a JSON object')
    unknown = set(values) - {f.name for f in fields(Config)}
    if unknown:
        parser.error('Unknown configuration keys: ' + ', '.join(sorted(unknown)))
    if args.output.exists() and any(args.output.iterdir()) and not args.force:
        parser.error('Output directory is not empty. Choose a new output or use --force.')
    genes, _, _ = read_beeline_expression(args.input / 'ExpressionData.csv')
    tf_names = None
    if args.tfs:
        tf_names = {s.strip().upper() for s in args.tfs.read_text(encoding='utf-8-sig').splitlines() if s.strip()}
        matched = [g for g in genes if g.upper() in tf_names]
        if not matched or len(matched) == len(genes):
            parser.error('The expression input needs both matched TFs and non-TF target genes')
        # Explicit panel sizes avoid the historical small-pilot defaults.
        values.setdefault('max_real_tfs', len(matched))
        values.setdefault('max_real_targets', len(genes) - len(matched))
    elif len(genes) > 40:
        parser.error('--all-genes is limited to small synthetic networks (<=40 genes)')
    cfg = replace(Config(), **values)
    result = run_dataset(args.input, args.output, cfg, tf_names=tf_names)
    print(json.dumps({k:result[k] for k in ('cells','genes','candidate_edges','supported_edges','evidence_cost')}, indent=2))


if __name__ == '__main__':
    main()
