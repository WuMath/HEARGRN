"""Copy extracted BEELINE v4 inputs into the layout used by analysis scripts.

No expression values are changed. Existing different files are not overwritten.
"""
import argparse
import hashlib
from pathlib import Path
import shutil
from heargrn.paths import data_path


def copy_checked(src, dst):
    if not src.is_file():
        raise FileNotFoundError(src)
    if dst.exists():
        if hashlib.sha256(src.read_bytes()).digest() != hashlib.sha256(dst.read_bytes()).digest():
            raise FileExistsError(f'Different existing file: {dst}')
        return
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dst)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, default=data_path('official_beeline_v4/extracted/BEELINE-data/inputs'))
    parser.add_argument('--output', type=Path, default=data_path('BEELINE-data/inputs'))
    args = parser.parse_args()
    if not args.source.is_dir():
        parser.error(f'Extract BEELINE data first: {args.source}')
    count = 0
    for expr in sorted(args.source.rglob('ExpressionData.csv')):
        rel = expr.parent.relative_to(args.source)
        parts = rel.parts
        if parts[0] == 'Synthetic' and len(parts) == 4:
            rel = Path(parts[0], parts[1], parts[3])
        dest = args.output / rel
        copy_checked(expr, dest / expr.name)
        truth = expr.parent / 'GroundTruthNetwork.csv'
        if not truth.exists() and parts[0] == 'Curated':
            truth = expr.parent.parent / 'GroundTruthNetwork.csv'
        if truth.exists():
            copy_checked(truth, dest / 'refNetwork.csv')
        count += 1
    print(f'Prepared {count} expression directories in {args.output}')


if __name__ == '__main__':
    main()
