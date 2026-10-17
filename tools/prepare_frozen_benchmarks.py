"""Verify and install the small frozen score tables required for benchmark plots."""
from pathlib import Path
import hashlib
import json
import shutil

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'examples/frozen_benchmarks'

def main():
    manifest = json.loads((SOURCE / 'manifest.json').read_text())
    for item in manifest['files']:
        src = SOURCE / item['path']
        if hashlib.sha256(src.read_bytes()).hexdigest() != item['sha256']:
            raise ValueError(f'Frozen table checksum mismatch: {src}')
        dst = ROOT / 'code/result' / item['path']
        if dst.exists() and hashlib.sha256(dst.read_bytes()).hexdigest() != item['sha256']:
            raise FileExistsError(f'Different result already exists: {dst}. Preserve or relocate it first.')
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
        print(dst)

if __name__ == '__main__':
    main()
