"""Run a scientific script with code/ as working directory using this interpreter."""
import argparse
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('script', help='Python filename in code/src, e.g. download_paper_data.py')
    p.add_argument('arguments', nargs=argparse.REMAINDER)
    a = p.parse_args()
    script = (ROOT / 'code/src' / a.script).resolve()
    if script.parent != (ROOT / 'code/src').resolve() or script.suffix != '.py' or not script.is_file():
        p.error('Choose an existing Python script directly under code/src')
    return subprocess.call([sys.executable, str(script), *a.arguments], cwd=ROOT / 'code')

if __name__ == '__main__':
    raise SystemExit(main())
