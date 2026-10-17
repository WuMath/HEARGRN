"""Generate a small artificial smoke-test input, not a paper benchmark."""
import csv
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]

def main():
    out = ROOT / 'examples/toy'
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(42)
    tf1, tf2 = rng.uniform(0, 3, (2, 80))
    values = [tf1, tf2, 1 + tf1 ** 2 + rng.normal(0, .15, 80),
              1 + np.sin(tf2) + rng.normal(0, .1, 80), rng.uniform(0, 3, 80)]
    with (out / 'ExpressionData.csv').open('w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f)
        writer.writerow(['Gene', *[f'cell_{i:03}' for i in range(80)]])
        for name, row in zip(('TF1', 'TF2', 'TG1', 'TG2', 'TG3'), values):
            writer.writerow([name, *[f'{x:.7f}' for x in row]])
    (out / 'tfs.txt').write_text('TF1\nTF2\n', encoding='utf-8')
    print(out)

if __name__ == '__main__':
    main()
