"""Check whether experimental files used from old BEELINE layout match v4 bytewise."""

from heargrn.paths import data_path, cellline_path

import hashlib
import csv
import json
from pathlib import Path

ROOT = data_path('')
OLD = ROOT / "BEELINE-data/inputs"
NEW = ROOT / "official_beeline_v4/extracted/BEELINE-data/inputs"
OUT = Path("result/beeline_version_audit.json")


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def edges(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return {(row["Gene1"], row["Gene2"]) for row in csv.DictReader(stream)
                if row["Gene1"] != row["Gene2"]}


def main():
    rows = []
    for case in ("hESC", "hHep", "mDC", "mESC", "mHSC-E", "mHSC-GM", "mHSC-L"):
        a = OLD / "scRNA-Seq" / case / "ExpressionData.csv"
        b = NEW / "scRNA-Seq" / case / "ExpressionData.csv"
        rows.append({"dataset": case, "old": str(a), "v4": str(b),
                     "same_expression_bytes": a.exists() and b.exists() and sha(a) == sha(b)})
    for family in ("GSD", "HSC", "mCAD", "VSC"):
        for repeat in range(1, 11):
            name = f"{family}-2000-{repeat}"
            a = OLD / "Curated" / family / name / "ExpressionData.csv"
            b = NEW / "Curated" / family / name / "ExpressionData.csv"
            old_truth = OLD / "Curated" / family / name / "refNetwork.csv"
            new_truth = NEW / "Curated" / family / "GroundTruthNetwork.csv"
            rows.append({"dataset": name, "same_expression_bytes": a.exists() and b.exists() and sha(a) == sha(b),
                         "same_unique_nonself_truth": edges(old_truth) == edges(new_truth)})
    for family in ("dyn-BF", "dyn-TF"):
        for repeat in range(1, 11):
            name = f"{family}-500-{repeat}"
            a = OLD / "Synthetic" / family / name / "ExpressionData.csv"
            b = NEW / "Synthetic" / family / f"{family}-500" / name / "ExpressionData.csv"
            old_truth = OLD / "Synthetic" / family / name / "refNetwork.csv"
            new_truth = NEW / "Synthetic" / family / f"{family}-500" / name / "GroundTruthNetwork.csv"
            rows.append({"dataset": name, "same_expression_bytes": a.exists() and b.exists() and sha(a) == sha(b),
                         "same_unique_nonself_truth": edges(old_truth) == edges(new_truth)})
    result = {"compared": len(rows), "matching_expressions": sum(r["same_expression_bytes"] for r in rows),
              "truth_compared": sum("same_unique_nonself_truth" in r for r in rows),
              "matching_truth": sum(r.get("same_unique_nonself_truth", False) for r in rows),
              "items": rows,
              "note": "ExpressionData bytewise equality; simulated truth equality after unique nonself edge normalization"}
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(result["compared"], result["matching_expressions"],
          result["truth_compared"], result["matching_truth"])
    print([r["dataset"] for r in rows if not r["same_expression_bytes"]][:20])


if __name__ == "__main__":
    main()
