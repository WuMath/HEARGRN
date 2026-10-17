"""Resume-safe six-context full-input AbductGRN rerun."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from audit_case_candidate_scope import OUT as AUDIT_ROOT
from run_case_full_candidates import ROOT, run


def slug(value: str) -> str:
    return value.replace(" ", "_").replace("-", "_")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--tag", default="full_input_screen64_budget1000")
    parser.add_argument("--evidence-budget", type=float, default=1000)
    parser.add_argument("--screen-repeats", type=int, default=3)
    parser.add_argument("--fit-iterations", type=int, default=50)
    parser.add_argument("--max-gene-competitors", type=int, default=64)
    args = parser.parse_args()
    results = {}
    for study in ("mouse", "human"):
        contexts = json.loads((AUDIT_ROOT / f"{study}_summary.json").read_text(encoding="utf-8"))["source_contexts"]
        for context in contexts:
            key = f"{study}/{context}"
            status_file = ROOT / study / slug(context) / args.tag / "run_status.json"
            if status_file.exists():
                status = json.loads(status_file.read_text(encoding="utf-8"))
                if status.get("status") == "complete":
                    print(f"SKIP {key}: already complete", flush=True)
                    results[key] = status
                    continue
            print(f"START {key}", flush=True)
            result = run(study, context, args.evidence_budget, args.screen_repeats,
                         args.fit_iterations, args.tag, True, 1.0, 0.1,
                         args.max_gene_competitors)
            print(f"DONE {key}: {result['supported_edges']} Supported; "
                  f"{result['wall_seconds']:.1f} s", flush=True)
            results[key] = result
            (ROOT / f"{args.tag}_batch_summary.json").write_text(
                json.dumps(results, indent=2), encoding="utf-8")
    print(json.dumps({key:{"candidate_pairs":value["candidate_pairs"],
                           "candidate_edges":value["candidate_edges"],
                           "supported_edges":value["supported_edges"],
                           "evidence_queries":value["evidence_queries"]}
                      for key,value in results.items()}, indent=2), flush=True)


if __name__ == "__main__":
    main()
