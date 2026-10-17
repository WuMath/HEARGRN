"""hESC counterpart of the mouse TF–target and expression panels.

The three input contexts are disjoint time windows. TFs are selected by
network target-count specificity plus an exploratory two-sided discovery-set
expression contrast; the sign of that contrast is retained in the heatmap.
"""

from __future__ import annotations

import plot_mouse_specificity_matrices as panels


def main() -> None:
    panels.STUDY = "human"
    panels.AUDIT = (panels.ROOT / "code" / "result" /
                    "independent_case_scope_audit_2026-10-08" /
                    "human_candidate_genes.csv")
    panels.CONTEXTS = [("0-24 h", "0_24_h"), ("36 h", "36_h"),
                       ("72-96 h", "72_96_h")]
    panels.SHORT_LABELS = {"0-24 h": "0–24 h", "36 h": "36 h",
                           "72-96 h": "72–96 h"}
    panels.main()


if __name__ == "__main__":
    main()
