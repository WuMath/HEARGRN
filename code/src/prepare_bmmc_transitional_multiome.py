"""Prepare matched RNA/ATAC baseline inputs for reserved transitional B cells."""
from pathlib import Path

import prepare_bmmc_cd8_multiome as prep

prep.ROOT = Path("result/bmmc_transitional_b_holdout")

if __name__ == "__main__":
    prep.main()
