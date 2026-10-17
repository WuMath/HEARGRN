"""Reserve transitional B cells and tB pCHi-C before model selection."""
from pathlib import Path

import prepare_bmmc_cd8_holdout as prep

prep.OUT = Path("result/bmmc_transitional_b_holdout")
prep.CONTEXT = "Transitional B"
prep.SEED = 20261008

if __name__ == "__main__":
    prep.main()
