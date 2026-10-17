"""Reserve Erythroblast cells and Ery pCHi-C for score-model validation."""
from pathlib import Path

import prepare_bmmc_cd8_holdout as prep

prep.OUT = Path("result/bmmc_ery_holdout")
prep.CONTEXT = "Erythroblast"
prep.SEED = 20261009

if __name__ == "__main__":
    prep.main()
