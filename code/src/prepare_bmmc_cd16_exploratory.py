"""Exploratory CD16+ monocyte transfer check with external Mon contacts."""
from pathlib import Path
import prepare_bmmc_cd8_holdout as prep
prep.OUT=Path("result/bmmc_cd16_exploratory")
prep.CONTEXT="CD16+ Mono"
prep.SEED=20261011
if __name__=="__main__":
    prep.main()
