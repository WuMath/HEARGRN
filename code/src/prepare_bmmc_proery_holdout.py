"""Predeclared coverage fallback: Proerythroblast with EP pCHi-C."""
from pathlib import Path
import prepare_bmmc_cd8_holdout as prep
prep.OUT=Path("result/bmmc_proery_holdout")
prep.CONTEXT="Proerythroblast"
prep.SEED=20261010
if __name__=="__main__":
    prep.main()
