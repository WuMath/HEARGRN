"""Run locked score models on fallback training RNA."""
from pathlib import Path
import run_bmmc_ery_score as runner
runner.ROOT=Path("result/bmmc_proery_holdout")
if __name__=="__main__":
    runner.main()
