"""Run locked RNA score on exploratory CD16+ monocyte cells."""
from pathlib import Path
import run_bmmc_ery_score as runner
runner.ROOT=Path("result/bmmc_cd16_exploratory")
if __name__=="__main__":
    runner.main()
