"""Tree comparator scores on exploratory CD16+ monocyte training cells."""
from pathlib import Path
import run_bmmc_cd8_tree_baselines as runner
runner.ROOT=Path("result/bmmc_cd16_exploratory")
if __name__=="__main__":
    runner.main()
