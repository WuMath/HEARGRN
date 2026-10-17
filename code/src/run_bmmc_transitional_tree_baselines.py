"""Run fixed tree comparators on transitional B training cells."""
from pathlib import Path

import run_bmmc_cd8_tree_baselines as runner

runner.ROOT = Path("result/bmmc_transitional_b_holdout")

if __name__ == "__main__":
    runner.main()
