"""Replace the V9 small-panel case subsection with the full-input rerun subsection."""
from pathlib import Path


PAPER = Path(__file__).resolve().parents[2] / "paper"
MAIN = PAPER / "AbductGRN_Complete_Chinese_LaTeX_V9.tex"
SECTION = PAPER / "full_case_section_2026-10-08.tex"
SOURCE = MAIN.read_text(encoding="utf-8")
markers = [r"\subsection{独立于 BMMC 的真实数据案例分析}",
           r"\subsection{独立于 BMMC 的全候选范围真实数据案例分析}",
           r"\subsection{小鼠 HSPC 三谱系案例}"]
positions = [SOURCE.find(marker) for marker in markers]
start = next((p for p in positions if p >= 0), None)
if start is None:
    raise RuntimeError("Case subsection not found")
end = SOURCE.find("\\clearpage\n\\section{Discussion}", start)
if end < 0:
    raise RuntimeError("Discussion boundary not found")
replacement = SECTION.read_text(encoding="utf-8").rstrip() + "\n"
MAIN.write_text(SOURCE[:start] + replacement + SOURCE[end:], encoding="utf-8")
print(f"Updated {MAIN} case section")
