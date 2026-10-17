# Packaging validation / 整理验证记录

Date / 日期: **2026-10-17**

## Verified / 已验证

| Check / 检查 | Result / 结果 |
| --- | --- |
| Editable installation / editable 安装 | Passed in a fresh Python 3.11.7 virtual environment without system site packages / 在不继承系统包的独立环境中通过 |
| Python syntax / Python 语法 | 187 files passed / 187 个文件通过 |
| Existing scientific tests / 已有科学计算测试 | 24 passed / 24 项通过 |
| RNA CLI smoke test / RNA 命令行示例 | 80 artificial cells, 5 genes, 4 candidate edges, 3 Supported edges / 80 个人工细胞、5 个基因、4 条候选边、3 条 Supported 边 |
| Frozen inputs / 冻结表 | All 3 SHA-256 checks matched before and after copying / 3 份表复制前后校验一致 |
| Benchmark exports / benchmark 导出 | 8 individual PDF panels plus the existing 5-dataset overview / 8 张独立 PDF 及原有五数据总览 |
| BEELINE layout utility / BEELINE 目录工具 | Fixture verified curated truth, synthetic flattening and unchanged expression / 测试数据验证 curated 真值、动态目录展开及表达不变 |
| Core algorithm / 核心算法 | Source and release pipeline SHA-256 identical / 源文件与发布副本哈希相同 |
| Git exclusions / Git 排除 | Data, result, figure, environment and cache paths ignored / 数据、结果、图、环境及缓存路径已排除 |
| Credential pattern scan / 凭据模式扫描 | No matching private-key or common token literals found / 未发现匹配的私钥或常见令牌字面量 |

The 24 tests include discovery/inference separation, unchanged predictions when only the evaluation reference changes, spline training transforms, full/reduced penalty settings, child-state handling, and optional prior/ATAC scoring. They do not establish biological validity or comparative performance.

24 项测试涉及发现与推断隔离、仅改变评价参考时预测不变、样条训练变换、完整与缩减模型惩罚、子候选状态以及可选先验/ATAC 评分，不代表生物学有效性或比较性能已经获得验证。

## Environment / 环境

Validated numerical packages / 验证版本：NumPy 1.26.4, SciPy 1.14.1, pandas 2.2.3, scikit-learn 1.5.2, Matplotlib 3.9.2, PyArrow 19.0.1.

Exact installed dependencies are recorded in `requirements/packaging-validation-freeze.txt`. The initial base Anaconda run emitted a NumPy ABI warning. A separate environment was then created, and the complete 24-test suite passed without that warning. The fresh environment also exposed a missing PyArrow test dependency, which was added to the package's test extras before the successful rerun.

完整安装版本见 `requirements/packaging-validation-freeze.txt`。最初基础 Anaconda 环境出现 NumPy ABI 警告，随后在独立环境重新验证，24 项测试通过且没有该警告。独立环境还暴露了测试扩展缺少 PyArrow 的问题，补齐声明后已重测通过。

## Scope not rerun / 未重跑范围

Full BMMC/BEELINE model fits, mouse/hESC networks and enrichment, and external CellOracle/Pando/FigR environments were not rerun for this packaging task. Remote data links, GitHub Actions, and GitHub push were not tested. The package does not include the large external processed inputs or complete historical fit directories. These requirements and stage dependencies are documented in both execution manuals.

此次整理未重跑全量 BMMC/BEELINE 模型、小鼠/hESC 网络及富集，也未重建外部 CellOracle/Pando/FigR 环境。未重新测试远程数据下载、GitHub Actions 或推送。大型外部处理数据和完整历史拟合目录没有打包，其要求与阶段依赖已写入两版执行手册。

## Packaging changes / 整理改动

The RNA estimator is byte-for-byte unchanged. Changes add configurable paths, installation metadata, execution helpers, selected-dataset aggregation, documentation, and local-only figure exports. Plotting assertions that demanded HEARGRN rank first and fixed winner markers were removed from the two promoter benchmark plot/export scripts. Numerical scores and baseline result values were not modified.

RNA 估计器保持字节级一致。改动包括可配置路径、安装信息、运行辅助程序、指定数据汇总、文档与仓库内图导出。两个启动子 benchmark 绘图/导出程序中要求 HEARGRN 必须排名第一的检查和固定星号已删除，评分和其他方法结果数值没有修改。

Machine-readable records / 机器可读记录：`validation.json`, `packaging_changes.json`, `examples/frozen_benchmarks/manifest.json`.

No license, commit, remote configuration, or GitHub push was added. / 未添加许可证，未执行提交、远程配置或 GitHub 推送。
