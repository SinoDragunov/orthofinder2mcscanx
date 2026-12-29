# Changelog

本仓库不使用版本号；本文件按日期记录值得用户注意的变化。格式参考 Keep a Changelog。

## 2026-12-29

### Changed
- `.github/workflows/tests.yml`：`actions/checkout` 与 `actions/setup-python` 升级到 v7（Node.js 24），消除 Node.js 20 弃用警告。

## 2026-12-26

### Added
- `scripts/make_mcscanx_gff.py`：把 GFF3 转成 MCScanX_h 的 3 列 `.gff`，支持多输入单倍型代码、自定义 feature type 与 ID 属性、ID 前缀剥离、可选染色体前缀，并校验前缀唯一性与基因 ID 重复。
- `scripts/make_mcscanx_homology.py`：把 OrthoFinder 的 Orthologues/Orthogroups TSV 转成 MCScanX_h 的 2 列 `.homology`，支持通配符、多文件去重、显式目标列，以及用 `--gff` 校验基因 ID 一致性。
- `examples/`：最小合成数据与预期输出。
- `tests/`：13 个基于标准库 unittest 的测试（通过子进程验证 CLI 行为与输出）。
- `README.md` 与 `README.en.md`：中英文两版说明，含参数表（目的、默认值、必选）与输出列含义、示例、错误排查和已知限制。
- 引用部分增补 OrthoFinder 2026 *Nature Methods* 论文（含 PubMed 更正信息）；`CITATION.cff` 增加对应 `references` 条目。
- `.github/workflows/tests.yml`：在 Python 3.9、3.11、3.13 上运行测试。

### Known limitations
- 仅支持未压缩的 GFF3 与 TSV；不自动把蛋白组 ID 映射到 GFF 基因 ID。
- 不运行 OrthoFinder/MCScanX，不解析 `.collinearity` 输出。
