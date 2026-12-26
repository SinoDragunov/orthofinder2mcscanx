# orthofinder2mcscanx

中文 | [English](README.en.md)

[![tests](https://github.com/SinoDragunov/orthofinder2mcscanx/actions/workflows/tests.yml/badge.svg)](https://github.com/SinoDragunov/orthofinder2mcscanx/actions)

> 本仓库是轻量脚本集合，不使用版本号；内容以 `main` 分支为准。

## 它解决什么问题

本仓库提供两个只依赖 Python 标准库的脚本，把 **OrthoFinder 的直系同源（Orthologues）结果**整理成 **MCScanX_h** 所需的输入：

1. `scripts/make_mcscanx_gff.py`：GFF3 → MCScanX_h 的 3 列 `.gff`（染色体、基因 ID、起始坐标）。
2. `scripts/make_mcscanx_homology.py`：OrthoFinder 的 `Orthologues` TSV → MCScanX_h 的 2 列 `.homology`（源基因、目标基因）。

它**不做**这些事：不运行 OrthoFinder，不运行 MCScanX/MCScanX_h，不计算共线性块，不解析 `.collinearity` 输出，也不自动把蛋白组 ID 映射到 GFF 的基因 ID。

## 环境与获取

- Python >= 3.9，只用标准库，没有第三方依赖。
- 本仓库不是 Python 包，不需要 `pip install`；克隆后直接运行脚本即可。

```bash
git clone https://github.com/SinoDragunov/orthofinder2mcscanx.git
cd orthofinder2mcscanx
python scripts/make_mcscanx_gff.py --help
python scripts/make_mcscanx_homology.py --help
```

以下命令均假定从仓库根目录运行；Linux/macOS 可用 `python3` 代替 `python`。

## 工作流程

```text
OrthoFinder/Results_*/
  ├── Orthologues/<source>/Orthologues_<target>.tsv
  └── （源物种与目标物种的）GFF3 注释
            │
            ├─ make_mcscanx_gff.py ───────────> <prefix>.gff
            │                                   （chromosome、gene_id、start）
            │
            └─ make_mcscanx_homology.py ──────> <prefix>.homology
                    --gff <prefix>.gff           （source_gene、target_gene）
                              │
                    MCScanX_h <prefix> ...
                              │
                    <prefix>.collinearity（由 MCScanX 生成，本仓库不解析）
```

`.gff` 需要包含本次 MCScanX_h 运行涉及的全部单倍型或物种。MCScanX_h 的 `-b 2` 模式取染色体 ID 的前两个字符作为单倍型代码，因此 `make_mcscanx_gff.py` 会校验所有输入 `CODE` 的前两个字符互不相同（详见下文）。

## 30 秒示例

`examples/` 提供最小合成数据，用于验证脚本和展示输出格式；这些文件不是来自任何真实基因组。

```bash
python scripts/make_mcscanx_gff.py \
  --input "Sr=examples/data/source.gff3" \
  --input "Tg=examples/data/target.gff3" \
  --output examples/out/pairs.gff

python scripts/make_mcscanx_homology.py \
  --orthologues "examples/data/orthologues/*.tsv" \
  --source-col source_pep \
  --target-col target_pep \
  --gff examples/out/pairs.gff \
  --output examples/out/pairs.homology
```

第一条命令生成 `examples/out/pairs.gff`（5 行），第二条生成 `examples/out/pairs.homology`（5 对）。预期内容与 `examples/expected/pairs.gff`、`examples/expected/pairs.homology` 一致：

```text
# pairs.gff（制表符分隔，无表头）
Sr_chr01	SRC_T1	1001
Sr_chr01	SRC_T2	1201
Sr_chr02	SRC_T3	2001
Tg_ctg1	TGT_T1	101
Tg_ctg1	TGT_T2	901

# pairs.homology（制表符分隔，无表头）
SRC_T1	TGT_T1
SRC_T1	TGT_T2
SRC_T3	TGT_T2
SRC_T2	TGT_T1
SRC_T2	TGT_T2
```

## 输入与输出文件一览

| 文件 | 格式 | 产生方 | 说明 |
| --- | --- | --- | --- |
| `source.gff3` / `target.gff3` | GFF3 | 使用者提供 | 注释文件；脚本只读取与 `--feature-type` 匹配的行 |
| `Orthologues_*.tsv` | TSV（含表头） | OrthoFinder | `Orthologues` 或 `Orthogroups` 结果；基因列表用逗号分隔 |
| `pairs.gff` | 3 列 TSV，无表头 | `make_mcscanx_gff.py` | MCScanX_h 的 `.gff` 输入 |
| `pairs.homology` | 2 列 TSV，无表头 | `make_mcscanx_homology.py` | MCScanX_h 的 `.homology` 输入 |
| `<prefix>.collinearity` | MCScanX 输出 | MCScanX_h | 共线性块结果；本仓库不生成、不解析 |

## `make_mcscanx_gff.py`：GFF3 → 3 列 `.gff`

### 脚本做什么

对每个 `--input CODE=GFF3`：

1. 逐行读取 GFF3，跳过注释行与不足 9 列的行，遇到 `##FASTA` 停止。
2. 只保留 `--feature-type` 指定的特征行（默认 `mRNA`），从第 9 列属性中取 `--id-attribute`（默认 `ID`）作为基因 ID，按需去掉 `--strip-id-prefix`。
3. 染色体名写成 `CODE_<seqid>`，除非给了 `--no-chrom-prefix`。
4. 按"染色体首次出现的顺序 → start → gene_id"排序，写出 `chromosome<TAB>gene_id<TAB>start`（无表头，LF 行尾）。
5. 校验：同一输入内及跨输入出现重复基因 ID 时报错；`CODE` 前两个字符重复时报错；没有匹配的特征行或没有任何有效 ID 时报错。

### 参数

| 参数 | 必选 | 默认值 | 目的与说明 |
| --- | --- | --- | --- |
| `--input CODE=GFF3` | 是（可重复） | 无 | 指定一个输入 GFF3 及其单倍型/类群代码。`CODE` 至少 2 个字符，只能含字母、数字、下划线、点、连字符；所有 `CODE` 的前两个字符必须互不相同（对应 MCScanX_h `-b 2`）。可重复传多组，用于把同一次比较涉及的多个单倍型放进同一个 `.gff`。 |
| `--output` / `-o` | 是 | 无 | 输出 `.gff` 的路径；父目录自动创建；文件已存在时会被覆盖，成功时打印行数。 |
| `--feature-type` | 否 | `mRNA` | 纳入的 GFF3 特征类型；可用逗号分隔多个（如 `mRNA,ncRNA`）；空值报错。脚本不做 gene→mRNA 父子关系推断。 |
| `--id-attribute` | 否 | `ID` | 从 GFF3 第 9 列属性中取哪个键作为基因 ID；例如 NCBI 风格 GFF 可尝试 `Name`。 |
| `--strip-id-prefix` | 否 | 空字符串 | 去掉基因 ID 开头的固定前缀（如 `rna-`），使它与 OrthoFinder/TSV 中的 ID 一致；前缀匹配不上时不改动 ID。 |
| `--no-chrom-prefix` | 否 | 关闭（加 `CODE_` 前缀） | 输出染色体名时直接使用原 GFF 的 seqid。仅当原 seqid 在所有输入中已全局唯一、且满足 `-b 2` 前缀规则时使用。 |
| `-h` / `--help` | 否 | — | 打印帮助并退出（退出码 0）。 |

### 输入要求与失败条件

- GFF3 的 9 列以制表符分隔；第 4 列 `start` 必须是整数（1-based），否则报错并给出 `文件:行号`。
- 第 9 列属性按 `key=value;...` 解析，值会做 URL 解码；只读取 `--id-attribute` 对应的键。
- 匹配特征行中缺少 `--id-attribute` 的行会被跳过；如果所有匹配行都没有该属性，报错。
- 特征类型层要与上游 ID 体系一致：通常 `mRNA` 行的 `ID` 对应蛋白组/OrthoFinder 使用的转录本 ID；若注释使用 `transcript` 或 `gene`，请相应调整 `--feature-type`。同时包含多层（如 `mRNA,gene`）且两层共用同一 ID 时会触发重复 ID 报错。
- 基因 ID 重复（同文件内或跨输入）会报错；先用 `--id-attribute`、`--strip-id-prefix` 对齐，或修正上游命名。
- 坐标使用 `start`（第 4 列），不使用 `end`；输出不含 strand/end，因为 MCScanX 的 `.gff` 格式只需要染色体、基因 ID、起始坐标。

### 输出列含义

| 列 | 名称 | 含义 |
| --- | --- | --- |
| 1 | `chromosome` | 默认 `CODE_<seqid>`（如 `Sr_chr01`）；给了 `--no-chrom-prefix` 时为 `<seqid>`。MCScanX_h `-b 2` 读取前两个字符区分单倍型，因此 `CODE` 前两位必须唯一。 |
| 2 | `gene_id` | 来自 GFF3 属性的基因/转录本 ID（经过可选前缀剥离）；必须与 `.homology` 中的 ID 及下游分析一致。 |
| 3 | `start` | 该特征在染色体上的 1-based 起始坐标（GFF3 第 4 列），用于按染色体坐标排序。 |

### 结果怎么解读

- 输出的每一行是本次比较纳入的一个基因注释记录，不是同源关系或共线性块。
- 行顺序决定 MCScanX 在染色体上的扫描顺序：先按染色体首次出现顺序，再按 `start` 升序，最后按 `gene_id`。没有按 seqid 字典序重排。
- 想比较哪几个单倍型/物种，就在一次 `--input` 参数里同时给出对应的 GFF3；做两两比较时只放两个输入。不要把与本次比较无关的单倍型混入同一个 `.gff`。

## `make_mcscanx_homology.py`：OrthoFinder TSV → 2 列 `.homology`

### 脚本做什么

1. 展开 `--orthologues` 中的路径或通配符（由 shell 引号保护），逐个读取 TSV（表头必需，UTF-8，允许 BOM）。
2. 使用 `--source-col` 指定的源列；目标列由 `--target-col` 指定，未指定时取"除 `Orthogroup` 和 source 列之外的所有列"。
3. 每一行对源基因列表与目标基因列表做笛卡尔积：源 2 个 × 目标 10 个 → 输出 20 对；单元格内基因用逗号分隔，空值与 `-` 被跳过。
4. 在所有 TSV 之间按 `(source_gene, target_gene)` 去重（保留首次出现的顺序），写出 `source_gene<TAB>target_gene`（无表头，LF 行尾）。
5. 给了 `--gff` 时校验所有出现在配对中的基因 ID 都在该 3 列 GFF 中；有缺失就报错并删除临时输出，不会覆盖已有输出文件。

### 参数

| 参数 | 必选 | 默认值 | 目的与说明 |
| --- | --- | --- | --- |
| `--orthologues TSV [TSV ...]` | 是 | 无 | 一个或多个 OrthoFinder `Orthologues`/`Orthogroups` TSV 路径，支持通配符（Windows 与 Linux 都建议加引号）。路径不存在且无通配符匹配时报错。多个文件合并后全局去重。 |
| `--source-col` | 是 | 无 | 源列列名（例如 `banana_pep_20260718`）；每个 TSV 的表头都必须包含它。 |
| `--target-col` | 否 | 除 `Orthogroup` 和 source 外的所有列 | 显式指定目标列。**建议显式指定**：不指定时任何额外列（如统计列）都会被当成目标基因列表。显式指定的列在任一 TSV 表头中缺失时报错。 |
| `--output` / `-o` | 是 | 无 | 输出 `.homology` 路径；父目录自动创建；先写 `<output>.tmp`，成功后原子替换。文件名可以与 `.gff` 不同，但运行 MCScanX_h 时两者应使用同一前缀。 |
| `--gff` | 否 | 不校验 | 用 3 列 `.gff` 校验基因 ID；缺失基因会报错并列出前 10 个示例，错误发生时不保留 `.tmp`，已有输出文件保持原内容。强烈建议在正式运行前使用。 |
| `-h` / `--help` | 否 | — | 打印帮助并退出（退出码 0）。 |

### 输入要求与失败条件

- TSV 必须含表头；源列在每个文件中都必须存在。目标列缺失或无可用目标列时报错。
- 单元格按逗号拆分为基因列表，去掉首尾空白；空字符串与单独的 `-` 视为空列表。
- 没有产生任何配对（例如全部为空/`-`，或表头不对导致跳过）时报错。
- 输出方向是"源列 → 目标列"；脚本不会自动补出对称的"目标 → 源"配对，也不会排除同一基因与自身配对的情况。需要反向比较时，用对应的源/目标列再运行一次。
- 不检查 OrthoFinder 的分组统计，也不评判直系同源推断质量；它只做格式转换与 ID 一致性校验。

### 输出列含义

| 列 | 名称 | 含义 |
| --- | --- | --- |
| 1 | `source_gene` | 源列单元格中拆出的基因 ID。 |
| 2 | `target_gene` | 目标列单元格中拆出的基因 ID。 |

两列均为基因/转录本 ID，必须能在 `.gff` 的第二列中找到（使用 `--gff` 时由脚本强制检查）。

### 结果怎么解读

- 输出是 MCScanX_h 的**同源配对输入**，不是共线性块，也不等价于一对一或已验证的同源关系。一个 Orthogroup 中的多对多关系会被完整展开，因此行数可能远大于 Orthogroup 数。
- MCScanX_h 把 `.homology` 当作候选同源边，再结合 `.gff` 中的基因顺序和染色体分组寻找共线性块；最终哪些配对进入块，以 `.collinearity` 输出为准。
- 不使用 `--gff` 时，如果 TSV 中的基因 ID 与 `.gff` 中的 ID 不一致，MCScanX 可能直接忽略这些基因而不报错；因此正式分析前建议加上 `--gff`。
- 用 `--target-col` 明确比较对象，避免把 `Orthogroup` 以外的附加列（例如计数或描述列）误当成目标基因列表。

## 如何调用 MCScanX_h（提示）

下面的命令仅作调用示例；不同版本的 MCScanX 参数与文件命名约定可能有差异，请以你的 MCScanX 文档为准。本仓库只负责准备 `<prefix>.gff` 与 `<prefix>.homology`：

```bash
# pairs.gff 和 pairs.homology 位于当前目录
MCScanX_h pairs -a -b 2 -s 5 -m 25 -w 5 -k 50 -g -1 -e 1e-5 -c 0
```

- `-b 2`：本仓库 `.gff` 输出的染色体 ID 默认形如 `CODE_<seqid>`，`CODE` 前两个字符是脚本强制唯一的单倍型代码；一次运行必须至少涉及两个不同单倍型代码。
- `-c 0`：`.homology` 为两列、不含评估值（`E-value`）时使用。
- `-e` 需要正数，不要把 `-e` 设为 0。
- 运行产物（如 `.collinearity`、`.html` 等）由 MCScanX_h 生成；本仓库不解析它们。若需要自动化解析，请另行评估下游工具。

## 错误、退出码与排查

两个脚本的约定一致：

| 退出码 | 含义 |
| --- | --- |
| 0 | 成功（输出文件已写入；`--help` 也是 0）。 |
| 1 | 可预期的输入/数据错误：错误信息打印到 stderr，以 `ERROR: ` 开头。 |
| 2 | `argparse` 参数用法错误（如缺少必选参数、未知选项）。 |

常见报错：

| 报错或现象 | 原因 | 处理 |
| --- | --- | --- |
| `--input 必须是 CODE=PATH`、`CODE 至少需要 2 个字符` | `--input` 格式或代码不合法 | 传 `代码=路径`，代码至少两字符。 |
| `CODE ... 的前两个字符相同` | 两个 `CODE` 的 `-b 2` 前缀冲突 | 换用前两位不同的代码，或拆分运行。 |
| `GFF3 文件不存在` | 路径错误 | 检查路径；含空格时加引号。 |
| `没找到 --feature-type 指定的特征类型` | 该 GFF 没有此 feature 类型 | 检查第 3 列的真实类型（`mRNA`/`transcript`/`gene` 等），用 `--feature-type` 指定。 |
| `没有 'ID' 属性对应的 ID` | 属性键不是 `ID` | 用 `--id-attribute` 指定实际键（如 `Name`）。 |
| `基因 ID 重复` / `在 ... 与其他输入中重复` | 同一 ID 在同一文件或跨输入出现多次 | 用 `--id-attribute`/`--strip-id-prefix` 对齐，或修正注释；不要把多个层（如 gene 与 mRNA）同时加入。 |
| `表头中没有 source 列` / `表头中没有 target 列` | 列名写错或文件不含表头 | 查看 TSV 第一行真实列名后重试。 |
| `没有生成任何 gene-gene 对` | 所有单元格为空或 `-`，或目标列选错 | 检查 TSV 数据和 `--target-col`。 |
| `有 N 个基因不在 GFF 中` | ID 体系不一致或漏了 `--strip-id-prefix` | 检查报错列出的示例 ID，修正 GFF 或 TSV；不要绕过 `--gff` 校验。 |
| `GFF 中没有读到 3 列格式的基因 ID` | `--gff` 指向的不是本脚本生成的 3 列 `.gff` | 使用 `make_mcscanx_gff.py` 生成的 `.gff`。 |

## 示例数据与预期输出

| 文件 | 内容 | 说明 |
| --- | --- | --- |
| `examples/data/source.gff3` | 3 条 mRNA 记录（`SRC_T1`、`SRC_T2`、`SRC_T3`） | 合成数据；第一条 `chr01` 对应 `CODE=Sr` |
| `examples/data/target.gff3` | 2 条 mRNA 记录（`TGT_T1`、`TGT_T2`） | 合成数据；`ctg1` 对应 `CODE=Tg` |
| `examples/data/orthologues/Orthologues_source.tsv` | 3 行 Orthogroup | 合成数据；演示一对多与多对一 |
| `examples/expected/pairs.gff` | 上述示例的预期 `.gff` | 5 行；可直接与运行结果比较 |
| `examples/expected/pairs.homology` | 上述示例的预期 `.homology` | 5 对；可直接与运行结果比较 |

`examples/out/` 是示例命令的运行输出目录，不会提交到版本库。

## 测试与可复现性

```bash
python -m unittest discover -s tests -v
```

- 测试只使用标准库和 `examples/` 中的合成数据；不需要网络或外部基因组文件；临时文件写到系统临时目录。
- 当前测试覆盖：`.gff` 的排序/前缀/多输入/自定义 feature type/ID 属性/前缀剥离/`--no-chrom-prefix`/各类校验错误；`.homology` 的笛卡尔积/通配符/跨文件去重/默认与显式目标列/`--gff` 校验/错误退出与临时文件清理；以及 README 中两条示例命令的端到端输出。
- GitHub Actions 在 Python 3.9、3.11、3.13 上运行同一测试命令，见 `.github/workflows/tests.yml`。
- 坐标系：`.gff` 第 3 列使用 GFF3 的 1-based `start`；`.homology` 是基因 ID 配对，不含坐标；`.gff` 和 `.homology` 的行分隔符均为 LF，文件内无表头。

## 已知限制

- 仅支持 GFF3（不支持 GFF2/GTF），不读取 `.gz` 压缩文件；GFF3 被整体读入内存后再排序输出。
- 不根据 `Parent` 关系从 gene 推导 transcript，也不自动合并同一基因的多个转录本；ID 重复会直接报错。
- 不做蛋白组 ID、OrthoFinder 列名与 GFF ID 之间的自动映射；需使用者通过 `--id-attribute`、`--strip-id-prefix` 或上游命名保持一致。
- 不生成对称的同源配对，不剔除基因与自身配对；需要时请在输入侧处理或另行过滤。
- 不对 `--no-chrom-prefix` 的结果做全局唯一性校验，使用前请自行确认原 seqid 在所有输入中不冲突。
- MCScanX_h 参数与同名输入文件的约定随版本可能不同；本仓库只保证两个输出文件的格式与文档描述一致。

## 引用

如果这些脚本对你的分析有帮助，请引用本仓库与原始方法论文：

- 本仓库（暂无 DOI，归档后会在 `CITATION.cff` 回填真实 DOI）：songwen. *orthofinder2mcscanx*. 2026. https://github.com/SinoDragunov/orthofinder2mcscanx
- Emms DM, Liu Y, Belcher L, Holmes J, Kelly S. OrthoFinder: improved phylogenetic orthology inference with enhanced accuracy and scalability. *Nature Methods*. 2026 Jul;23(7):1327-1333. doi:10.1038/s41592-026-03126-6. Epub 2026 Jun 9. Erratum in: *Nature Methods*. 2026 Oct;23(10):2110. doi:10.1038/s41592-026-03238-z. PMID: 42265210; PMCID: PMC13346109.
- Emms DM, Kelly S. OrthoFinder: phylogenetic orthology inference for comparative genomics. *Genome Biology*. 2019;20:238. doi:10.1186/s13059-019-1832-y
- Wang Y, Tang H, DeBarry JD, et al. MCScanX: a toolkit for detection and evolutionary analysis of gene synteny and collinearity. *Nucleic Acids Research*. 2012;40(7):e49. doi:10.1093/nar/gkr1293

机器可读引用信息见 [`CITATION.cff`](CITATION.cff)。

## 许可证

代码许可证：MIT，见 [`LICENSE`](LICENSE)。`examples/` 下的合成数据与测试数据随仓库以同一许可证提供。若你的 GFF3、OrthoFinder 结果来自第三方数据库或未发表基因组，请自行确认并遵守其原始许可证与使用条款；本仓库不包含任何真实基因组或受控数据。

## 贡献与问题

提交 issue 或 PR 前请阅读 [`CONTRIBUTING.md`](CONTRIBUTING.md)。报告问题时请附：最小复现命令、输入文件类型与版本、完整报错、操作系统与 Python 版本、期望结果与实际结果。修改参数、输出列或报错文字时需要同步更新中英文两个 README 的参数表/输出表与测试。

## 更新记录

见 [`CHANGELOG.md`](CHANGELOG.md)（按日期记录，不使用版本号）。英文版说明见 [`README.en.md`](README.en.md)。

- **2026-12-26**：首次公开两个脚本、参数与输出说明、合成示例数据、13 个标准库单元/集成测试、GitHub Actions 工作流。
