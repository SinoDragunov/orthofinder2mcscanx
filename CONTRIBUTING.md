# 贡献指南

## 开发环境

```bash
git clone https://github.com/SinoDragunov/orthofinder2mcscanx.git
cd orthofinder2mcscanx
python -m unittest discover -s tests -v
```

要求：Python >= 3.9；两个脚本只使用标准库，不需要额外安装依赖。

## 运行测试

```bash
python -m unittest discover -s tests -v
```

提交前必须通过全部测试；新增行为要新增测试，修复问题要先补一个能复现问题的测试。测试通过子进程调用脚本，不依赖本机路径或网络。

## 代码与文档约定

- 保持脚本可独立运行、只依赖标准库；不要引入未在 README 声明的依赖。
- 输出格式（列、分隔符、无表头、坐标约定）与报错文字视为接口；变更时需要同步更新中英文两个 README（`README.md`、`README.en.md`）的参数表、输出表、错误排查表、CHANGELOG 与测试。
- 错误信息写清"哪个文件、哪一行/哪个值、怎么修"。
- 示例数据必须是合成数据；不要提交真实基因组、受控数据、未发表结果、密钥或 `.env` 文件。
- 输出文件路径与输入文件路径都不要硬编码本机绝对路径。

## 提交与 Pull Request

- 一个 PR 只解决一件事。
- 写清动机、实现方式、测试结果与兼容性影响。
- 参数、输出列或行为变化时请附带前后对比。

## 报告问题

请附：最小复现命令、输入文件类型与版本、完整报错、操作系统与 Python 版本、期望结果与实际结果。
