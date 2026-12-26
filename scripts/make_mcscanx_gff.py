#!/usr/bin/env python3
"""从 GFF3 生成 MCScanX_h 所需的 3 列 .gff 文件。

输出格式（制表符分隔，无表头）：
    chromosome_id<TAB>gene_id<TAB>start

每个输入写成 CODE=PATH。CODE 至少 2 个字符，且所有 CODE 的前两个字符必须唯一；
输出染色体 ID 为 CODE_<原染色体ID>。例如 CODE=A1 时 chr01 -> A1_chr01。

默认读取 mRNA 行的 ID 属性；如果目标 GFF3 使用 transcript 或 gene 行，请用
--feature-type 指定。基因 ID 必须与 OrthoFinder/TSV 中的 ID 一致。
"""

from __future__ import annotations

import argparse
import os
import re
import sys
from urllib.parse import unquote


def parse_attributes(text: str) -> dict:
    attrs = {}
    for item in text.strip().strip(";").split(";"):
        if "=" not in item:
            continue
        key, value = item.split("=", 1)
        attrs[key.strip()] = unquote(value.strip())
    return attrs


def parse_specs(items):
    specs = []
    used_prefixes = {}
    for item in items:
        if "=" not in item:
            raise ValueError(f"--input 必须是 CODE=PATH，当前为: {item!r}")
        code, path = item.split("=", 1)
        code = code.strip()
        path = path.strip()
        if len(code) < 2:
            raise ValueError(f"CODE 至少需要 2 个字符: {code!r}")
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", code):
            raise ValueError(f"CODE 只能包含字母、数字、下划线、点和连字符: {code!r}")
        if not os.path.isfile(path):
            raise ValueError(f"GFF3 文件不存在: {path}")
        prefix = code[:2]
        if prefix in used_prefixes:
            raise ValueError(
                f"CODE {code!r} 与 {used_prefixes[prefix]!r} 的前两个字符相同 "
                f"({prefix!r})；MCScanX_h -b 2 无法区分它们"
            )
        used_prefixes[prefix] = code
        specs.append((code, path))
    return specs


def read_gff(path, code, feature_types, id_attr, strip_prefix, no_chrom_prefix):
    rows = []
    seen_ids = set()
    matched_features = 0
    parsed_ids = 0

    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for lineno, line in enumerate(handle, 1):
            line = line.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue

            fields = line.split("\t")
            if len(fields) < 9:
                continue

            seqid, _source, feature_type, start, _end, _score, _strand, _phase, attr_text = fields[:9]
            if feature_type not in feature_types:
                continue

            matched_features += 1
            try:
                start_i = int(start)
            except ValueError as exc:
                raise ValueError(f"{path}:{lineno}: start 不是整数: {start!r}") from exc

            attrs = parse_attributes(attr_text)
            gene_id = attrs.get(id_attr)
            if not gene_id:
                continue
            if strip_prefix and gene_id.startswith(strip_prefix):
                gene_id = gene_id[len(strip_prefix):]
            if not gene_id:
                continue

            parsed_ids += 1
            if gene_id in seen_ids:
                raise ValueError(f"{path}:{lineno}: 基因 ID 重复: {gene_id!r}")
            seen_ids.add(gene_id)

            chrom = seqid if no_chrom_prefix else f"{code}_{seqid}"
            rows.append((chrom, gene_id, start_i))

    if matched_features == 0:
        raise ValueError(
            f"{path}: 没找到 --feature-type 指定的特征类型 {sorted(feature_types)}"
        )
    if parsed_ids == 0:
        raise ValueError(
            f"{path}: 找到 {matched_features} 个特征行，但没有 {id_attr!r} 属性对应的 ID"
        )
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(
        description="把 GFF3 转成 MCScanX_h 所需的 3 列 .gff（无表头）"
    )
    parser.add_argument(
        "--input",
        action="append",
        required=True,
        metavar="CODE=GFF3",
        help="可重复：单倍型代码=GFF3 路径。代码前两位必须唯一",
    )
    parser.add_argument("--output", "-o", required=True, help="输出的 .gff 路径")
    parser.add_argument(
        "--feature-type",
        default="mRNA",
        help="纳入的特征类型；可逗号分隔多个，默认 mRNA",
    )
    parser.add_argument(
        "--id-attribute",
        default="ID",
        help="从哪个 GFF3 属性取基因 ID，默认 ID；NCBI GFF 可尝试 Name",
    )
    parser.add_argument(
        "--strip-id-prefix",
        default="",
        help="可选：去掉基因 ID 的这个前缀（例如 rna-）",
    )
    parser.add_argument(
        "--no-chrom-prefix",
        action="store_true",
        help="不把 CODE_ 加到染色体 ID 前（适用于 GFF 的染色体名已经全局唯一的情况）",
    )
    args = parser.parse_args()

    try:
        specs = parse_specs(args.input)
        feature_types = {x.strip() for x in args.feature_type.split(",") if x.strip()}
        if not feature_types:
            raise ValueError("--feature-type 不能为空")

        all_rows = []
        seen_genes = {}
        per_input = []
        for code, path in specs:
            rows = read_gff(
                path=path,
                code=code,
                feature_types=feature_types,
                id_attr=args.id_attribute,
                strip_prefix=args.strip_id_prefix,
                no_chrom_prefix=args.no_chrom_prefix,
            )
            for chrom, gene_id, start in rows:
                if gene_id in seen_genes:
                    raise ValueError(
                        f"基因 ID {gene_id!r} 在 {path} 与其他输入中重复；"
                        "请先用 --id-attribute/--strip-id-prefix 对齐 ID，或修正上游命名"
                    )
                seen_genes[gene_id] = path
            all_rows.extend(rows)
            per_input.append((code, path, len(rows)))

        chrom_order = {}
        for chrom, _gene_id, _start in all_rows:
            chrom_order.setdefault(chrom, len(chrom_order))
        all_rows.sort(key=lambda row: (chrom_order[row[0]], row[2], row[1]))

        out_path = os.path.abspath(args.output)
        os.makedirs(os.path.dirname(out_path), exist_ok=True)
        with open(out_path, "w", encoding="utf-8", newline="\n") as handle:
            for chrom, gene_id, start in all_rows:
                handle.write(f"{chrom}\t{gene_id}\t{start}\n")

        for code, path, count in per_input:
            print(f"[input] {code}: {path}: {count} 行")
        print(f"[ok] 写入 {len(all_rows)} 行 -> {out_path}")
        return 0
    except (ValueError, OSError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
