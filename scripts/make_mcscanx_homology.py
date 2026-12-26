#!/usr/bin/env python3
"""从 OrthoFinder 的 Orthologues/Orthogroups TSV 生成 MCScanX_h 所需的 .homology。

输出格式（制表符分隔，无表头）：
    gene_a<TAB>gene_b

对每一行 Orthogroup，取 source 列与 target 列的基因列表做笛卡尔积。
例如 source 有 2 个基因、target 有 10 个基因，输出 20 行。
"""

from __future__ import annotations

import argparse
import csv
import glob
import os
import sys


def expand_paths(patterns):
    paths = []
    seen = set()
    for pattern in patterns:
        matches = glob.glob(pattern)
        if not matches:
            if os.path.isfile(pattern):
                matches = [pattern]
            else:
                raise ValueError(f"找不到文件: {pattern}")
        for path in matches:
            if path not in seen and os.path.isfile(path):
                seen.add(path)
                paths.append(path)
    if not paths:
        raise ValueError("没有可读取的 Orthologue TSV")
    return paths


def parse_cell(value):
    if not value:
        return []
    genes = []
    for token in value.split(","):
        gene = token.strip()
        if gene and gene != "-":
            genes.append(gene)
    return genes


def read_gff_ids(path):
    ids = set()
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#"):
                if line.startswith("##FASTA"):
                    break
                continue
            fields = line.split("\t")
            if len(fields) >= 3:
                ids.add(fields[1])
    if not ids:
        raise ValueError(f"GFF 中没有读到 3 列格式的基因 ID: {path}")
    return ids


def main() -> int:
    parser = argparse.ArgumentParser(
        description="把 OrthoFinder Orthologues/Orthogroups TSV 转成 MCScanX_h 的 2 列 .homology"
    )
    parser.add_argument(
        "--orthologues",
        nargs="+",
        required=True,
        metavar="TSV",
        help="一个或多个 TSV 路径；支持通配符（建议给路径加引号）",
    )
    parser.add_argument(
        "--source-col",
        required=True,
        help="source 列名，例如 banana_pep_20260718",
    )
    parser.add_argument(
        "--target-col",
        default=None,
        help="可选：显式指定 target 列名；不给则使用除 Orthogroup/source 外的所有列",
    )
    parser.add_argument("--output", "-o", required=True, help="输出的 .homology 路径")
    parser.add_argument(
        "--gff",
        default=None,
        help="可选：用生成的 3 列 .gff 校验所有基因 ID；有缺失就报错并删除临时输出",
    )
    args = parser.parse_args()

    out_path = os.path.abspath(args.output)
    temp_path = out_path + ".tmp"

    try:
        gff_ids = read_gff_ids(args.gff) if args.gff else None
        tsv_paths = expand_paths(args.orthologues)
        os.makedirs(os.path.dirname(out_path), exist_ok=True)

        seen_pairs = set()
        missing_genes = set()
        file_stats = []

        with open(temp_path, "w", encoding="utf-8", newline="\n") as out_handle:
            for path in tsv_paths:
                with open(path, "r", encoding="utf-8-sig", newline="") as in_handle:
                    reader = csv.DictReader(in_handle, delimiter="\t")
                    if not reader.fieldnames:
                        raise ValueError(f"TSV 没有表头: {path}")
                    if args.source_col not in reader.fieldnames:
                        raise ValueError(
                            f"{path}: 表头中没有 source 列 {args.source_col!r}；"
                            f"实际列: {reader.fieldnames}"
                        )

                    if args.target_col:
                        if args.target_col not in reader.fieldnames:
                            raise ValueError(
                                f"{path}: 表头中没有 target 列 {args.target_col!r}；"
                                f"实际列: {reader.fieldnames}"
                            )
                        target_cols = [args.target_col]
                    else:
                        target_cols = [
                            c for c in reader.fieldnames
                            if c not in ("Orthogroup", args.source_col)
                        ]
                    if not target_cols:
                        raise ValueError(f"{path}: 找不到 target 列")

                    pairs_before = len(seen_pairs)
                    for row in reader:
                        source_genes = parse_cell(row.get(args.source_col))
                        for target_col in target_cols:
                            target_genes = parse_cell(row.get(target_col))
                            for source_gene in source_genes:
                                for target_gene in target_genes:
                                    pair = (source_gene, target_gene)
                                    if pair in seen_pairs:
                                        continue
                                    seen_pairs.add(pair)
                                    out_handle.write(f"{source_gene}\t{target_gene}\n")
                                    if gff_ids is not None:
                                        if source_gene not in gff_ids:
                                            missing_genes.add(source_gene)
                                        if target_gene not in gff_ids:
                                            missing_genes.add(target_gene)
                    file_stats.append((path, target_cols, len(seen_pairs) - pairs_before))

        if not seen_pairs:
            raise ValueError("没有生成任何 gene-gene 对；请检查表头和空单元格")
        if missing_genes:
            os.remove(temp_path)
            sample = sorted(missing_genes)[:10]
            raise ValueError(
                f"有 {len(missing_genes)} 个基因不在 GFF 中，例如: {sample}；"
                "请检查 GFF 与 TSV 的 ID 是否一致"
            )

        os.replace(temp_path, out_path)
        for path, target_cols, count in file_stats:
            print(f"[input] {path}: targets={target_cols}, 新增 {count} 对")
        print(f"[ok] 写入 {len(seen_pairs)} 对 -> {out_path}")
        if gff_ids is not None:
            print(f"[ok] 已用 GFF 校验 {len(seen_pairs) * 2} 个基因引用")
        return 0
    except (ValueError, OSError, csv.Error) as exc:
        if os.path.exists(temp_path):
            try:
                os.remove(temp_path)
            except OSError:
                pass
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
