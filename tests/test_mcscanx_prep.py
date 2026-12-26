"""标准库 unittest：通过子进程验证两个脚本的 CLI 行为与输出。"""

from __future__ import annotations

import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
GFF_SCRIPT = ROOT / "scripts" / "make_mcscanx_gff.py"
HOM_SCRIPT = ROOT / "scripts" / "make_mcscanx_homology.py"

ENV = os.environ.copy()
ENV["PYTHONIOENCODING"] = "utf-8"
ENV["PYTHONUTF8"] = "1"

BASE_GFF = """##gff-version 3
chr1\tsrc\tgene\t100\t200\t.\t+\t.\tID=g1
chr1\tsrc\tmRNA\t100\t200\t.\t+\t.\tID=t1;Parent=g1
chr1\tsrc\tmRNA\t80\t120\t.\t+\t.\tID=t0;Parent=g3
chr2\tsrc\tmRNA\t50\t120\t.\t-\t.\tID=t2;Parent=g2
"""


def run_script(script: Path, *args):
    return subprocess.run(
        [sys.executable, str(script), *[str(a) for a in args]],
        cwd=str(ROOT),
        capture_output=True,
        text=True,
        encoding="utf-8",
        env=ENV,
    )


class TestScripts(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)
        self.addCleanup(self._tmp.cleanup)

    def write(self, name: str, text: str) -> Path:
        path = self.tmp / name
        path.parent.mkdir(parents=True, exist_ok=True)
        with open(path, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(text)
        return path

    # ----- shared ---------------------------------------------------------
    def test_help_exits_zero(self):
        for script in (GFF_SCRIPT, HOM_SCRIPT):
            with self.subTest(script=script.name):
                res = run_script(script, "--help")
                self.assertEqual(res.returncode, 0)
                self.assertIn("usage", (res.stdout + res.stderr).lower())

    # ----- make_mcscanx_gff.py --------------------------------------------
    def test_gff_basic_sorting_prefix_and_nested_output(self):
        src = self.write("source.gff3", BASE_GFF)
        out = self.tmp / "nested" / "dir" / "pairs.gff"
        res = run_script(GFF_SCRIPT, "--input", f"Sr={src}", "--output", out)
        self.assertEqual(res.returncode, 0, msg=res.stderr)
        self.assertEqual(
            out.read_text(encoding="utf-8"),
            "Sr_chr1\tt0\t80\nSr_chr1\tt1\t100\nSr_chr2\tt2\t50\n",
        )
        self.assertIn("[ok] 写入 3 行", res.stdout)

    def test_gff_custom_feature_id_attr_strip_and_no_chrom_prefix(self):
        src = self.write(
            "custom.gff3",
            "##gff-version 3\n"
            "scaffold_1\tsrc\ttranscript\t500\t700\t.\t+\t.\tName=rna%2DT1;Parent=g1\n"
            "scaffold_2\tsrc\ttranscript\t300\t400\t.\t+\t.\tName=rna-T2;Parent=g2\n",
        )
        out = self.tmp / "out.gff"
        res = run_script(
            GFF_SCRIPT,
            "--input", f"h1={src}",
            "--output", out,
            "--feature-type", "transcript",
            "--id-attribute", "Name",
            "--strip-id-prefix", "rna-",
            "--no-chrom-prefix",
        )
        self.assertEqual(res.returncode, 0, msg=res.stderr)
        self.assertEqual(
            out.read_text(encoding="utf-8"),
            "scaffold_1\tT1\t500\nscaffold_2\tT2\t300\n",
        )

    def test_gff_multiple_inputs_and_comma_feature_types(self):
        a = self.write(
            "a.gff3",
            "##gff-version 3\n"
            "chrA\tsrc\tmRNA\t10\t20\t.\t+\t.\tID=a_t1\n"
            "chrA\tsrc\tncRNA\t30\t40\t.\t+\t.\tID=a_n1\n",
        )
        b = self.write(
            "b.gff3",
            "##gff-version 3\nchrB\tsrc\tmRNA\t5\t15\t.\t+\t.\tID=b_t1\n",
        )
        out = self.tmp / "out.gff"
        res = run_script(
            GFF_SCRIPT,
            "--input", f"A1={a}",
            "--input", f"B2={b}",
            "--feature-type", "mRNA, ncRNA",
            "--output", out,
        )
        self.assertEqual(res.returncode, 0, msg=res.stderr)
        self.assertEqual(
            out.read_text(encoding="utf-8"),
            "A1_chrA\ta_t1\t10\nA1_chrA\ta_n1\t30\nB2_chrB\tb_t1\t5\n",
        )
        self.assertIn("[input] A1", res.stdout)
        self.assertIn("[input] B2", res.stdout)

    def test_gff_rejects_invalid_inputs(self):
        src = self.write("source.gff3", BASE_GFF)
        out = self.tmp / "out.gff"
        cases = [
            ("no_equals", ["--input", str(src)], "CODE=PATH"),
            ("short_code", ["--input", f"A={src}"], "至少需要 2 个字符"),
            ("bad_chars", ["--input", f"A@={src}"], "只能包含"),
            ("missing_file", ["--input", f"Sr={self.tmp / 'missing.gff3'}"], "GFF3 文件不存在"),
            ("empty_feature_type", ["--input", f"Sr={src}", "--feature-type", ","], "--feature-type 不能为空"),
        ]
        for name, extra, expected in cases:
            with self.subTest(case=name):
                res = run_script(GFF_SCRIPT, *extra, "--output", out)
                self.assertEqual(res.returncode, 1, msg=res.stderr)
                self.assertIn(expected, res.stderr)
                self.assertTrue(res.stderr.startswith("ERROR: "))

    def test_gff_rejects_duplicate_prefix(self):
        a = self.write("a.gff3", "##gff-version 3\nchr1\tsrc\tmRNA\t10\t20\t.\t+\t.\tID=a1\n")
        b = self.write("b.gff3", "##gff-version 3\nchr1\tsrc\tmRNA\t10\t20\t.\t+\t.\tID=b1\n")
        out = self.tmp / "out.gff"
        res = run_script(
            GFF_SCRIPT,
            "--input", f"A1={a}",
            "--input", f"A12={b}",
            "--output", out,
        )
        self.assertEqual(res.returncode, 1)
        self.assertIn("前两个字符相同", res.stderr)

    def test_gff_rejects_duplicate_gene_ids(self):
        same = self.write(
            "same.gff3",
            "##gff-version 3\n"
            "chr1\tsrc\tmRNA\t10\t20\t.\t+\t.\tID=t1\n"
            "chr1\tsrc\tmRNA\t30\t40\t.\t+\t.\tID=t1\n",
        )
        out = self.tmp / "out.gff"
        res = run_script(GFF_SCRIPT, "--input", f"Sr={same}", "--output", out)
        self.assertEqual(res.returncode, 1)
        self.assertIn("基因 ID 重复", res.stderr)

        a = self.write("a.gff3", "##gff-version 3\nchr1\tsrc\tmRNA\t10\t20\t.\t+\t.\tID=dup\n")
        b = self.write("b.gff3", "##gff-version 3\nchr1\tsrc\tmRNA\t10\t20\t.\t+\t.\tID=dup\n")
        res2 = run_script(
            GFF_SCRIPT,
            "--input", f"A1={a}",
            "--input", f"B2={b}",
            "--output", out,
        )
        self.assertEqual(res2.returncode, 1)
        self.assertIn("与其他输入中重复", res2.stderr)

    def test_gff_missing_feature_type_and_missing_id_attribute(self):
        src = self.write(
            "mrna_only.gff3",
            "##gff-version 3\nchr1\tsrc\tmRNA\t10\t20\t.\t+\t.\tID=t1\n",
        )
        out = self.tmp / "out.gff"
        res = run_script(GFF_SCRIPT, "--input", f"Sr={src}", "--feature-type", "gene", "--output", out)
        self.assertEqual(res.returncode, 1)
        self.assertIn("没找到 --feature-type", res.stderr)

        no_id = self.write(
            "no_id.gff3",
            "##gff-version 3\nchr1\tsrc\tmRNA\t10\t20\t.\t+\t.\tParent=g1\n",
        )
        res2 = run_script(GFF_SCRIPT, "--input", f"Sr={no_id}", "--output", out)
        self.assertEqual(res2.returncode, 1)
        self.assertIn("没有 'ID' 属性", res2.stderr)

    # ----- make_mcscanx_homology.py ---------------------------------------
    def test_homology_basic_cartesian_dedupe_and_glob(self):
        orth = self.tmp / "orthologues"
        f1 = self.write(
            "orthologues/Orthologues_a.tsv",
            "Orthogroup\tsource_pep\ttarget_pep\n"
            "OG1\tsa1,sa2\tta1,ta2\n"
            "OG2\tsa1\t-\n"
            "OG3\tsa3\t\n",
        )
        f2 = self.write(
            "orthologues/Orthologues_b.tsv",
            "Orthogroup\tsource_pep\ttarget_pep\n"
            "OG4\tsa1\tta1\n"
            "OG5\tsa3\tta3\n",
        )
        expected_lines = [
            "sa1\tta1",
            "sa1\tta2",
            "sa2\tta1",
            "sa2\tta2",
            "sa3\tta3",
        ]
        expected = "\n".join(expected_lines) + "\n"

        # glob（单次运行可能跨文件顺序不固定，先比较集合）
        out_glob = self.tmp / "glob.homology"
        res_glob = run_script(
            HOM_SCRIPT,
            "--orthologues", str(orth / "*.tsv"),
            "--source-col", "source_pep",
            "--target-col", "target_pep",
            "--output", out_glob,
        )
        self.assertEqual(res_glob.returncode, 0, msg=res_glob.stderr)
        lines = out_glob.read_text(encoding="utf-8").splitlines()
        self.assertEqual(len(lines), 5)
        self.assertEqual(set(lines), set(expected_lines))

        # 显式按 file1 + file2 顺序：精确检查笛卡尔积与跨文件去重
        out = self.tmp / "out.homology"
        res = run_script(
            HOM_SCRIPT,
            "--orthologues", str(f1), str(f2),
            "--source-col", "source_pep",
            "--target-col", "target_pep",
            "--output", out,
        )
        self.assertEqual(res.returncode, 0, msg=res.stderr)
        self.assertEqual(out.read_text(encoding="utf-8"), expected)
        self.assertIn("[ok] 写入 5 对", res.stdout)

    def test_homology_default_target_columns(self):
        tsv = self.write(
            "multi.tsv",
            "Orthogroup\tsource_pep\ttgtA\ttgtB\n"
            "OG1\tsa1\tta1\ttb1,tb2\n",
        )
        out = self.tmp / "out.homology"
        res = run_script(
            HOM_SCRIPT,
            "--orthologues", str(tsv),
            "--source-col", "source_pep",
            "--output", out,
        )
        self.assertEqual(res.returncode, 0, msg=res.stderr)
        self.assertEqual(
            out.read_text(encoding="utf-8"),
            "sa1\tta1\nsa1\ttb1\nsa1\ttb2\n",
        )
        self.assertIn("targets=['tgtA', 'tgtB']", res.stdout)

    def test_homology_gff_validation_success_missing_and_preserves_output(self):
        gff = self.write(
            "pairs.gff",
            "chr1\tsa1\t100\n"
            "chr1\tsa2\t200\n"
            "chr1\tta1\t300\n"
            "chr1\tta2\t400\n",
        )
        good = self.write(
            "good.tsv",
            "Orthogroup\tsource_pep\ttarget_pep\n"
            "OG1\tsa1,sa2\tta1,ta2\n",
        )
        out = self.tmp / "out.homology"
        res = run_script(
            HOM_SCRIPT,
            "--orthologues", str(good),
            "--source-col", "source_pep",
            "--target-col", "target_pep",
            "--gff", str(gff),
            "--output", out,
        )
        self.assertEqual(res.returncode, 0, msg=res.stderr)
        self.assertEqual(out.read_text(encoding="utf-8").splitlines(), [
            "sa1\tta1", "sa1\tta2", "sa2\tta1", "sa2\tta2",
        ])
        self.assertIn("已用 GFF 校验 8 个基因引用", res.stdout)

        bad = self.write(
            "bad.tsv",
            "Orthogroup\tsource_pep\ttarget_pep\n"
            "OG1\tsa1\tta_missing\n",
        )
        out_fail = self.tmp / "fail.homology"
        res_fail = run_script(
            HOM_SCRIPT,
            "--orthologues", str(bad),
            "--source-col", "source_pep",
            "--target-col", "target_pep",
            "--gff", str(gff),
            "--output", out_fail,
        )
        self.assertEqual(res_fail.returncode, 1)
        self.assertIn("不在 GFF 中", res_fail.stderr)
        self.assertFalse(out_fail.exists())
        self.assertFalse(Path(str(out_fail) + ".tmp").exists())

        # 已存在的输出在失败时保留原内容
        old = self.write("old.homology", "OLD\n")
        res_old = run_script(
            HOM_SCRIPT,
            "--orthologues", str(bad),
            "--source-col", "source_pep",
            "--target-col", "target_pep",
            "--gff", str(gff),
            "--output", old,
        )
        self.assertEqual(res_old.returncode, 1)
        self.assertEqual(old.read_text(encoding="utf-8"), "OLD\n")
        self.assertFalse(Path(str(old) + ".tmp").exists())

        # 空 GFF（只有注释）
        empty_gff = self.write("empty.gff", "##gff-version 3\n# comment\n")
        res_empty = run_script(
            HOM_SCRIPT,
            "--orthologues", str(good),
            "--source-col", "source_pep",
            "--target-col", "target_pep",
            "--gff", str(empty_gff),
            "--output", self.tmp / "empty_check.homology",
        )
        self.assertEqual(res_empty.returncode, 1)
        self.assertIn("GFF 中没有读到 3 列格式的基因 ID", res_empty.stderr)

    def test_homology_errors(self):
        cases = []
        no_source = self.write(
            "no_source.tsv",
            "Orthogroup\ttarget_pep\nOG1\tta1\n",
        )
        cases.append((
            "missing_source_col",
            ["--orthologues", str(no_source), "--source-col", "source_pep", "--target-col", "target_pep"],
            "表头中没有 source 列",
        ))
        normal = self.write(
            "normal.tsv",
            "Orthogroup\tsource_pep\ttarget_pep\nOG1\tsa1\tta1\n",
        )
        cases.append((
            "missing_target_col",
            ["--orthologues", str(normal), "--source-col", "source_pep", "--target-col", "nope"],
            "表头中没有 target 列",
        ))
        only_source = self.write(
            "only_source.tsv",
            "Orthogroup\tsource_pep\nOG1\tsa1\n",
        )
        cases.append((
            "no_target_cols",
            ["--orthologues", str(only_source), "--source-col", "source_pep"],
            "找不到 target 列",
        ))
        empty_cells = self.write(
            "empty_cells.tsv",
            "Orthogroup\tsource_pep\ttarget_pep\nOG1\tsa1\t-\n",
        )
        cases.append((
            "no_pairs",
            ["--orthologues", str(empty_cells), "--source-col", "source_pep", "--target-col", "target_pep"],
            "没有生成任何 gene-gene 对",
        ))
        no_header = self.write("no_header.tsv", "")
        cases.append((
            "no_header",
            ["--orthologues", str(no_header), "--source-col", "source_pep", "--target-col", "target_pep"],
            "TSV 没有表头",
        ))
        cases.append((
            "missing_file",
            ["--orthologues", str(self.tmp / "nope_*.tsv"), "--source-col", "source_pep", "--target-col", "target_pep"],
            "找不到文件",
        ))

        for name, extra, expected in cases:
            with self.subTest(case=name):
                out = self.tmp / f"{name}.homology"
                res = run_script(HOM_SCRIPT, *extra, "--output", out)
                self.assertEqual(res.returncode, 1, msg=res.stderr)
                self.assertIn(expected, res.stderr)
                self.assertFalse(out.exists())
                self.assertFalse(Path(str(out) + ".tmp").exists())

    # ----- end-to-end example ---------------------------------------------
    def test_examples_demo_matches_expected_outputs(self):
        demo = self.tmp / "demo"
        gff_out = demo / "pairs.gff"
        hom_out = demo / "pairs.homology"
        data = ROOT / "examples" / "data"

        res1 = run_script(
            GFF_SCRIPT,
            "--input", f"Sr={data / 'source.gff3'}",
            "--input", f"Tg={data / 'target.gff3'}",
            "--output", gff_out,
        )
        self.assertEqual(res1.returncode, 0, msg=res1.stderr)
        self.assertEqual(
            gff_out.read_text(encoding="utf-8"),
            (ROOT / "examples" / "expected" / "pairs.gff").read_text(encoding="utf-8"),
        )

        res2 = run_script(
            HOM_SCRIPT,
            "--orthologues", str(data / "orthologues" / "*.tsv"),
            "--source-col", "source_pep",
            "--target-col", "target_pep",
            "--gff", gff_out,
            "--output", hom_out,
        )
        self.assertEqual(res2.returncode, 0, msg=res2.stderr)
        self.assertEqual(
            hom_out.read_text(encoding="utf-8"),
            (ROOT / "examples" / "expected" / "pairs.homology").read_text(encoding="utf-8"),
        )


if __name__ == "__main__":
    unittest.main()
