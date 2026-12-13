# SPDX-License-Identifier: Apache-2.0
"""从仓库外启动命令行，检查随仓库提供的模拟场景。"""

from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ENTRY = Path(__file__).resolve().parents[1] / "design_cycle.py"
CASES = {
    "shift": "沿预测提示搜索",
    "split": "改变局部摆位",
    "keep": "在当前骨架继续采样",
}


def run_demo(*args):
    with tempfile.TemporaryDirectory() as cwd:
        return subprocess.run(
            [sys.executable, "-B", "-X", "utf8", str(ENTRY), *args],
            capture_output=True, text=True, encoding="utf-8", cwd=cwd, timeout=30,
        )


class DemoTest(unittest.TestCase):
    def output(self, *args):
        result = run_demo(*args)
        self.assertEqual(result.returncode, 0, result.stderr)
        return result.stdout

    def test_default_is_shift(self):
        self.assertEqual(self.output(), self.output("--scenario", "shift"))

    def test_decisions(self):
        for case, expected in CASES.items():
            with self.subTest(case=case):
                out = self.output("--scenario", case)
                self.assertIn("模拟输入", out)
                self.assertIn("摆位决策 · " + expected, out)
                self.assertIn("路线 A 选 ", out)
                self.assertIn("路线 B 选 ", out)
                self.assertIn("直接父本", out)
                self.assertIn("骨架来源", out)

    def test_cases_are_independent(self):
        separate = "".join(self.output("--scenario", case) for case in CASES)
        self.assertEqual(self.output("--scenario", "all"), separate)

    def test_invalid_input(self):
        result = run_demo("--scenario", "unknown")
        self.assertEqual(result.returncode, 2)
        self.assertNotIn("Traceback", result.stderr)


if __name__ == "__main__":
    unittest.main()
