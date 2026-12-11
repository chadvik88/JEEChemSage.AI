import ast
import unittest
from pathlib import Path


class TrainScriptTests(unittest.TestCase):
    def test_csv_read_is_not_at_import_time(self):
        tree = ast.parse(Path("train_model.py").read_text())
        for node in tree.body:
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.If, ast.Import, ast.ImportFrom)):
                continue
            for sub in ast.walk(node):
                if isinstance(sub, ast.Attribute) and sub.attr == "read_csv":
                    self.fail("read_csv runs at import time")


if __name__ == "__main__":
    unittest.main()
