import unittest

from migrate_expressions import preview


class ExpressionTest(unittest.TestCase):
    def test_keep_grouping_and_store(self):
        source = "return fp.store_double(fp.divide(fp.load(-a), fp.subtract(b, fp.load(c[i]))));\r\n"
        self.assertEqual("".join(preview(source)), "return fp.store_double((fp(-a) / (b - fp(c[i]))));\r\n")

    def test_skip_whole_statement(self):
        for operand in ("x++", "*p--", "a[i++]", "foo()", "fp.compare(a, b)", "fp.load(x.value)"):
            source = f"sum = fp.add(fp.load(x), {operand});\n"
            self.assertEqual("".join(preview(source)), source)

    def test_skip_non_code(self):
        stmt = "x = fp.load(a);\n"
        for prefix in ("/*\n" + stmt + "*/\n", '#define CALL \\\n' + stmt,
                       'R"tag(\n' + stmt + ')tag";\n', "// " + stmt, stmt.rstrip() + " // keep\n"):
            self.assertEqual("".join(preview(prefix + stmt)), prefix + "x = fp(a);\n")


if __name__ == "__main__":
    unittest.main()
