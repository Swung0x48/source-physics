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

    def test_multiline_spill_and_member_load(self):
        source = ("const IVP_U_Float80 v = fp.multiply(\n"
                  "    fp.load(p->speed.k[i]), fp.load(fp.store_float(x)));\n")
        self.assertEqual("".join(preview(source)),
                         "const IVP_Evaluation::Value v = fp(p->speed.k[i]) * fp(fp.store_float(x));\n")

    def test_only_ordered_strict_comparisons(self):
        for relation, op in (("GREATER", ">"), ("LESS", "<")):
            source = f"return fp.compare(x, fp.load(0.0)) == IVP_X87_Arithmetic::{relation};"
            self.assertEqual("".join(preview(source)), f"return x {op} fp(0.0);")
        for source in ("return fp.compare(x, y) != IVP_X87_Arithmetic::LESS;",
                       "return fp.compare(x, y) == IVP_X87_Arithmetic::UNORDERED;",
                       "x = fp.multiply(fp.store_float(y), z);",
                       "x = fp.load(fp.add(a, b));", "x = fp.add(fp.load(a),\n    p->next());"):
            self.assertEqual("".join(preview(source)), source)

    def test_skip_non_code(self):
        stmt = "x = fp.load(a);\n"
        for prefix in ("/*\n" + stmt + "*/\n", '#define CALL \\\n' + stmt,
                       'R"tag(\n' + stmt + ')tag";\n', "// " + stmt, stmt.rstrip() + " // keep\n"):
            self.assertEqual("".join(preview(prefix + stmt)), prefix + "x = fp(a);\n")


if __name__ == "__main__":
    unittest.main()
