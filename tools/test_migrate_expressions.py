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
                         "const IVP_Evaluation::Value v = fp(p->speed.k[i]) * fp.spill_float(x);\n")

    def test_point_and_transcendental_calls(self):
        for source, expected in (
            ("fp.load(fp.store_double(p->quad_length_extended(fp)))", "fp.spill_double(fp.quad_length(p))"),
            ("a->dot_product_extended(fp, b)", "fp.dot_product(a, b)"),
            ("core->v.dot_product_extended(fp, &p[i])", "fp.dot_product(&core->v, &p[i])"),
            ("fp.multiply(p.real_length_extended(fp), x)", "fp.real_length(&p) * x"),
            ("fp.cosine(fp.square_root(fp.load(x)))", "fp.cosine(fp.square_root(fp(x)))"),
            ("fp.exponential(fp.negate(x))", "fp.exponential(-x)"),
            ("fp.negate(fp.add(a, b))", "-(a + b)"),
            ("fp.negate(fp.negate(x))", "-(-x)"),
            ("fp.arctangent(y, fp.load(1.0))", "fp.arctangent(y, fp(1.0))"),
            ("fp.exponential(fp.log2_multiply(x, fp.natural_logarithm_of_two()))",
             "fp.exponential(fp.logarithm(x))"),
        ):
            self.assertEqual("".join(preview(f"v = {source};")), f"v = {expected};")

    def test_keep_foreign_context_flags_and_rounding(self):
        for expr in ("p.dot_product_extended(other, q)", "p[i++].quad_length_extended(fp)",
                     "fp.log2_multiply(fp.load(x), y)", "fp.cosine(fp.load(x), &flag)",
                     "fp.round_integer(fp.load(x))", "fp.load(fp.return_float(x))"):
            source = f"v = {expr};"
            self.assertEqual("".join(preview(source)), source)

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
