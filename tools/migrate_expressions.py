"""Preview IVP expression migrations for scalar and point operations.

Run on one or more source files. The unified diff is for review. Select the
evaluation scope, storage types and platform branches separately.
"""
import argparse
import difflib
from pathlib import Path
import re
import sys

OPS = {"add": "+", "subtract": "-", "multiply": "*", "divide": "/"}
CALL = re.compile(r"\bfp\.(load|add|subtract|multiply|divide|absolute|compare|"
                  r"square_root|cosine|exponential|arctangent|log2_multiply|negate|"
                  r"store_float|store_double|return_float|return_double)\(")
ACCESS = r"[A-Za-z_]\w*(?:(?:->|\.)\w+|\[\w+(?: [+-] \d+)?\])*"
POINT = re.compile(rf"({ACCESS})(->|\.)(?:(quad_length|real_length)_extended\(fp\)"
                   rf"|dot_product_extended\(fp, (&?{ACCESS})\))")
ATOM = re.compile(rf"-?(?:{ACCESS}|\d+(?:\.\d*)?(?:[eE][+-]?\d+)?f?)")
PREFIX = re.compile(rf"\s*(?:return\s+|(?:(?:const\s+)?(?:IVP_U_Float80|IVP_DOUBLE|IVP_FLOAT|bool)\s+)?"
                    rf"{ACCESS}\s*=\s*)")
RELATION = re.compile(r"\s*==\s*IVP_X87_Arithmetic::(LESS|GREATER)\b")
ORDERED = re.compile(r"(ivp_point_dot|ivp_point_square|ivp_matrix_projection)<"
                     r"(?:(true|false), )?([012], [012], [012])>\(fp, ([^()]+?)\)")
ISQRT = re.compile(rf"IVP_Fast_Math::isqrt_extended\(fp, (?:double\(({ACCESS})\)|({ACCESS})), ([0-3])\)")
CROSS = re.compile(rf"(\s*)ivp_point_cross\(fp, ({ACCESS}), ({ACCESS}), (\w+)\);(\s*)")
VECTOR = re.compile(r"(\s*)IVP_U_Float80 (\w+\[3\](?:, \w+\[3\])*);(\s*)")
VALUES = re.compile(r"(\s*(?:const )?)IVP_X87_Value (.+);(\s*)")
INITIALIZER = re.compile(rf"(\w+)\(fp, ({ATOM.pattern})\)")
# These ABI entry points consume an existing arithmetic context and return
# a register, never a rounded float. Do not infer this from a suffix alone.
EXTENDED = re.compile(rf"((?:{ACCESS}(?:->|\.))?calc_virt_mass_worst_case_extended|"
                      rf"get_push_speed_penetration_extended|ivp_gravity_penetration_speed)"
                      rf"\(fp, (&?{ACCESS}(?:, &?{ACCESS})?)\)")


def ordered_call(match):
    name, inverse, order, operands = match.groups()
    args = operands.split(", ")
    method = {"ivp_point_dot": "dot", "ivp_point_square": "square", "ivp_matrix_projection": "project"}[name]
    if sorted(order.split(", ")) != ["0", "1", "2"] or bool(inverse) != (method == "project"):
        raise ValueError
    if method == "project":
        if len(args) != 3 or not re.fullmatch(r"[012]|[A-Za-z_]\w*", args[-1]):
            raise ValueError
        args.pop()
        order = f"{inverse}, {order}"
    if len(args) != (1 if method == "square" else 2) or not all(re.fullmatch(ACCESS, a) for a in args):
        raise ValueError
    return f"fp.{method}<{order}>({operands})", match.end(), "wide"


def parse(line, start):
    call = CALL.match(line, start)
    if not call:
        extended = EXTENDED.match(line, start)
        if extended:
            if (extended[1] == "get_push_speed_penetration_extended") != (", " in extended[2]):
                raise ValueError
            return f"fp({extended[1]}(fp.context(), {extended[2]}))", extended.end(), "wide"
        ordered = ORDERED.match(line, start)
        if ordered:
            return ordered_call(ordered)
        root = ISQRT.match(line, start)
        if root:
            operand = f"fp(double({root[1]}))" if root[1] else root[2]
            if root[2] and "[" in operand:
                operand = f"fp({operand})"
            return f"fp.isqrt({operand}, {root[3]})", root.end(), "wide"
        point = POINT.match(line, start)
        if point:
            left = ("&" if point[2] == "." else "") + point[1]
            args = left if point[3] else f"{left}, {point[4]}"
            return f"fp.{point[3] or 'dot_product'}({args})", point.end(), "wide"
        leaf = ATOM.match(line, start)
        if not leaf or ".value" in leaf.group():
            raise ValueError
        return leaf.group(), leaf.end(), "atom"
    name = call[1]
    left, pos, kind = parse(line, call.end())
    if kind == "atom" and "[" in left and name != "load":
        left = f"fp({left})"
    if kind == "comparison":
        raise ValueError
    if name == "log2_multiply":
        tail = ", fp.natural_logarithm_of_two())"
        if kind == "scalar" or not line.startswith(tail, pos):
            raise ValueError
        return f"fp.logarithm({left})", pos + len(tail), "wide"
    if name in OPS or name in ("compare", "arctangent"):
        if line[pos:pos + 2] != ", " or kind == "scalar":
            raise ValueError
        right, pos, right_kind = parse(line, pos + 2)
        if right_kind == "atom" and "[" in right:
            right = f"fp({right})"
        if right_kind not in ("atom", "wide"):
            raise ValueError
    if line[pos:pos + 1] != ")":
        raise ValueError
    pos += 1
    if name == "compare":
        relation = RELATION.match(line, pos)
        if not relation:
            raise ValueError
        op = "<" if relation[1] == "LESS" else ">"
        return f"{left} {op} {right}", relation.end(), "comparison"
    if name in OPS:
        return f"({left} {OPS[name]} {right})", pos, "wide"
    if name == "arctangent":
        return f"fp.arctangent({left}, {right})", pos, "wide"
    if name == "load":
        if kind == "scalar" and left.startswith("fp.store_"):
            return left.replace("fp.store_", "fp.spill_", 1), pos, "wide"
        if kind != "atom":
            raise ValueError
        return f"fp({left})", pos, "wide"
    if kind == "scalar":
        raise ValueError
    if name == "negate":
        return (f"-({left})" if left.startswith("-") else f"-{left}"), pos, "wide"
    kind = "scalar" if name.startswith(("store_", "return_")) else "wide"
    return f"fp.{name}({left})", pos, kind


def migrate(statement):
    # Match the entire RHS. Never translate part of a rejected expression.
    values = VALUES.fullmatch(statement)
    if values:
        parts = []
        pos = 0
        while True:
            item = INITIALIZER.match(values[2], pos)
            if not item or ".value" in item[2]:
                return statement
            parts.append(f"{item[1]} = fp({item[2]})")
            if item.end() == len(values[2]):
                return values[1] + "IVP_Evaluation::Value " + ", ".join(parts) + ";" + values[3]
            if not values[2].startswith(", ", item.end()):
                return statement
            pos = item.end() + 2
    vector = VECTOR.fullmatch(statement)
    if vector:
        names = vector[2].replace("[3]", "")
        return f"{vector[1]}IVP_Evaluation::Vector {names};{vector[3]}"
    cross = CROSS.fullmatch(statement)
    if cross:
        return f"{cross[1]}fp.cross({cross[2]}, {cross[3]}, {cross[4]});{cross[5]}"
    prefix = PREFIX.match(statement)
    if not prefix:
        return statement
    expr = re.sub(r"\s+", " ", statement[prefix.end():].rstrip()).replace("( ", "(")
    try:
        value, end, kind = parse(expr, 0)
    except ValueError:
        return statement
    if kind == "atom" or expr[end:] != ";" or (kind == "wide" and prefix.group().strip() == "return"):
        return statement
    head = prefix.group()
    if "IVP_U_Float80" in head:
        if kind != "wide":
            return statement
        head = head.replace("IVP_U_Float80", "IVP_Evaluation::Value")
    if value.startswith("(") and value.endswith(")") and kind == "wide":
        value = value[1:-1]
    if kind == "wide" and re.search(r"\]\s*=\s*$", head):
        value = f"fp.store_extended({value})"
    return head + value + ";" + statement[statement.rindex(";") + 1:]


def preview(source):
    # Skip multiline comments, literals and continued preprocessor directives.
    blocked = re.compile(r'/\*.*?(?:\*/|\Z)|R"([^()\s]*)\(.*?\)\1"|'
                         r'''"(?:\\.|[^"\\])*"|'(?:\\.|[^'\\])*'|'''
                         r'(?:^[ \t]*#|//)(?:\\\r?\n|[^\n])*', re.S | re.M)
    spans = blocked.finditer(source)
    match = next(spans, None)
    pos = 0
    pending = ""
    for line in source.splitlines(True):
        pos += len(line)
        if (match and match.start() < pos) or "\\" in line:
            yield pending + line
            pending = ""
        elif (pending or CALL.search(line) or "_extended(fp" in line or "ivp_point_" in line
              or "ivp_matrix_projection<" in line or VECTOR.fullmatch(line) or "IVP_X87_Value " in line):
            pending += line
            if ";" in line or pending.count("(") <= pending.count(")"):
                yield migrate(pending)
                pending = ""
        else:
            yield line
        while match and match.end() <= pos:
            match = next(spans, None)
    yield pending


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sources", nargs="+", type=Path)
    parser.add_argument("--patch", type=Path, help="Write a new patch for review")
    args = parser.parse_args()
    diff = []
    for path in args.sources:
        source = path.read_bytes().decode("utf-8")
        revised = "".join(preview(source))
        name = path.as_posix()
        for line in difflib.unified_diff(source.splitlines(True), revised.splitlines(True),
                                         "a/" + name, "b/" + name):
            diff.append(line if line.endswith("\n") else line + "\n\\ No newline at end of file\n")
    if args.patch:
        with args.patch.open("xb") as output:
            output.write("".join(diff).encode("utf-8"))
    else:
        sys.stdout.writelines(diff)


if __name__ == "__main__":
    main()
