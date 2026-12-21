"""Preview IVP expression migrations. Only accept straight-line scalar calls.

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
                  r"store_float|store_double|return_float|return_double)\(")
ACCESS = r"[A-Za-z_]\w*(?:(?:->|\.)\w+|\[\w+(?: [+-] \d+)?\])*"
ATOM = re.compile(rf"-?(?:{ACCESS}|\d+(?:\.\d*)?(?:[eE][+-]?\d+)?f?)")
PREFIX = re.compile(rf"\s*(?:return\s+|(?:(?:const\s+)?(?:IVP_U_Float80|IVP_DOUBLE|IVP_FLOAT|bool)\s+)?"
                    rf"{ACCESS}\s*=\s*)")
RELATION = re.compile(r"\s*==\s*IVP_X87_Arithmetic::(LESS|GREATER)\b")


def parse(line, start):
    call = CALL.match(line, start)
    if not call:
        leaf = ATOM.match(line, start)
        if not leaf or ".value" in leaf.group():
            raise ValueError
        return leaf.group(), leaf.end(), "atom"
    name = call[1]
    left, pos, kind = parse(line, call.end())
    if kind == "comparison":
        raise ValueError
    if name in OPS or name == "compare":
        if line[pos:pos + 2] != ", " or kind == "scalar":
            raise ValueError
        right, pos, right_kind = parse(line, pos + 2)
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
    if name == "load":
        if kind not in ("atom", "scalar"):
            raise ValueError
        return f"fp({left})", pos, "wide"
    if kind == "scalar":
        raise ValueError
    return f"fp.{name}({left})", pos, "wide" if name == "absolute" else "scalar"


def migrate(statement):
    # Match the entire RHS. Never translate part of a rejected expression.
    prefix = PREFIX.match(statement)
    if not prefix or not CALL.match(statement, prefix.end()):
        return statement
    expr = re.sub(r"\s+", " ", statement[prefix.end():].rstrip()).replace("( ", "(")
    try:
        value, end, kind = parse(expr, 0)
    except ValueError:
        return statement
    if expr[end:] != ";":
        return statement
    head = prefix.group()
    if "IVP_U_Float80" in head:
        if kind != "wide":
            return statement
        head = head.replace("IVP_U_Float80", "IVP_Evaluation::Value")
    if value.startswith("(") and value.endswith(")") and kind == "wide":
        value = value[1:-1]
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
        elif pending or CALL.search(line):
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
