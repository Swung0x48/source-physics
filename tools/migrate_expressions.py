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
CALL = re.compile(r"\bfp\.(load|add|subtract|multiply|divide|absolute)\(")
ATOM = re.compile(r"(?:\*?\w+(?:\[\w+\])+|-?(?:\d+(?:\.\d*)?f?|\w+))")


def parse(line, start):
    call = CALL.match(line, start)
    if not call:
        leaf = ATOM.match(line, start)
        if not leaf:
            raise ValueError
        return leaf.group(), leaf.end()
    name = call[1]
    left, pos = parse(line, call.end())
    if name in OPS:
        if line[pos:pos + 2] != ", ":
            raise ValueError
        right, pos = parse(line, pos + 2)
        value = f"({left} {OPS[name]} {right})"
    else:
        value = f"fp({left})" if name == "load" else f"fp.absolute({left})"
    if line[pos:pos + 1] != ")":
        raise ValueError
    return value, pos + 1


def migrate(line):
    # Never rewrite part of a rejected expression or reorder side effects.
    if not CALL.search(line) or re.search(r"\+\+|--|\\|\.value\b|[.>]\s*fp\.", line):
        return line
    if not line.rstrip().endswith(";") or line.count(";") != 1:
        return line
    if re.search(r"\bfp\.(?!(?:load|add|subtract|multiply|divide|absolute|store_double|return_double)\()", line):
        return line
    parts = []
    pos = 0
    try:
        while True:
            call = CALL.search(line, pos)
            if not call:
                break
            parts.append(line[pos:call.start()])
            value, pos = parse(line, call.start())
            parts.append(value)
    except ValueError:
        return line
    return "".join(parts) + line[pos:]


def preview(source):
    # Skip multiline comments, literals and continued preprocessor directives.
    blocked = re.compile(r'/\*.*?(?:\*/|\Z)|R"([^()\s]*)\(.*?\)\1"|'
                         r'''"(?:\\.|[^"\\])*"|'(?:\\.|[^'\\])*'|'''
                         r'(?:^[ \t]*#|//)(?:\\\r?\n|[^\n])*', re.S | re.M)
    spans = blocked.finditer(source)
    match = next(spans, None)
    pos = 0
    for line in source.splitlines(True):
        pos += len(line)
        yield line if match and match.start() < pos else migrate(line)
        while match and match.end() <= pos:
            match = next(spans, None)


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
