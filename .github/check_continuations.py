#!/usr/bin/env python3
"""Every line of every fenced bash block in REPRODUCE.md must either end with a
line-continuation backslash or be the last line of that block.

`bash -n` cannot catch a missing backslash: `--band 100GHz:...` on its own line is
syntactically valid (it is just a command named --band) while being semantically
wrong.

Heuristic: a line needs a trailing backslash if the *next* line is indented (i.e. it
is a continuation) and does not itself start a new top-level command. Two independent
commands written flush-left on separate lines are therefore allowed.

An earlier version keyed on "next line starts with --", which missed a broken pipe
continuation whose next line began with a space.
"""
import re
import sys

# A new top-level command starts flush-left with one of these.
TOP_LEVEL = ("rustc ", "./", "grep ", "git ", "cd ", "python", "bash ", "curl ", "mkdir ")


def main(path: str) -> int:
    text = open(path, encoding="utf-8").read()
    bad = 0
    for bi, block in enumerate(re.findall(r"```bash\n(.*?)```", text, re.S)):
        lines = [l for l in block.rstrip().split("\n")
                 if l.strip() and not l.lstrip().startswith("#")]
        for li in range(len(lines) - 1):
            cur, nxt = lines[li], lines[li + 1]
            next_is_continuation = nxt.startswith((" ", "\t")) and not nxt.lstrip().startswith(TOP_LEVEL)
            if next_is_continuation and not cur.rstrip().endswith("\\"):
                print(f"block {bi + 1} line {li + 1}: the next line is an indented "
                      f"continuation but this line has no trailing backslash: {cur!r}")
                bad += 1
    if bad:
        print(f"{bad} broken continuation(s)")
        return 1
    print("all multi-line snippets are properly continued")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "REPRODUCE.md"))
