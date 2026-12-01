#!/usr/bin/env python3
"""Every line of every fenced bash block in REPRODUCE.md must either end with a
line-continuation backslash or be the last line of that block.

`bash -n` cannot catch a missing backslash: `--band 100GHz:...` on its own line is
syntactically valid (it is just a command named --band) while being semantically
wrong. This check looks at the line structure instead.

Heuristic that avoids false positives: a line needs a trailing backslash if and only
if the *next* line starts with an option (`--`). Two independent commands on separate
lines (e.g. `rustc ...` then `./binary --self-test`) are therefore allowed.
"""
import re
import sys

path = sys.argv[1] if len(sys.argv) > 1 else "REPRODUCE.md"
text = open(path, encoding="utf-8").read()
bad = 0
for bi, block in enumerate(re.findall(r"```bash\n(.*?)```", text, re.S)):
    lines = [l for l in block.rstrip().split("\n")
             if l.strip() and not l.lstrip().startswith("#")]
    for li in range(len(lines) - 1):
        cur, nxt = lines[li], lines[li + 1]
        if nxt.lstrip().startswith("--") and not cur.rstrip().endswith("\\"):
            print(f"block {bi + 1} line {li + 1}: next line is an option but this line "
                  f"does not end with a backslash: {cur!r}")
            bad += 1
if bad:
    print(f"{bad} broken continuation(s)")
    sys.exit(1)
print("all multi-line snippets are properly continued")
