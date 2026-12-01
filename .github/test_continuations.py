#!/usr/bin/env python3
"""Regression test for check_continuations.py: a deliberately broken snippet must
be rejected. Guards against the checker silently becoming a no-op."""
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
CHECKER = os.path.join(HERE, "check_continuations.py")

GOOD = """```bash
./binary \\
  --a 1 \\
  --b 2
```
"""

BROKEN_OPTION = """```bash
./binary \\
  --a 1
  --b 2
```
"""

BROKEN_INDENT = """```bash
grep -nE "x" some.log
   other.log
```
"""

TWO_COMMANDS = """```bash
rustc -O src/x.rs -o x
./x --self-test
```
"""


def run(content: str) -> int:
    with tempfile.NamedTemporaryFile("w", suffix=".md", delete=False, encoding="utf8") as f:
        f.write(content)
        path = f.name
    try:
        return subprocess.run([sys.executable, CHECKER, path],
                              capture_output=True, text=True).returncode
    finally:
        os.unlink(path)


cases = [("good", GOOD, 0),
         ("broken option continuation", BROKEN_OPTION, 1),
         ("broken indented continuation", BROKEN_INDENT, 1),
         ("two independent commands", TWO_COMMANDS, 0)]

failed = 0
for name, content, want in cases:
    got = run(content)
    ok = got == want
    print(f"  {'PASS' if ok else 'FAIL'}  {name}: exit {got} (expected {want})")
    if not ok:
        failed += 1
sys.exit(1 if failed else 0)
