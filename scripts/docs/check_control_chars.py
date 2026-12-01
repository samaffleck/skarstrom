#!/usr/bin/env python3
"""Fail if a documentation Markdown file contains control characters.

A string-escape conversion can turn LaTeX such as ``\\text`` or ``\\approx``
into TAB or BEL characters. The page then renders wrong and no other check
notices. Newline and carriage return are allowed. Every other control
character, TAB included, is an error.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BAD = re.compile(r"[\x00-\x09\x0b\x0c\x0e-\x1f\x7f]")


def main() -> int:
    files = sorted((ROOT / "docs").rglob("*.md")) + [ROOT / "AGENTS.md"]
    failures = 0
    for path in files:
        if not path.is_file():
            continue
        text = path.read_text(encoding="utf-8")
        for n, line in enumerate(text.splitlines(), 1):
            m = BAD.search(line)
            if m:
                failures += 1
                print(f"{path.relative_to(ROOT)}:{n}: control character U+{ord(m.group()):04X} "
                      f"(repr: {line[max(0, m.start() - 20):m.end() + 20]!r})")
    if failures:
        print(f"{failures} line(s) with control characters. Restore the backslash commands.")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
