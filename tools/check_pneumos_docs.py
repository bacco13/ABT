#!/usr/bin/env python3
"""Check the mechanical documentation contract for the first-party tyre code.

This is deliberately a small, dependency-free check of rustfmt-style declarations,
not a Rust parser or a dimensional-analysis tool. Human review must verify the
physical meaning and correctness of each equation, unit and regularisation.
"""

from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
FUNCTION = re.compile(
    r"^\s*(?:(?:pub(?:\([^)]*\))?|unsafe|async|const|default|extern(?:\s+\"[^\"]*\")?)\s+)*"
    r"fn\s+([A-Za-z_][A-Za-z_0-9]*)\b"
)
INLINE_UNIT = re.compile(r"\S\s+//\s*\[[^\]\n]+\]")


def previous_documentation(lines: list[str], index: int) -> bool:
    """Find Rustdoc before a signature, permitting intervening attributes."""
    index -= 1
    while index >= 0:
        line = lines[index].strip()
        if line.startswith("///"):
            return True
        if not line or line.startswith("#["):
            index -= 1
            continue
        # rustfmt may wrap an attribute over multiple lines.
        if line.endswith("]"):
            start = index
            while start >= 0 and not lines[start].lstrip().startswith("#["):
                if lines[start].strip().endswith((";", "}")):
                    break
                start -= 1
            if start >= 0 and lines[start].lstrip().startswith("#["):
                index = start - 1
                continue
        return False
    return False


def main() -> int:
    """Report file and method documentation gaps; report unit annotations."""
    paths = [SRC / name for name in ("pneumos.rs", "bus.rs", "lentus.rs", "principia.rs")]
    paths.extend(sorted((SRC / "pneumos").rglob("*.rs")))
    issues = []
    methods = 0
    annotations = 0
    for path in paths:
        relative = path.relative_to(ROOT)
        if not path.is_file():
            issues.append(f"{relative}: required file missing")
            continue
        if path.name == "mod.rs":
            issues.append(f"{relative}: use a named module file")
        source = path.read_text(encoding="utf-8")
        if not source.startswith("//!"):
            issues.append(f"{relative}: missing file-level //! Rustdoc")
        lines = source.splitlines()
        for index, line in enumerate(lines):
            if not line.lstrip().startswith("//") and INLINE_UNIT.search(line):
                annotations += 1
            match = FUNCTION.match(line)
            if match:
                methods += 1
                if not previous_documentation(lines, index):
                    issues.append(f"{relative}:{index + 1}: missing /// for {match[1]}")
    for issue in issues:
        print(issue, file=sys.stderr)
    print(f"Checked {len(paths)} Rust files, {methods} named declarations, "
          f"{annotations} inline unit annotations; {len(issues)} issues.")
    return bool(issues)


if __name__ == "__main__":
    raise SystemExit(main())
