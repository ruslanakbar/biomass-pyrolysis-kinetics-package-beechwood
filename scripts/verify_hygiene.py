#!/usr/bin/env python3
"""Public repository hygiene and leakage verification gate.

Scans all files, documentation, YAML comments, docstrings, and image metadata
in the repository to ensure zero leakage of internal agent names, workorders,
project-internal review identifiers, or internal process labels.
"""

from __future__ import annotations

import os
import re
import sys
from pathlib import Path
from PIL import Image

ROOT = Path(__file__).resolve().parent.parent

# Strictly forbidden regex patterns (case-insensitive)
FORBIDDEN_PATTERNS = [
    # Internal agent names
    r"\bclaude\b",
    r"\bgemini\b",
    r"\bgrok\b",
    r"\bantigravity\b",
    # Process actors & roles
    r"\borchestrator\b",
    r"\bsubagent\b",
    r"\bcursor-agent\b",
    r"\btripartite\b",
    r"\bworker\b",
    r"\bw[0-9]+\b",
    # Workorders, ledgers, tracks
    r"\bwo-[0-9]+\b",
    r"\bwo_[0-9]+\b",
    r"\bledger\b",
    r"\bparallel_tracks\b",
    # Internal diagnostics & test designations
    r"\boption[-_ ]a\b",
    r"\bcase[-_ ]2\b",
    r"\bdefect[-_ ][abc]\b",
    r"\bfrozen[-_ ]operator\b",
    r"\bhb0[1-3]\b",
    r"13\.?%\s*tolerance",
    # Forbidden branding / internal process badges
    r"optimal empirical concordance",
    r"adopted evidence-based feedstock",
    r"charter trap",
    r"\bpreregistered\b",
    # Review filenames
    r"falsify_",
    r"web_evidence",
    r"caveat_resolution",
]

COMPILED = [re.compile(p, re.IGNORECASE) for p in FORBIDDEN_PATTERNS]


def check_text_content(rel_path: Path, content: str) -> list[str]:
    violations = []
    lines = content.splitlines()
    for line_num, line in enumerate(lines, 1):
        for pat in COMPILED:
            m = pat.search(line)
            if m:
                violations.append(
                    f"{rel_path}:{line_num}: Matched forbidden pattern '{pat.pattern}': \"{line.strip()}\""
                )
    return violations


def check_png_metadata(rel_path: Path, full_path: Path) -> list[str]:
    violations = []
    try:
        with Image.open(full_path) as img:
            info = img.info or {}
            for key, val in info.items():
                text_to_check = f"{key}: {val}"
                for pat in COMPILED:
                    m = pat.search(text_to_check)
                    if m:
                        violations.append(
                            f"{rel_path} PNG metadata '{key}': Matched forbidden pattern '{pat.pattern}'"
                        )
    except Exception as e:
        violations.append(f"{rel_path}: Failed to inspect image metadata ({e})")
    return violations


def main():
    print("Running public hygiene and process-leak gate across repository...")
    all_violations = []

    # Files to exclude from content scan (e.g. this verification script itself)
    self_script = Path(__file__).resolve()

    for dirpath, dirnames, filenames in os.walk(ROOT):
        # Skip git or cache directories
        dirnames[:] = [d for d in dirnames if not d.startswith(".") and d != "__pycache__"]
        for fname in filenames:
            full_path = Path(dirpath) / fname
            if full_path.resolve() == self_script:
                continue

            rel_path = full_path.relative_to(ROOT)

            if fname.lower().endswith(".png"):
                all_violations.extend(check_png_metadata(rel_path, full_path))
            else:
                try:
                    content = full_path.read_text(encoding="utf-8", errors="replace")
                    all_violations.extend(check_text_content(rel_path, content))
                except Exception as e:
                    all_violations.append(f"{rel_path}: Could not read file: {e}")

    if all_violations:
        print("\nHYGIENE GATE FAILED! Forbidden terms detected:")
        for v in all_violations:
            print(f"  [!] {v}")
        sys.exit(1)
    else:
        print("HYGIENE GATE PASSED: Zero process leaks or forbidden internal tokens detected.")
        sys.exit(0)


if __name__ == "__main__":
    main()
