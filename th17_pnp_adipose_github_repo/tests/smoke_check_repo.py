#!/usr/bin/env python3
"""Fast repository smoke checks that do not require data or model artifacts."""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def run(cmd: list[str]) -> None:
    print("+", " ".join(cmd))
    subprocess.run(cmd, check=True)


def main() -> None:
    py_files = sorted((ROOT / "pipeline").glob("*.py"))
    if not py_files:
        raise SystemExit("No Python files found in pipeline/")
    run([sys.executable, "-m", "py_compile", *map(str, py_files)])

    for sh in sorted((ROOT / "pipeline").glob("*.sh")):
        run(["bash", "-n", str(sh)])

    for nb in sorted((ROOT / "notebooks").glob("*.ipynb")):
        with nb.open() as fh:
            json.load(fh)
        print("notebook json ok:", nb.relative_to(ROOT))

    print("smoke checks passed")


if __name__ == "__main__":
    main()
