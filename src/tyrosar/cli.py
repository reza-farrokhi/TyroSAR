from __future__ import annotations

import argparse
from pathlib import Path

from .analysis import run_analysis


def main():
    parser = argparse.ArgumentParser(description="Reproducible assay-resolved MMP analysis")
    sub = parser.add_subparsers(dest="command", required=True)
    analyze = sub.add_parser("analyze", help="Build tables, evidence database and Persian HTML report")
    analyze.add_argument("--input", type=Path, required=True)
    analyze.add_argument("--provenance", type=Path)
    analyze.add_argument("--references", type=Path)
    analyze.add_argument("--config", type=Path, default=Path("configs/pilot_v1.yaml"))
    analyze.add_argument("--output", type=Path, default=Path("results/pilot_v1"))
    args = parser.parse_args()
    run_analysis(args.input, args.provenance, args.references, args.config, args.output)


if __name__ == "__main__":
    main()
