from __future__ import annotations

import argparse
import json

from .analysis import run_analysis
from .config import load_analysis_config


def main() -> None:
    parser = argparse.ArgumentParser(description="Run DualTraj end-to-end analysis.")
    parser.add_argument("--config", type=str, default=None, help="Path to JSON config file.")
    args = parser.parse_args()

    config = load_analysis_config(args.config)
    results = run_analysis(config)
    print(json.dumps(results["summary"], indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
