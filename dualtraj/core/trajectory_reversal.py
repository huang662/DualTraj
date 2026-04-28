from __future__ import annotations


def trajectory_reversal_index(
    comparison_results: dict,
    forward_path: tuple[str, str],
    reverse_path: tuple[str, str],
) -> float:
    forward_delta = comparison_results[forward_path]["delta"]
    reverse_delta = comparison_results[reverse_path]["delta"]
    return float(forward_delta - reverse_delta)

