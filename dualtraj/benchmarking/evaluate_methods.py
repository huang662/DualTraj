from __future__ import annotations

import numpy as np


def evaluate_transition_recovery(results: dict, forward_edge: tuple[str, str], reverse_edge: tuple[str, str]) -> dict:
    forward_delta = results[forward_edge]["delta"]
    reverse_delta = results[reverse_edge]["delta"]
    reversal_separation = reverse_delta - forward_delta
    return {
        "forward_delta": float(forward_delta),
        "reverse_delta": float(reverse_delta),
        "reversal_separation": float(reversal_separation),
        "supports_reversal": bool(reverse_delta > forward_delta),
    }

