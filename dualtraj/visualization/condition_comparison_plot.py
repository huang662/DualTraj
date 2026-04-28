from __future__ import annotations

import matplotlib.pyplot as plt
import pandas as pd


def plot_condition_differences(results: dict, ax=None, top_n: int = 12):
    if ax is None:
        _, ax = plt.subplots(figsize=(8, 4))

    frame = pd.DataFrame(
        [
            {"edge": f"{src}->{dst}", **stats}
            for (src, dst), stats in results.items()
        ]
    ).sort_values("delta", key=lambda s: s.abs(), ascending=False)
    frame = frame.head(top_n)
    colors = ["#b91c1c" if delta < 0 else "#047857" for delta in frame["delta"]]
    ax.barh(frame["edge"], frame["delta"], color=colors)
    ax.axvline(0, color="black", linewidth=1)
    ax.invert_yaxis()
    ax.set_xlabel("Condition delta")
    ax.set_ylabel("State transition")
    ax.set_title("Condition-differential transitions")
    return ax

