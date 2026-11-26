"""4-phase visualization of HPO evolution on polynomial regression."""

import os
import pandas as pd
import matplotlib.pyplot as plt

BASE_DIR = "examples/heterogeneous"
SUMMARY_CSV = f"{BASE_DIR}/hpo_phases_summary.csv"
OUTPUT_PNG = f"{BASE_DIR}/hpo_storytelling.png"



def format_phase_badge(row: pd.Series) -> str:
    """Return a readable summary of the genes discovered in the phase."""
    std_flag = "ON" if str(row["use_standardization"]).lower() == "true" else "OFF"
    mom_flag = "ON" if str(row["use_momentum"]).lower() == "true" else "OFF"
    return (
        f"deg={int(row['poly_degree'])} | std={std_flag} | mom={mom_flag}\n"
        f"lr={row['learning_rate']:.2e} | L2={row['l2_lambda']:.3f}\n"
        f"epochs={int(row['epochs'])} | batch={int(row['batch_size'])}\n"
        f"Train MSE={row['train_mse']:.2f} | Val MSE={row['val_mse']:.2f}"
    )


def main() -> None:
    summary = pd.read_csv(SUMMARY_CSV).sort_values("phase").reset_index(drop=True)
    phase_dfs = [
    pd.read_csv(f"{BASE_DIR}/hpo_phase_{int(row['phase'])}.csv")
    for _, row in summary.iterrows()
]

    # Shared Y limits to visually compare all 4 phases on the same scale
    all_y = pd.concat(
        [
            df.loc[df["kind"].isin(["train", "val"]), "y_noisy"]
            for df in phase_dfs
        ]
        + [df.loc[df["kind"] == "curve", "y_true"] for df in phase_dfs]
        + [df.loc[df["kind"] == "curve", "y_ga"] for df in phase_dfs]
    )
    y_span = all_y.max() - all_y.min()
    y_pad_top = 0.06 * y_span
    y_pad_bottom = 0.22 * y_span  # Extra space at the bottom for the chromosome badge
    y_lim = (all_y.min() - y_pad_bottom, all_y.max() + y_pad_top)

    fig, axes = plt.subplots(2, 2, figsize=(13, 9), sharex=True, sharey=True)
    axes_flat = axes.ravel()

    legend_handles = None
    legend_labels = None

    for idx, (ax, (_, row), df) in enumerate(zip(axes_flat, summary.iterrows(), phase_dfs)):
        train = df[df["kind"] == "train"]
        val = df[df["kind"] == "val"]
        curve = df[df["kind"] == "curve"].sort_values("x")

        h_train = ax.scatter(
            train["x"], train["y_noisy"],
            color="#1f77b4", alpha=0.45, s=26, label="Train Samples (noisy)"
        )
        h_val = ax.scatter(
            val["x"], val["y_noisy"],
            color="#e0115f", marker="^", alpha=0.80, s=38, label="Validation Samples"
        )
        (h_true,) = ax.plot(
            curve["x"], curve["y_true"],
            ":", color="#444444", linewidth=1.8, label="True Polynomial (noiseless)"
        )
        (h_base,) = ax.plot(
            curve["x"], curve["y_base"],
            "--", color="#28a745", linewidth=1.6, alpha=0.8, label="Baseline (degree 1, untuned)"
        )
        (h_ga,) = ax.plot(
            curve["x"], curve["y_ga"],
            "-", color="#0b2c6b", linewidth=2.6, label="GA Model (phase best)"
        )

        if idx == 0:
            legend_handles = [h_train, h_val, h_true, h_base, h_ga]
            legend_labels = [h.get_label() for h in legend_handles]

        phase_num = int(row["phase"])
        gen_num = int(row["generation"])
        ax.set_title(
            f"Phase {phase_num} — Generation {gen_num} (Val MSE = {row['val_mse']:.2f})",
            fontsize=11, fontweight="bold", pad=8
        )
        ax.text(
            0.50, 0.04, format_phase_badge(row),
            transform=ax.transAxes,
            va="bottom", ha="center", fontsize=8.3, family="monospace",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#cccccc", alpha=0.90)
        )
        ax.set_ylim(y_lim)
        ax.grid(True, linestyle=":", alpha=0.5)

        if idx >= 2:
            ax.set_xlabel("x")
        if idx % 2 == 0:
            ax.set_ylabel("y")

    fig.suptitle(
        "Heterogeneous GA HPO: Evolution of the Regression Polynomial",
        fontsize=14, fontweight="bold", y=0.98
    )
    fig.legend(
        legend_handles, legend_labels,
        loc="upper center", bbox_to_anchor=(0.5, 0.935),
        ncol=3, frameon=True, fontsize=9
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.87])
    fig.savefig(OUTPUT_PNG, dpi=160)
    print(f"Chart saved to {OUTPUT_PNG}")

    if os.environ.get("MPLBACKEND", "").lower() != "agg" and os.environ.get("DISPLAY"):
        plt.show()


if __name__ == "__main__":
    main()