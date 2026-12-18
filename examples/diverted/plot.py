"""Plot a diverted example checkpoint without rerunning the solver."""
import argparse
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
from hdg_postprocess.api import load_solution


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkpoint", type=Path)
    parser.add_argument("directory", type=Path, help="New directory for the plots")
    args = parser.parse_args()
    solution = load_solution(args.checkpoint)
    args.directory.mkdir()
    fig, axes, _ = solution.plot.physical_overview()
    solution.mesh.plot.full(ax=axes[-1, -1], linewidth=0.35)
    fig.savefig(args.directory / "overview.png", dpi=150, bbox_inches="tight")
    with h5py.File(args.checkpoint) as checkpoint:
        has_transport = "transport_1d/coefficients/d_fs" in checkpoint
    if has_transport:
        # The unwindowed pinch near the edge can hide the effective pinch on a shared scale.
        names = ["d_fs", "nu_mom_fs", "chi_i_fs", "chi_e_fs", "vpinch_fs"]
        fig, axes, _ = solution.plot.transport_profiles(coefficients=names, label="Effective")
        solution.plot.transport_profiles(axes=axes, coefficients=names[:4], effective=False,
                                         label="Model", linestyle="--")
        axes[-1, -1].set_axis_on()
        solution.plot.transport_profiles(axes=axes[-1:, -1:], coefficients="vpinch_fs",
                                         effective=False, color="tab:orange", linestyle="--")
        titles = ["Particles", "Momentum", "Ion heat", "Electron heat",
                  "Effective particle pinch", "Model pinch before windowing"]
        for ax, title in zip(axes.flat, titles):
            ax.set_title(title)
            ax.axvline(1.0, color="0.5", linestyle=":", linewidth=1)
        fig.savefig(args.directory / "transport.png", dpi=150, bbox_inches="tight")


if __name__ == "__main__":
    main()
