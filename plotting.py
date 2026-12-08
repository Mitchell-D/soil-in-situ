import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.dates as mdates

def plot_timeseries(data, plot_spec, show=False, fig_path=None):
    """
    Plot multiple time series using a configurable pane / y-axis
    group hierarchy.

    Parameters
    ----------
    data : pandas.DataFrame
        Time-indexed DataFrame. Each column represents a series.

    plot_spec : dict
        Plot configuration. See the example configuration.

    Returns
    -------
    fig : matplotlib.figure.Figure
    axes : list
        Primary matplotlib Axes objects, one per pane.
    """

    fig_spec = plot_spec.get("figure", {})
    x_spec = plot_spec.get("x", {})
    panes = plot_spec["panes"]

    n_panes = len(panes)

    # Determine pane heights.
    height_ratios = [
        pane.get("height_ratio", 1)
        for pane in panes
        ]

    fig, axes = plt.subplots(
        n_panes,
        1,
        figsize=fig_spec.get("figsize", (12, 8)),
        sharex=fig_spec.get("share_x", True),
        gridspec_kw={"height_ratios": height_ratios},
        constrained_layout=fig_spec.get(
            "constrained_layout", False
            ),
        )

    # Normalize axes to a list.
    if n_panes == 1:
        axes = [axes]

    # Figure title.
    if fig_spec.get("title"):
        fig.suptitle(
            fig_spec["title"],
            fontsize=fig_spec.get("title_size", 14),
            )

    for pane_idx, (ax, pane) in enumerate(zip(axes, panes)):

        y_groups = pane["y_groups"]
        pane_handles,pane_labels = [],[]

        ax.set_title(pane.get("title", ""))

        # Configure each independent y-axis group.
        for group_idx, group in enumerate(y_groups):

            if group_idx == 0:
                # First group: primary left axis.
                group_ax = ax

            elif group_idx == 1:
                # Second group: right axis.
                group_ax = ax.twinx()

            else:
                # Additional groups: outward-offset left axes.
                group_ax = ax.twinx()

                group_ax.spines["right"].set_visible(False)

                group_ax.spines["left"].set_visible(True)
                group_ax.spines["left"].set_position(
                    ("outward", 55 * (group_idx - 1))
                    )

                group_ax.yaxis.set_label_position("left")
                group_ax.yaxis.tick_left()

            # Configure spine and tick position.
            if group_idx == 0:
                group_ax.yaxis.tick_left()
                group_ax.yaxis.set_label_position("left")

            elif group_idx == 1:
                group_ax.yaxis.tick_right()
                group_ax.yaxis.set_label_position("right")

            # Axis label.
            if group.get("label"):
                group_ax.set_ylabel(
                    group["label"],
                    color=group.get("color", "black"),
                    )

            # Axis limits.
            if group.get("limits"):
                group_ax.set_ylim(*group["limits"])

            # Tick and spine colors.
            axis_color = group.get("color")

            if axis_color:
                group_ax.tick_params(
                    axis="y",
                    colors=axis_color,
                    )

                if group_idx == 0:
                    group_ax.spines["left"].set_color(axis_color)

                else:
                    group_ax.spines["left" if group_idx > 1
                                    else "right"].set_color(
                        axis_color
                        )

                group_ax.yaxis.label.set_color(axis_color)

            # Plot individual series.
            for series in group["series"]:

                key = series["key"]
                if key not in data.keys():
                    continue

                line_options = {
                    "label": series.get("label", key),
                    "color": series.get("color"),
                    "linestyle": series.get("linestyle", "-"),
                    "linewidth": series.get("linewidth", 1.5),
                    "alpha": series.get("alpha", 1.0),
                    "marker": series.get("marker", None),
                    }

                # Remove unspecified color to use matplotlib cycle.
                if line_options["color"] is None:
                    del line_options["color"]

                group_ax.plot(
                    data.index,
                    data[key],
                    **line_options,
                    )

            # Optional grid configuration.
            if group.get("grid", False):
                group_ax.grid(
                    True,
                    axis="y",
                    alpha=group.get("grid_alpha", 0.3),
                    )

            ## collect legend entries
            h,l = group_ax.get_legend_handles_labels()
            pane_handles.extend(h)
            pane_labels.extend(l)

        # Render combined per-pane legend on the topmost twinx axis.
        if pane.get("legend", True) and pane_handles:
            legend_spec = pane["legend"] \
                    if isinstance(pane.get("legend"), dict) \
                    else {}
            group_ax.legend(
                pane_handles,
                pane_labels,
                loc=legend_spec.get("loc", "upper right"),
                ncol=legend_spec.get("ncol", 1),
                fontsize=legend_spec.get("fontsize", "small"),
                framealpha=legend_spec.get("framealpha", 0.8),
                )

        # Pane-specific settings.
        if pane.get("grid", True):
            ax.grid(
                True,
                axis="x",
                alpha=0.3,
                )

        # Hide x labels except on bottom pane.
        if pane_idx != n_panes - 1:
            ax.tick_params(
                axis="x",
                labelbottom=False,
                )

    # Shared x-axis configuration.
    if x_spec.get("label"):
        axes[-1].set_xlabel(x_spec["label"])

    if x_spec.get("formatter"):
        axes[-1].xaxis.set_major_formatter(
            x_spec["formatter"]
            )

    if x_spec.get("rotation") is not None:
        plt.setp(
            axes[-1].get_xticklabels(),
            rotation=x_spec["rotation"],
            )

    # Figure-level spacing.
    fig.subplots_adjust(
        hspace=plot_spec.get("hspace", 0.25),
        left=plot_spec.get("left", 0.12),
        right=plot_spec.get("right", 0.88),
        )

    if show:
        plt.show()
    if not fig_path is None:
        fig.savefig(
            fig_path,
            bbox_inches="tight",
            dpi=fig_spec.get("dpi", 120),
            )

    return fig, axes

