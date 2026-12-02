"""Templates of the charts of the indocyanine green experiments.

The experiments draw their own figures as charts of sbmlsim
(`sbmlsim.plot.chart`): `base_chart` is a single panel of 6 x 6 inches with the
fonts of the experiments (`FONTS`), `scan_colors` are the colours of the
points of a scan from blue to red, `scatter` draws points of a colour each and
`errorbar` data with their errors as matplotlib's `errorbar`.
"""

from collections.abc import Sequence
from typing import Literal

import numpy as np
from sbmlsim.plot.chart import Chart, ChartAxis, ChartPlot
from sbmlsim.units import Quantity

from pkdb_models.models.icg.experiments.base_experiment import ICGSimulationExperiment

#: the fonts of the charts: the axis labels and the titles bold, the ticks and
#: the legends smaller
FONTS: dict[str, float | str] = {
    "label": ICGSimulationExperiment.font["size"],
    "label_weight": ICGSimulationExperiment.font["weight"],
    "title": ICGSimulationExperiment.font["size"],
    "title_weight": ICGSimulationExperiment.font["weight"],
    "plot_title": ICGSimulationExperiment.font["size"],
    "tick": ICGSimulationExperiment.tick_font_size,
    "legend": ICGSimulationExperiment.legend_font_size,
}

#: the data of a curve: a value, values or a quantity
type Values = float | Sequence[float] | np.ndarray | Quantity

#: the pixels of an inch of a chart
INCH = 72.0


def scan_colors(
    values: Sequence[float] | np.ndarray, length: int = 9, reverse: bool = False
) -> list[str]:
    """Get the colours of the points of a scan from blue to red in steps.

    The values are scaled from their smallest to their largest value and
    every value takes the colour of its step of `length` colours from blue to
    red (red to blue for `reverse`), the colours of a scatter plot of
    matplotlib with a listed colour map of `length` colours.

    Args:
        values: the values of the points.
        length: the number of colours.
        reverse: the colours from red to blue.

    Returns:
        The colour of every point as hex.
    """
    x = np.asarray(values, dtype=float)
    low, high = float(np.nanmin(x)), float(np.nanmax(x))
    scaled = (x - low) / (high - low) if high > low else np.zeros_like(x)
    steps = np.clip((scaled * length).astype(int), 0, length - 1)
    red = np.linspace(1, 0, length) if reverse else np.linspace(0, 1, length)
    colors = [
        f"#{round(255 * r):02x}00{round(255 * (1 - r)):02x}" for r in red.tolist()
    ]
    return [colors[k] for k in steps.tolist()]


def base_chart(
    x: ChartAxis,
    y: ChartAxis,
    *,
    legend_loc: str | None = None,
    legend: bool = True,
    legend_order: Sequence[str] | None = None,
    title: str | None = None,
) -> tuple[Chart, ChartPlot]:
    """Get a chart of a single panel of 6 x 6 inches with the fonts of the experiments.

    Args:
        x: the x axis.
        y: the y axis.
        legend_loc: the location of the legend in the panel, `best` for `None`.
        legend: whether the panel has a legend.
        legend_order: the legend groups listed first, in this order, e.g. the
            order of matplotlib's legend for elements drawn in another order.
        title: the title of the panel.

    Returns:
        The chart and its panel.
    """
    chart = Chart(6 * INCH, 6 * INCH, fonts=FONTS)
    plot = chart.plot(
        x=x,
        y=y,
        legend=legend,
        legend_loc=legend_loc,
        legend_order=legend_order,
        title=title,
    )
    return chart, plot


def scatter(
    plot: ChartPlot,
    x: Sequence[float] | np.ndarray,
    y: Sequence[float] | np.ndarray,
    colors: Sequence[str],
    *,
    label: str | None = None,
    marker: str = "circle",
    size: float = 6.0,
) -> None:
    """Draw points of a colour each, a scatter plot of matplotlib.

    The legend entry `label`, also the legend group, shows the colour of the
    first point.

    Args:
        plot: the panel.
        x: the x values.
        y: the y values.
        colors: the colour of every point.
        label: the label of the points in the legend, `None` for none.
        marker: the marker of the points.
        size: the size of the markers in pixels, the square root of the `s`
            of matplotlib.
    """
    for k, (xk, yk, color) in enumerate(
        zip(np.asarray(x).tolist(), np.asarray(y).tolist(), colors, strict=True)
    ):
        plot.curve(
            [xk],
            [yk],
            line="none",
            marker=marker,
            size=size,
            color=color,
            label=label if k == 0 else None,
            legend=label if k == 0 else None,
        )


def _values(values: Values) -> np.ndarray | Quantity:
    """Get a value, values or a quantity as values of at least one dimension."""
    if isinstance(values, Quantity):
        return Quantity(np.atleast_1d(np.asarray(values.magnitude)), values.units)
    return np.atleast_1d(np.asarray(values, dtype=float))


def _errors(
    err: Values | tuple[Values, Values] | None,
) -> np.ndarray | Quantity | tuple[np.ndarray | Quantity, np.ndarray | Quantity] | None:
    """Get errors as values, or errors below and above apart as a pair of them."""
    if err is None:
        return None
    if isinstance(err, tuple):
        low, high = err
        return _values(low), _values(high)
    return _values(err)


def errorbar(
    plot: ChartPlot,
    x: Values,
    y: Values,
    *,
    xerr: Values | None = None,
    yerr: Values | tuple[Values, Values] | None = None,
    color: str = "black",
    marker: str = "circle",
    size: float = 6.0,
    line: Literal["solid", "dashed", "dotted", "dashdot", "none"] = "none",
    label: str | None = None,
    marker_fill: str | None = None,
    error_cap: float = 0.0,
) -> str:
    """Draw data with their errors, matplotlib's `errorbar`.

    The error bars are as wide as the lines of matplotlib (1.5 pixels) and
    have no caps by default.

    Args:
        plot: the panel.
        x: the x values.
        y: the y values.
        xerr: the errors of x, `None` for none.
        yerr: the errors of y, `None` for none, or the errors below and
            above apart `(low, high)` (asymmetric error bars, matplotlib's
            errors of the shape `(2, n)`).
        color: the colour.
        marker: the marker.
        size: the size of the markers in pixels.
        line: the line between the points, none by default.
        label: the label in the legend and the legend group, `None` for none.
        marker_fill: the fill of the markers, the colour by default.
        error_cap: the size of the caps of the error bars in pixels,
            matplotlib's `capsize`, 0 for none.

    Returns:
        The id of the curve.
    """
    return plot.curve(
        _values(x),
        _values(y),
        xerr=None if xerr is None else _values(xerr),
        yerr=_errors(yerr),
        error_width=1.5,
        error_cap=error_cap,
        line=line,
        width=1.5,
        marker=marker,
        size=size,
        color=color,
        marker_fill=marker_fill,
        label=label,
        legend=label,
    )
