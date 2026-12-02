"""Dependency of the pharmacokinetic parameters of indocyanine green on cirrhosis."""

from typing import ClassVar, override

import numpy as np
from sbmlsim import Q
from sbmlsim.plot.chart import Chart, ChartAxis
from sbmlsim.simulation import Dimension, Scan

from pkdb_models.models.icg.experiments.base_experiment import ICGSimulationExperiment
from pkdb_models.models.icg.experiments.fig_templates import (
    base_chart,
    scan_colors,
    scatter,
)


class ICGPKCirrhosisScan(ICGSimulationExperiment):
    """Dependency of the pharmacokinetic parameters on the degree of cirrhosis.

    Cirrhosis is the loss of functional tissue together with the shunts around
    the liver; both are scanned together and alone.
    """

    colors: ClassVar[dict[str, str]] = {
        "scan_shunts": "green",
        "scan_tissue_loss": "orange",
    }
    sampling: ClassVar[np.ndarray] = np.linspace(0, 0.9, num=20)

    @override
    def simulations(self) -> dict[str, Scan]:
        return {
            "scan_cirrhosis": Scan(
                simulation=self.normal_timecourse(),
                dimensions=[
                    Dimension(
                        "dim_cirrhosis",
                        values={
                            **self.cirrhosis_scan_changes(),
                        },
                    ),
                ],
            ),
            "scan_shunts": Scan(
                simulation=self.normal_timecourse(),
                dimensions=[
                    Dimension(
                        "dim_shunts",
                        values={"f_shunts": Q(self.sampling, "dimensionless")},
                    ),
                ],
            ),
            "scan_tissue_loss": Scan(
                simulation=self.normal_timecourse(),
                dimensions=[
                    Dimension(
                        "dim_tissue_loss",
                        values={"f_tissue_loss": Q(self.sampling, "dimensionless")},
                    ),
                ],
            ),
        }

    @override
    def charts(self) -> dict[str, Chart]:
        self.pk_dfs = self.calculate_icg_pk()
        return self.fig_icgpk_vs_cirrhosis()

    def fig_icgpk_vs_cirrhosis(self) -> dict[str, Chart]:
        """Plot the parameters of the liver function test against the degree of cirrhosis.

        The points of the scan of cirrhosis and the stages of cirrhosis are drawn
        above the scans of the shunts and the tissue loss, the legend lists the
        scans in their order with the stages after the scan of cirrhosis.

        Returns:
            The figures by id, `fig_<parameter>`.
        """
        figures = {}
        x = self.sampling
        colors = scan_colors(x)
        labels = {
            sim_key: f"Scan: {' '.join(sim_key.split('_')[1:])}"
            for sim_key in self.pk_dfs
        }
        order = [
            entry
            for sim_key, label in labels.items()
            for entry in (
                [label, *self.cirrhosis_colors]
                if sim_key == "scan_cirrhosis"
                else [label]
            )
        ]

        for pk_key in self.pk_scan_parameters:
            unit = self.pk_units[pk_key]
            chart, plot = base_chart(
                x=ChartAxis(label="Degree of cirrhosis [-]"),
                y=ChartAxis(label=f"{self.pk_labels[pk_key]} [{unit}]"),
                legend_order=order,
            )

            y_cirrhosis = None
            for sim_key, df in self.pk_dfs.items():
                if sim_key == "scan_cirrhosis":
                    y_cirrhosis = self.plot_pk(
                        plot,
                        x,
                        df,
                        pk_key,
                        unit,
                        color="black",
                        label=labels[sim_key],
                        marker="none",
                    )
                else:
                    self.plot_pk(
                        plot,
                        x,
                        df,
                        pk_key,
                        unit,
                        color=self.colors[sim_key],
                        label=labels[sim_key],
                        line="dashed",
                        width=1,
                        size=4,
                    )
            if y_cirrhosis is not None:
                scatter(plot, x, y_cirrhosis, colors)
                x_stars = list(self.cirrhosis_map.values())
                y_stars = np.interp(x_stars, x, y_cirrhosis)
                for k, (key, color) in enumerate(self.cirrhosis_colors.items()):
                    plot.curve(
                        [x_stars[k]],
                        [y_stars[k]],
                        marker="star",
                        line="none",
                        color=color,
                        label=key,
                        legend=key,
                        size=20,
                    )

            figures[f"fig_{pk_key}"] = chart
        return figures
