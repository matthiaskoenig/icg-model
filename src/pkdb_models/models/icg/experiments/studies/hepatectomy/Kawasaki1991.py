"""Simulation experiment of the study Kawasaki1991."""

from typing import override

import numpy as np
from sbmlsim.data import DataSet
from sbmlsim.plot.chart import Chart, ChartAxis

from pkdb_models.models.icg.experiments.base_experiment import ICGSimulationExperiment
from pkdb_models.models.icg.experiments.fig_templates import FONTS, INCH
from pkdb_models.models.icg.nhanes.sampling import postop_bloodflow_distribution


class Kawasaki1991(ICGSimulationExperiment):
    """Simulation experiment of Kawasaki1991.

    Change of the portal blood flow (Doppler ultrasound) by partial
    hepatectomy, the data of the distribution of the hepatic blood flow after
    the resection (`f_bloodflow`) which is sampled in the simulations of
    hepatectomy (`nhanes.sampling.postop_bloodflow_distribution`). The data
    are the ratio after/before of the 17 patients measured intraoperatively,
    before and right after the resection (Fig 2a; 15.3 +- 4.3 to 14.3 +- 5.4
    ml/min/kg, mean +- SD); the postoperative measurements (10 - 12 days, n=56,
    -9 %) are group means only. The portal flow stands in for the hepatic
    blood flow (`f_bloodflow` scales the hepatic and the gastrointestinal
    flow), an assumption. The experiment has no simulations.
    """

    @override
    def datasets(self) -> dict[str, DataSet]:
        df = self.load_dataframe("Fig2")
        return {"bf_change": DataSet.from_df(df, self.ureg)}

    @override
    def charts(self) -> dict[str, Chart]:
        return {**self._figure_histogram()}

    def _figure_histogram(self) -> dict[str, Chart]:
        """Distribution of the change of the portal blood flow by the resection."""
        labels = ["Uniform PDF", "Samples", "Kawasaki 1991 (n=17)"]
        chart = Chart(6 * INCH, 6 * INCH, fonts=FONTS)
        # the legend above the histograms, the line first
        plot = chart.plot(
            x=ChartAxis(
                label="Intraoperative PBF change [%]",
                ticks=[0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6],
                tick_labels=["-60", "-40", "-20", "0", "+20", "+40", "+60"],
            ),
            y=ChartAxis(label="Density [-]", max=2.6),
            legend_loc="upper center",
            legend_order=labels,
        )

        dist, _, pars = postop_bloodflow_distribution()
        n_samples = 10000
        samples = dist.rvs(random_state=42, size=n_samples)
        counts, edges = np.histogram(samples, bins=50, density=True)
        plot.histogram(
            edges, counts, color="darkgrey", label=labels[1], legend=labels[1]
        )

        data = self._datasets["bf_change"]["change"]
        counts, edges = np.histogram(data, bins=15, density=True)
        plot.histogram(
            edges,
            counts,
            color="tab:blue",
            fill_opacity=0.8,
            label=labels[2],
            legend=labels[2],
        )

        # the density on top of the histograms
        left_bound = pars["loc"]
        right_bound = pars["loc"] + pars["scale"]
        x = np.linspace(left_bound - 0.001, right_bound, 1000)
        y = dist.pdf(x)
        plot.curve(x, y, color="red", width=1.5, label=labels[0], legend=labels[0])

        return {"fig_hist": chart}
