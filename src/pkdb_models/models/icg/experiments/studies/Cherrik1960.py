"""Simulation experiment of the study Cherrik1960."""

from typing import ClassVar, override

import numpy as np
import pandas as pd
from sbmlsim import Q
from sbmlsim.data import DataSet
from sbmlsim.plot.chart import Chart, ChartAxis
from sbmlsim.simulation import Dimension, Scan

from pkdb_models.models.icg import MODEL
from pkdb_models.models.icg.experiments.base_experiment import ICGSimulationExperiment
from pkdb_models.models.icg.experiments.fig_templates import (
    base_chart,
    scan_colors,
    scatter,
)
from pkdb_models.models.icg.icg_pk import summarize


class Cherrik1960(ICGSimulationExperiment):
    """Simulation experiment of Cherrik1960 (Cherrick GR et al., J Clin Invest 1960).

    Half-life and retention after 20 min of indocyanine green (Table VII) in 9
    patients without liver disease and in patients with liver disease (mostly
    cirrhosis), after a rapid intravenous injection of 0.5 mg/kg. Venous samples
    were taken at 3 and 5 min and every 5 min for at least 1 h; the half-life is
    from the exponential part of the curve, the retention R20 relative to the
    concentration at the time 0 (the back extrapolation). The model takes the
    log-linear regression of 3 - 20 min (`window`) for both, `thalf_kel` and
    `icgr20`. Simulated as a scan of the degree of cirrhosis (tissue loss and
    shunts) with the stages of `cirrhosis_map`. The controls also had 1.0 and
    2.0 mg/kg with an unchanged R20 (3.9 % and 4.0 % vs 3.85 % at 0.5 mg/kg,
    text). A validation, no fit mapping.
    """

    #: the window of the log-linear regression [min]
    window: ClassVar[tuple[float, float]] = (3.0, 20.0)

    #: the groups of the figure and their groups in the study
    groups: ClassVar[dict[str, str]] = {
        "Controls": "controls",
        "Cirrhosis": "disease",
    }
    #: the patients with viral hepatitis (RB, EG with three determinations
    #: during the acute illness and the convalescence), not cirrhosis
    excluded: ClassVar[set[str]] = {"RB", "EG"}

    colors: ClassVar[dict[str, str]] = {
        "Controls": "black",
        "Cirrhosis": "purple",
    }

    @override
    def datasets(self) -> dict[str, DataSet]:
        tab_id = "Tab7"
        df = self.load_dataframe(tab_id)
        df = df[~df.individual.isin(self.excluded)]
        # the half-life and the retention ratio of every subject in one row
        frames = [
            df[df.measurement_type == measurement][
                ["individual", "group", "value", "unit"]
            ]
            .rename(columns={"value": key, "unit": f"{key}_unit"})
            .set_index(["individual", "group"])
            for key, measurement in {
                "thalf": "thalf",
                "r20": "retention ratio",
            }.items()
        ]
        df_subjects = pd.concat(frames, axis=1, join="inner").reset_index()
        return {
            f"{tab_id}_{group}": DataSet.from_df(
                df_subjects[df_subjects.group == pkdb_group], self.ureg
            )
            for group, pkdb_group in self.groups.items()
        }

    @override
    def simulations(self) -> dict[str, Scan]:
        return {
            "scan_cirrhosis": Scan(
                simulation=self.normal_timecourse(),
                dimensions=[
                    Dimension(
                        "dim_cirrhosis",
                        values=self.cirrhosis_scan_changes(stop=0.95),
                    ),
                ],
            ),
            "four_cirrhosis_scan": Scan(
                simulation=self.normal_timecourse(),
                dimensions=[
                    Dimension(
                        "dim_cirrhosis",
                        values={
                            "f_tissue_loss": Q(
                                list(self.cirrhosis_map.values()), "dimensionless"
                            ),
                            "f_shunts": Q(
                                list(self.cirrhosis_map.values()), "dimensionless"
                            ),
                        },
                    )
                ],
            ),
        }

    @override
    def charts(self) -> dict[str, Chart]:
        self.pk_dfs = self.calculate_icg_pk(window=self.window)
        return {"fig_thalf_vs_r20": self._figure_thalf_vs_r20()}

    def _median(self, sim_key: str, key: str) -> np.ndarray:
        """Get a parameter of every point of a scan, the median over the draws."""
        df = self.pk_dfs[sim_key]
        if self.uncertainty is None:
            return df[key].to_numpy(dtype=float)
        return summarize(df, key, self.uncertainty.quantiles)["median"].to_numpy()

    def _figure_thalf_vs_r20(self) -> Chart:
        """Figure of the retention after 20 min against the half-life.

        The legend lists the scan, the stages of cirrhosis and the data.
        """
        x = self._median("scan_cirrhosis", "thalf_kel")
        y = self._median("scan_cirrhosis", "icgr20")
        x_stars = self._median("four_cirrhosis_scan", "thalf_kel")
        y_stars = self._median("four_cirrhosis_scan", "icgr20")

        ticks = [2, 5, 10, 20, 50, 100]
        tick_labels = [f"{t:g}" for t in ticks]
        chart, plot = base_chart(
            x=ChartAxis(
                label=f"{self.pk_labels['thalf_kel']} [min]",
                scale="log",
                # the ticks are inside the axis as in matplotlib, which widens
                # the limits to its ticks
                min=2,
                ticks=ticks,
                tick_labels=tick_labels,
            ),
            y=ChartAxis(
                label=f"{self.pk_labels['icgr20']} [%]",
                scale="log",
                max=100,
                ticks=ticks,
                tick_labels=tick_labels,
            ),
        )
        plot.curve(x, y, color="grey", width=1.5)
        scatter(
            plot,
            x,
            y,
            scan_colors(np.linspace(0, 1, len(x))),
            label="Scan: cirrhosis",
            size=4,
        )
        for k, (key, color) in enumerate(self.cirrhosis_colors.items()):
            plot.curve(
                [x_stars[k]],
                [y_stars[k]],
                marker="star",
                line="none",
                color=color,
                label=key,
                size=20,
            )

        # data
        for group in ["Controls", "Cirrhosis"]:
            x_data = self._datasets[f"Tab7_{group}"].get_quantity("thalf")
            y_data = self._datasets[f"Tab7_{group}"].get_quantity("r20")
            plot.curve(
                x_data.magnitude,
                y_data.magnitude,
                marker="square",
                line="none",
                color=self.colors[group],
                label=f"Cherrick 1960 {group.lower()}",
            )
        return chart


if __name__ == "__main__":
    MODEL.run_experiments(Cherrik1960, output_dir=Cherrik1960.__name__)
