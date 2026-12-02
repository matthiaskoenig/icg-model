"""Simulation experiment of the study Leevy1967."""

from typing import ClassVar, override

import numpy as np
import pandas as pd
from sbmlsim import Q
from sbmlsim.data import DataSet
from sbmlsim.plot.chart import Chart, ChartAxis
from sbmlsim.simulation import Dimension, Scan, Simulation

from pkdb_models.models.icg.experiments.base_experiment import ICGSimulationExperiment
from pkdb_models.models.icg.experiments.fig_templates import (
    FONTS,
    INCH,
    scan_colors,
    scatter,
)
from pkdb_models.models.icg.icg_pk import summarize


class Leevy1967(ICGSimulationExperiment):
    """Simulation experiment of Leevy1967.

    Dose dependency of the plasma disappearance rate of indocyanine green in
    healthy subjects (n=10) and in liver disease (Fig 6): every subject
    received 0.5 mg/kg and one hour later 5 mg/kg, both injected in less than
    10 s; the curves were recorded by ear densitometry. The initial PDR of the
    paper is the semilogarithmic slope of the points every 2 min from the
    third minute, before the second phase which began between the seventh and
    the tenth minute (`window`, 3 - 9 min after each injection). The
    simulations give the two doses in sequence; the body weight is not
    reported, the model's 75 kg are used. The scans of the degree of
    cirrhosis (`f_tissue_loss` = `f_shunts`) are compared with the data of
    the controls and the cirrhosis patients.
    """

    #: the window of the initial PDR after an injection [min]
    window: ClassVar[tuple[float, float]] = (3.0, 9.0)
    #: the time of the second injection [min]
    t_second: ClassVar[float] = 60.0
    #: the body weight of the simulations [kg]
    bodyweight: ClassVar[float] = 75.0

    #: the PDR of the first (0.5 mg/kg) and of the second injection (5 mg/kg)
    #: by simulation key
    pk_first: dict[str, pd.DataFrame]
    pk_second: dict[str, pd.DataFrame]

    @override
    def datasets(self) -> dict[str, DataSet]:
        # Fig 6: the PDR after 0.5 mg/kg (x of the curation, y of the
        # figure) and after 5 mg/kg (y of the curation, x of the figure) of
        # the controls and of the patients with cirrhosis (by their disease)
        df = self.load_dataframe("Fig6")
        df_individuals = self.load_dataframe("TabIndividuals")
        controls = set(df_individuals[df_individuals.group == "controls"].name)
        cirrhosis = set(
            df_individuals[
                (df_individuals.measurement_type == "disease")
                & (df_individuals.choice == "liver cirrhosis")
            ].name
        )
        df = df.rename(
            columns={
                "x": "pdr_0p5",
                "x_unit": "pdr_0p5_unit",
                "y": "pdr_5",
                "y_unit": "pdr_5_unit",
            }
        )[["individual", "pdr_0p5", "pdr_0p5_unit", "pdr_5", "pdr_5_unit"]]
        dsets = {}
        for group, names in [("Controls", controls), ("Cirrhosis", cirrhosis)]:
            dsets[f"Fig6_ICGpdr_{group}"] = DataSet.from_df(
                df[df.individual.isin(names)], self.ureg
            )
        return dsets

    def _sequence(self) -> Simulation:
        """Get the simulation of 0.5 mg/kg and 5 mg/kg one hour later."""
        return Simulation(
            time_unit="min",
            end=self.t_second + 30,
            preinit_changes={
                **self.default_changes(),
                "IVDOSE_icg": Q(0.5 * self.bodyweight, "mg"),
            },
            changes=[
                self.add_doses(
                    self.t_second,
                    {"IVDOSE_icg": Q(5.0 * self.bodyweight, "mg")},
                )
            ],
        )

    @override
    def simulations(self) -> dict[str, Scan]:
        # the stages of cirrhosis of `cirrhosis_map`
        stages = {
            "f_tissue_loss": Q(list(self.cirrhosis_map.values()), "dimensionless"),
            "f_shunts": Q(list(self.cirrhosis_map.values()), "dimensionless"),
        }
        return {
            "scan_cirrhosis": Scan(
                simulation=self._sequence(),
                dimensions=[
                    Dimension("dim_cirrhosis", values=self.cirrhosis_scan_changes()),
                ],
            ),
            "scan_cirrhosis_stages": Scan(
                simulation=self._sequence(),
                dimensions=[Dimension("dim_cirrhosis", values=stages)],
            ),
        }

    @override
    def charts(self) -> dict[str, Chart]:
        self.pk_first = self.calculate_icg_pk(window=self.window)
        self.pk_second = self.calculate_icg_pk(
            window=(self.window[0] + self.t_second, self.window[1] + self.t_second)
        )
        return {**self._figure_icgpdr()}

    def _pdr(self, df: pd.DataFrame) -> np.ndarray:
        """Get the PDR [%/min] of the points of a scan, the median of the draws."""
        if self.uncertainty is None:
            values = df["icgpdr"].to_numpy(dtype=float)
        else:
            values = summarize(df, "icgpdr", self.uncertainty.quantiles)[
                "median"
            ].to_numpy()
        return Q(values, df["icgpdr_unit"].iloc[0]).to("percent/min").magnitude

    def _figure_icgpdr(self) -> dict[str, Chart]:
        """Plasma disappearance rate with 0.5 mg/kg vs with 5.0 mg/kg."""
        chart = Chart(
            6 * INCH, 6 * INCH, fonts={**FONTS, "legend": self.legend_font_size - 2}
        )
        plot = chart.plot(
            x=ChartAxis(label="ICG-PDR [%/min] (Dose: 5.0 mg/kg)", min=0, max=37),
            y=ChartAxis(label="ICG-PDR [%/min] (Dose: 0.5 mg/kg)", min=0, max=37),
            legend_loc="upper left",
        )

        x = self._pdr(self.pk_second["scan_cirrhosis"])
        y = self._pdr(self.pk_first["scan_cirrhosis"])
        x_stars = self._pdr(self.pk_second["scan_cirrhosis_stages"])
        y_stars = self._pdr(self.pk_first["scan_cirrhosis_stages"])

        # simulation
        plot.curve(x, y, color="tab:blue", width=1.5)
        scatter(
            plot,
            x,
            y,
            scan_colors(y, reverse=True),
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

        # data: color, marker and label of the datasets
        data_map = {
            "Fig6_ICGpdr_Controls": ("black", "square", "controls"),
            "Fig6_ICGpdr_Cirrhosis": ("purple", "square", "cirrhosis"),
        }
        for dset_key, (color, marker, label) in data_map.items():
            dset = self._datasets[self.to_sid(dset_key)]
            plot.curve(
                dset.get_quantity("pdr_5").magnitude,
                dset.get_quantity("pdr_0p5").magnitude,
                marker=marker,
                line="none",
                color=color,
                label=f"Leevy 1967 {label}",
            )

        return {"fig_icgpdr": chart}
