"""Simulation experiment of the study Kanstrup1987."""

from typing import ClassVar, override

import numpy as np
import pandas as pd
from sbmlsim import Q
from sbmlsim.data import DataSet
from sbmlsim.plot.chart import Chart, ChartAxis
from sbmlsim.result.scan import end_values
from sbmlsim.simulation import Dimension, Scan, Simulation

from pkdb_models.models.icg.experiments.base_experiment import ICGSimulationExperiment
from pkdb_models.models.icg.experiments.fig_templates import FONTS, INCH


class Kanstrup1987(ICGSimulationExperiment):
    """Simulation experiment of Kanstrup1987.

    Change of the clearance of indocyanine green with the change of the
    hepatic blood flow (Fig 1, relative to the control period, Bradley method
    with a constant infusion of 0.2 - 0.3 µmol/min after a priming dose),
    simulated as a scan of the hepatic blood flow at the steady state of an
    infusion of 0.25 µmol/min.

    Group A are 7 healthy men (24 y, 74 kg) 8 - 32 min (period II) and
    140 - 160 min (period III) after ergotamine 0.5 mg i.v., group B 10
    patients (65 y, 54 kg) with a negative investigation for intestinal angina
    10 - 60 min after a standard meal. The figure of the study also shows 12
    points of Rowell 1964 (exercise), which are not data of this study. Only
    the ergotamine period II changes the blood flow alone; in period III
    (flow restored, clearance -27 %) and after food the uptake changes as
    well, which a scan of the blood flow does not describe.

    The data are the blood flow and the clearance of every subject, the
    digitized percentages of Fig 1 times the means of the control period of
    the group (Results); the figure shows them relative to these means again.
    """

    #: the series of Fig 1: (group, intervention, time [min] of the period
    #: or None): label, marker, color
    series: ClassVar[dict[tuple[str, str, float | None], tuple[str, str, str]]] = {
        ("Group A", "ergotamine,icg_infusion", 20.0): (
            "Ergotamine 8 - 32 min (A)",
            "square",
            "black",
        ),
        ("Group A", "ergotamine,icg_infusion", 150.0): (
            "Ergotamine 140 - 160 min (A)",
            "square",
            "white",
        ),
        ("Group B", "food,icg_infusion", None): ("Food (B)", "triangle", "tab:orange"),
    }
    #: the means of the control period of the groups (Results): the hepatic
    #: blood flow and the clearance [l/min]
    controls: ClassVar[dict[str, tuple[float, float]]] = {
        "Group A": (1.35, 0.66),
        "Group B": (0.87, 0.31),
    }

    @staticmethod
    def _sid(group: str, time: float | None) -> str:
        """Get the key of the data set of a series."""
        period = "food" if time is None else f"{time:g}min"
        return f"Fig1_{group.replace(' ', '_')}_{period}"

    @override
    def datasets(self) -> dict[str, DataSet]:
        df = self.load_dataframe("Fig1")
        dsets = {}
        for group, intervention, time in self.series:
            rows = df[(df.group == group) & (df.intervention == intervention)]
            if time is not None:
                rows = rows[rows.time == time]
            # the blood flow and the clearance of every subject in one row,
            # in percent of the means of the control period
            hbf_control, cl_control = self.controls[group]
            frames = [
                rows[rows.measurement_type == measurement][["individual", "value"]]
                .set_index("individual")
                .rename(columns={"value": key})
                * 100
                / control
                for key, measurement, control in [
                    ("hbf_percent", "hbf", hbf_control),
                    ("icg_cl_percent", "clearance", cl_control),
                ]
            ]
            df_subjects = pd.concat(frames, axis=1, join="inner").reset_index()
            df_subjects["hbf_percent_unit"] = "percent"
            df_subjects["icg_cl_percent_unit"] = "percent"
            dsets[self._sid(group, time)] = DataSet.from_df(df_subjects, self.ureg)
        return dsets

    @override
    def simulations(self) -> dict[str, Simulation | Scan]:
        tc = Simulation(
            time_unit="min",
            end=100,
            preinit_changes={
                **self.default_changes(),
                # 0.25 µmol/min, the middle of 0.2 - 0.3 µmol/min
                "Ri_icg": (Q(0.25, "µmol/min") * self.Mr.icg).to("mg/min"),
            },
        )
        return {
            "scan_f_bloodflow": Scan(
                simulation=tc,
                dimensions=[
                    Dimension("dim_bloodflow", values=self.bloodflow_scan_changes()),
                ],
            ),
            "reference_f_bloodflow": tc,
        }

    @override
    def charts(self) -> dict[str, Chart]:
        return {**self._figure_bloodflow_vs_clearance()}

    def _figure_bloodflow_vs_clearance(self) -> dict[str, Chart]:
        """Change of the clearance with the change of the hepatic blood flow."""
        chart = Chart(
            6 * INCH, 6 * INCH, fonts={**FONTS, "legend": self.legend_font_size - 2}
        )
        plot = chart.plot(
            x=ChartAxis(
                label="Hepatic blood flow change\n[%]",
                ticks=[50, 100, 150, 200],
                tick_labels=["-50", "0", "+50", "+100"],
            ),
            y=ChartAxis(
                label=f"{self.pk_labels['cl']} change [%]",
                ticks=[20, 40, 60, 80, 100, 120, 140],
                tick_labels=["-80", "-60", "-40", "-20", "0", "+20", "+40"],
            ),
            legend_loc="upper left",
        )

        # simulation results
        xres = self.results["task_scan_f_bloodflow"]
        xres_ref = self.results["task_reference_f_bloodflow"]

        # the change of the steady state clearance of the infusion against the
        # reference, per draw in a run over the draws (the draws of the scan
        # and of the reference are aligned by the dimension of the draws)
        ratio = (
            100
            * end_values(xres, "CLinfusion_icg")
            / end_values(xres_ref, "CLinfusion_icg")
        )
        x = 100 * self.scan_values(xres, "f_bloodflow")
        run = self.uncertainty
        if run is None or run.id not in ratio.dims:
            values = np.asarray(ratio.values, dtype=float)
            lower = upper = None
        else:
            axis = ratio.dims.index(run.id)
            array = np.asarray(ratio.values, dtype=float)
            values = np.nanmedian(array, axis=axis)
            lower = np.nanquantile(array, run.quantiles[0], axis=axis)
            upper = np.nanquantile(array, run.quantiles[1], axis=axis)
        self.plot_band(
            plot, x, values, lower, upper, color="black", label="Blood flow scan"
        )

        # data
        for (group, _, time), (label, marker, fill) in self.series.items():
            dset = self._datasets[self._sid(group, time)]
            plot.curve(
                dset["hbf_percent"].to_numpy(),
                dset["icg_cl_percent"].to_numpy(),
                marker=marker,
                line="none",
                color="black" if fill == "white" else fill,
                marker_fill=fill,
                label=label,
            )

        return {"fig_1": chart}
