"""Reference timecourse of indocyanine green with its parameter sensitivity."""

from typing import NamedTuple, override

import numpy as np
import pandas as pd
from sbmlsim import Q
from sbmlsim.data import Data
from sbmlsim.plot.chart import Chart, ChartAxis, ChartPlot
from sbmlsim.result import ScanResult
from sbmlsim.result.scan import point_band, point_timecourse
from sbmlsim.simulation import Scan, Simulation

from pkdb_models.models.icg import MODEL
from pkdb_models.models.icg.experiments.base_experiment import ICGSimulationExperiment
from pkdb_models.models.icg.experiments.fig_templates import INCH, base_chart
from pkdb_models.models.icg.icg_pk import PK_SELECTIONS

#: the label of the reference point of a local design (`sampling.local`), the
#: dimension `dim_sens` of a sensitivity scan (`with_sensitivity`)
REFERENCE = "reference"


def perturbed_points(xres: ScanResult) -> ScanResult:
    """Get the perturbed points of a sensitivity scan, without its reference.

    Raises:
        KeyError: if the scan has no reference point.
    """
    return ScanResult(xres.ds.drop_sel(dim_sens=REFERENCE))


def _convert(values: np.ndarray, unit: str, target: str) -> np.ndarray:
    """Convert values of a unit into a target unit."""
    return np.asarray(Q(np.asarray(values, dtype=float), unit).to(target).magnitude)


class Panel(NamedTuple):
    """A panel of the reference timecourse."""

    label: str
    unit: str
    keys: list[str]
    colors: list[str]


class Sensitivity(NamedTuple):
    """The range of the parameter sensitivity of a timecourse."""

    mean: np.ndarray
    sd: np.ndarray
    min: np.ndarray
    max: np.ndarray

    def fill(self, plot: ChartPlot, t_vec: np.ndarray, color: str) -> None:
        """Fill the mean +- SD and the minimum to maximum of the sensitivity.

        Args:
            plot: the panel to plot in.
            t_vec: the time of the timecourse.
            color: the color of the timecourse.
        """
        for low, high in [
            (self.mean - self.sd, self.mean + self.sd),
            (self.min, self.max),
        ]:
            plot.band(t_vec, low, high, color=color, fill_opacity=0.1, line="none")


class Line(NamedTuple):
    """A timecourse of a panel with the range of its sensitivity."""

    time: np.ndarray
    values: np.ndarray
    band: Sensitivity
    color: str
    label: str | None


class ReferenceTimecourse(ICGSimulationExperiment):
    """Reference timecourse of an individual.

    The timecourses of an intravenous bolus of 37.5 mg and of an infusion of
    1 mg/min, with the range of the parameter sensitivity, and the
    pharmacokinetic parameters of the reference, which are written to
    `results/reference/ReferenceTimecourse/referencevalues.tsv`. In a run over
    the draws of the fitted parameters (`--uncertainty`) the band of the draws
    takes the place of the parameter sensitivity (which is not simulated), and
    the parameters are the median and the quantiles of the draws
    (`referencevalues_uncertainty.tsv`).
    """

    @override
    def simulations(self) -> dict[str, Simulation | Scan]:
        simulations = self.simulation_icg()
        if self.uncertainty is not None:
            return simulations
        # the reference of the pharmacokinetic parameters has no sensitivity
        scans = self.with_sensitivity(
            {k: v for k, v in simulations.items() if k != "icg_iv_reference"}
        )
        return {**simulations, **scans}

    @override
    def data(self) -> dict[str, Data]:
        # the sensitivity scans record only what the figures and the
        # pharmacokinetic parameters read
        keys = [key for panel in self.panels().values() for key in panel.keys]
        self.add_selections_data(selections=[*PK_SELECTIONS, *keys])
        return {}

    def simulation_icg(self) -> dict[str, Simulation | Scan]:
        """Get the simulations of the intravenous bolus and the infusion.

        Returns:
            The simulations by key.
        """
        return {
            "icg_iv": self.normal_timecourse(end=600),
            "icg_inf": Simulation(
                time_unit="min",
                end=1500,
                preinit_changes={
                    **self.default_changes(),
                    "Ri_icg": Q(1.0, "mg/min"),
                },
            ),
            "icg_iv_reference": self.normal_timecourse(end=40),
            "icg_iv_short": self.normal_timecourse(end=40),
        }

    @override
    def charts(self) -> dict[str, Chart]:
        figures = self.figure_inset()
        self.write_reference_pk_parameters()
        return figures

    def panels(self) -> dict[str, Panel]:
        """Get the panels of the timecourses by plot.

        The keys of the panels are the selections the figures read.
        """
        return {
            "plot1": Panel(
                label=f"ICG (plasma) [{self.unit_icg}]",
                unit=self.unit_icg,
                keys=["[Cve_icg]"],
                colors=["black"],
            ),
            "plot2": Panel(
                label=f"ICG [{self.unit_icg}]",
                unit=self.unit_icg,
                keys=["[Car_icg]", "[Chv_icg]"],
                colors=["red", "blue"],
            ),
            "plot3": Panel(
                label="Extraction ratio [-]",
                unit=self.unit_er,
                keys=["ER_icg"],
                colors=["black"],
            ),
            "plot4": Panel(
                label=f"ICG (liver) [{self.unit_icg}]",
                unit=self.unit_icg,
                keys=["[LI__icg]"],
                colors=["black"],
            ),
            "plot5": Panel(
                label=f"Bile excretion rate [{self.unit_bile_rate}]",
                unit=self.unit_bile_rate,
                keys=["LI__ICGLI2BI"],
                colors=["black"],
            ),
        }

    def figure_inset(self) -> dict[str, Chart]:
        """Plot the timecourses with the range of the parameter sensitivity.

        The panels of the liver and the bile excretion have an inset with the
        whole timecourse.

        Returns:
            The figures by id, `<simulation>_<panel>`.
        """
        figures: dict[str, Chart] = {}

        for sim_key in ["icg_iv", "icg_inf"]:
            for plot_key, panel in self.panels().items():
                lines = self._lines(sim_key, panel)
                # the y labels only on the bolus, the panels of the infusion
                # are next to them in the thesis
                ylabel = panel.label if sim_key == "icg_iv" else None
                figures[f"{sim_key}_{plot_key}"] = self._chart(plot_key, ylabel, lines)
        return figures

    def _lines(self, sim_key: str, panel: Panel) -> list[Line]:
        """Get the timecourses of a panel with the range of their sensitivity.

        Args:
            sim_key: the simulation, `icg_iv` or `icg_inf`.
            panel: the panel.

        Returns:
            The timecourses of the keys of the panel.
        """
        labels = {"[Car_icg]": "Arterial ICG", "[Chv_icg]": "Hepatic venous ICG"}
        xres = self._results[f"task_{sim_key}"]
        # the perturbed points of the sensitivity scan, as sbmlsim 0.8 had
        # them; without a sensitivity scan in a run over the draws
        xres_sens = (
            perturbed_points(self._results[f"task_{sim_key}_sensitivity"])
            if self.uncertainty is None
            else None
        )
        uinfo = xres.units
        lines = []
        for key, color in zip(panel.keys, panel.colors, strict=True):
            run = self.uncertainty
            if run is None:
                time, values = point_timecourse(xres, key)
            else:
                time, lower, values, upper = point_band(
                    xres, key, across=run.id, quantiles=run.quantiles
                )
            # the time in the unit of the model [min]
            t_vec = np.asarray(time, dtype=float)
            key_vec = _convert(values, uinfo[key], panel.unit)

            if xres_sens is None:
                # the band of the draws of the fitted parameters
                band = Sensitivity(
                    key_vec,
                    key_vec * 0,
                    _convert(lower, uinfo[key], panel.unit),
                    _convert(upper, uinfo[key], panel.unit),
                )
            else:
                # mean, sd, min and max of the sensitivity simulations over
                # the sensitivity dimension at every time of the reference,
                # interpolated between their own steps
                sens_values = (
                    xres_sens.interpolate(time)[key]
                    .transpose("time", "dim_sens")
                    .values
                )
                band = Sensitivity(
                    *(
                        _convert(v, uinfo[key], panel.unit)
                        for v in (
                            sens_values.mean(axis=1),
                            sens_values.std(axis=1),
                            sens_values.min(axis=1),
                            sens_values.max(axis=1),
                        )
                    )
                )
            lines.append(Line(t_vec, key_vec, band, color, labels.get(key)))
        return lines

    def _chart(self, plot_key: str, ylabel: str | None, lines: list[Line]) -> Chart:
        """Get the chart of a panel, the first 30 min of the timecourses.

        The panels of the liver (`plot4`) and the bile excretion (`plot5`)
        have an inset of 3 x 1.7 inches in their upper part with the whole
        timecourses.

        Args:
            plot_key: the panel, `plot1` to `plot5`.
            ylabel: the label of the y axis, `None` for none.
            lines: the timecourses of the panel.

        Returns:
            The chart.
        """
        y_max = {"plot3": 1.0, "plot4": 50.0, "plot5": 0.1}.get(plot_key)
        chart, plot = base_chart(
            x=ChartAxis(
                label="Time [min]" if plot_key == "plot5" else None, min=-1, max=30
            ),
            y=ChartAxis(label=ylabel, min=None if y_max is None else 0.0, max=y_max),
            # the legend of the arterial and the hepatic venous ICG
            legend=plot_key == "plot2",
        )
        plots = [plot]
        if plot_key in ("plot4", "plot5"):
            # the inset in fractions of the panel of 4.65 x 4.62 inches (the
            # axes of a figure of 6 x 6 inches) from its lower left corner
            x0 = 0.1 if plot_key == "plot4" else 0.11
            panel_width, panel_height = 0.775 * 6 * INCH, 0.77 * 6 * INCH
            rect = (x0, 0.6, 3 * INCH / panel_width, 1.7 * INCH / panel_height)
            # the frame of all four sides of matplotlib's inset axes
            plots.append(
                chart.plot(inset=(plot, rect), legend=False, frame_color="black")
            )
        for line in lines:
            for target in plots:
                target.curve(
                    line.time,
                    line.values,
                    color=line.color,
                    width=1.5,
                    label=line.label if target is plot else None,
                )
                line.band.fill(target, t_vec=line.time, color=line.color)
        return chart

    def write_reference_pk_parameters(self) -> None:
        """Write the pharmacokinetic parameters of the reference.

        The parameters of the liver function test of the reference with the
        mean and SD of the parameter sensitivity are written to
        `results/reference/ReferenceTimecourse/referencevalues.tsv`; in a run
        over the draws the median and the quantiles of the draws to
        `referencevalues_uncertainty.tsv`.
        """
        parameters = ["thalf_kel", "icgpdr", "icgr15", "cl_kel"]
        directory = MODEL.results_dir / "reference" / "ReferenceTimecourse"
        directory.mkdir(parents=True, exist_ok=True)

        if self.uncertainty is not None:
            df_ref = self.calculate_icg_pk(scans=["icg_iv_reference"])[
                "icg_iv_reference"
            ]
            rows = []
            for pk_key in parameters:
                median, lower, upper = self.pk_band(
                    df_ref, pk_key, self.pk_units[pk_key]
                )
                rows.append(
                    {
                        "pk_key": pk_key,
                        "unit": self.pk_units[pk_key],
                        "median": median[0],
                        "lower": None if lower is None else lower[0],
                        "upper": None if upper is None else upper[0],
                    }
                )
            pd.DataFrame(rows).to_csv(
                directory / "referencevalues_uncertainty.tsv", sep="\t", index=False
            )
            return

        pk_dfs = self.calculate_icg_pk(
            scans=["icg_iv_reference", "icg_iv_short_sensitivity"]
        )
        df_ref = pk_dfs["icg_iv_reference"]
        # the perturbed points, without the reference of the local design, as
        # sbmlsim 0.8 had them: the rows are the points of the scan
        labels = self.results["task_icg_iv_short_sensitivity"].ds["dim_sens"].values
        df = pk_dfs["icg_iv_short_sensitivity"].set_axis(labels).drop(index=REFERENCE)
        d: dict[str, list[str | float]] = {
            "pk_key": [],
            "unit": [],
            "reference_value": [],
            "sensitivity_mean": [],
            "sensitivity_sd": [],
        }

        for pk_key in parameters:
            unit = self.pk_units[pk_key]
            source = str(df_ref[f"{pk_key}_unit"].iloc[0])
            pk_ref = Q(df_ref[pk_key].to_numpy(dtype=float), source).to(unit)
            pk_sens = Q(df[pk_key].to_numpy(dtype=float), source).to(unit)

            d["pk_key"].append(pk_key)
            d["unit"].append(unit)
            d["reference_value"].append(float(pk_ref.magnitude[0]))
            d["sensitivity_mean"].append(float(np.mean(pk_sens.magnitude)))
            d["sensitivity_sd"].append(float(np.std(pk_sens.magnitude)))

        pd.DataFrame(data=d).to_csv(directory / "referencevalues.tsv", sep="\t")
