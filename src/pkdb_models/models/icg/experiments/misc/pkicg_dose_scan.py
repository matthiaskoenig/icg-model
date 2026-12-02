"""Dependency of the pharmacokinetic parameters of indocyanine green on the dose."""

from typing import override

import numpy as np
from sbmlsim import Q
from sbmlsim.plot.chart import Chart, ChartAxis
from sbmlsim.simulation import Dimension, Scan

from pkdb_models.models.icg.experiments.base_experiment import ICGSimulationExperiment
from pkdb_models.models.icg.experiments.fig_templates import base_chart


class ICGPKDoseScan(ICGSimulationExperiment):
    """Dependency of the pharmacokinetic parameters on the intravenous dose.

    The dose is scanned in every stage of cirrhosis.
    """

    @override
    def simulations(self) -> dict[str, Scan]:
        # the scan sets the dose
        tcs = self.cirrhosis_timecourses(dose=None)
        return {
            self.to_sid(f"scan_dose_{key}"): Scan(
                simulation=tcs[key],
                dimensions=[
                    Dimension(
                        "dim_dose",
                        values={"IVDOSE_icg": Q(np.logspace(-2, 3, num=20), "mg")},
                    )
                ],
            )
            for key in self.cirrhosis_map
        }

    @override
    def charts(self) -> dict[str, Chart]:
        self.pk_dfs = self.calculate_icg_pk()
        return self.fig_icgpk_vs_dose()

    def fig_icgpk_vs_dose(self) -> dict[str, Chart]:
        """Plot the pharmacokinetic parameters against the dose.

        Returns:
            The figures by id, `fig_dose_cir<parameter>`.
        """
        figures = {}

        for pk_key in self.pk_scan_parameters:
            # the limits set before the curves: the axis from 0 to its top
            top = {"cl_kel": 830.0, "icgpdr": 30.0}.get(pk_key)
            chart, plot = base_chart(
                x=ChartAxis(
                    label=f"Dose [{self.unit_dose}]",
                    scale="log",
                    # every decade, as matplotlib
                    ticks=[10.0**e for e in range(-2, 4)],
                ),
                y=ChartAxis(
                    label=f"{self.pk_labels[pk_key]} [{self.pk_units[pk_key]}]",
                    min=None if top is None else 0.0,
                    max=top,
                ),
            )

            for key in self.cirrhosis_map:
                # get simulation results
                sim_key = f"scan_dose_{key}"
                xres = self.results[self.to_sid(f"task_{sim_key}")]
                df = self.pk_dfs[self.to_sid(sim_key)]

                x = self.scan_values(xres, "IVDOSE_icg", self.unit_dose)
                self.plot_pk(
                    plot,
                    x,
                    df,
                    pk_key,
                    self.pk_units[pk_key],
                    color=self.cirrhosis_colors[key],
                    label=key,
                )

            figures[f"fig_dose_cir{pk_key}"] = chart
        return figures
