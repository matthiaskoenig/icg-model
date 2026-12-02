"""Dependency of the pharmacokinetic parameters of indocyanine green on bilirubin."""

from typing import override

from sbmlsim.plot.chart import Chart, ChartAxis
from sbmlsim.simulation import Dimension, Scan

from pkdb_models.models.icg.experiments.base_experiment import ICGSimulationExperiment
from pkdb_models.models.icg.experiments.fig_templates import base_chart


class ICGPKBilirubinScan(ICGSimulationExperiment):
    """Dependency of the pharmacokinetic parameters on the plasma bilirubin.

    The bilirubin concentration is scanned in every stage of cirrhosis.
    """

    @override
    def simulations(self) -> dict[str, Scan]:
        tcs = self.cirrhosis_timecourses()
        return {
            self.to_sid(f"scan_bilirubin_{key}"): Scan(
                simulation=tcs[key],
                dimensions=[
                    Dimension(
                        "dim_bil",
                        values=self.bilirubin_scan_changes(start=-3, stop=-0.5),
                    )
                ],
            )
            for key in self.cirrhosis_map
        }

    @override
    def charts(self) -> dict[str, Chart]:
        self.pk_dfs = self.calculate_icg_pk()
        return self.fig_icgpk_vs_bil()

    def fig_icgpk_vs_bil(self) -> dict[str, Chart]:
        """Plot the pharmacokinetic parameters against the plasma bilirubin.

        Returns:
            The figures by id, `fig_bil_cir<parameter>`.
        """
        figures = {}

        for pk_key in self.pk_scan_parameters:
            chart, plot = base_chart(
                x=ChartAxis(
                    label=f"Plasma bilirubin [{self.unit_bilirubin}]", scale="log"
                ),
                y=ChartAxis(
                    label=f"{self.pk_labels[pk_key]} [{self.pk_units[pk_key]}]",
                    max=self.pk_limits[pk_key],
                ),
            )
            plot.rule(
                0.02, orientation="vertical", color="grey", line="dashed", width=1.5
            )
            for key in self.cirrhosis_map:
                sim_key = f"scan_bilirubin_{key}"
                xres = self.results[self.to_sid(f"task_{sim_key}")]
                df = self.pk_dfs[self.to_sid(sim_key)]

                x = self.scan_values(xres, "[LI__bil_ext]", self.unit_bilirubin)
                self.plot_pk(
                    plot,
                    x,
                    df,
                    pk_key,
                    self.pk_units[pk_key],
                    color=self.cirrhosis_colors[key],
                    label=key,
                )

            figures[f"fig_bil_cir{pk_key}"] = chart
        return figures
