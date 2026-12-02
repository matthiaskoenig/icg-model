"""Dependency of the pharmacokinetic parameters of indocyanine green on liver volume."""

from typing import override

import numpy as np
from sbmlsim import Q
from sbmlsim.data import DataSet
from sbmlsim.plot.chart import Chart, ChartAxis
from sbmlsim.simulation import Dimension, Scan

from pkdb_models.models.icg.experiments.base_experiment import ICGSimulationExperiment
from pkdb_models.models.icg.experiments.fig_templates import base_chart, errorbar


class ICGPKLiverVolumeScan(ICGSimulationExperiment):
    """Dependency of the pharmacokinetic parameters on the liver volume.

    The liver volume is scanned in every stage of cirrhosis and compared to the
    data of Roberts1976, Haimerl2016 and Hashimoto2000.
    """

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}
        # Fig 1: the clearance of indocyanine green (y) against the liver
        # volume (x) of every subject
        df = self.load_dataframe("Fig1", study="Roberts1976")
        dsets["Roberts1976_Fig1"] = DataSet.from_df(
            df[df.label == "ICG_Cl_vs_Liver_Volume"], self.ureg
        )

        # the groups in the order of the figures, the control first
        groups = {
            "Hashimoto2000": ["controls", "cirrhosis"],
            "Haimerl2016": ["controls", "ctpa", "ctpb", "ctpc"],
        }
        for study, study_groups in groups.items():
            df = self.load_dataframe("Tab1", study=study)
            for measurement in df.measurement_type.unique():
                df_subset = (
                    df[df.measurement_type == measurement]
                    .set_index("group")
                    .loc[study_groups]
                    .reset_index()
                )
                dset = DataSet.from_df(df_subset, self.ureg)
                dsets[self.to_sid(f"{study}_Tab1_{measurement}")] = dset

        return dsets

    @override
    def simulations(self) -> dict[str, Scan]:
        tcs = self.cirrhosis_timecourses()
        return {
            self.to_sid(f"scan_FVli_{key}"): Scan(
                simulation=tcs[key],
                dimensions=[
                    Dimension(
                        "dim_vli",
                        values={
                            "FVli": Q(np.linspace(0.1, 1.9, num=20) * 0.021, "l/kg")
                        },
                    ),
                ],
            )
            for key in self.cirrhosis_map
        }

    @override
    def charts(self) -> dict[str, Chart]:
        self.pk_dfs = self.calculate_icg_pk()
        return self.fig_icgpk_vs_livervolume()

    def fig_icgpk_vs_livervolume(self) -> dict[str, Chart]:
        """Plot the pharmacokinetic parameters against the liver volume.

        Returns:
            The figures by id, `fig_<parameter>`.
        """
        figures = {}

        for pk_key in self.pk_scan_parameters:
            chart, plot = base_chart(
                x=ChartAxis(label="Liver volume [l]"),
                y=ChartAxis(
                    label=f"{self.pk_labels[pk_key]} [{self.pk_units[pk_key]}]",
                    min=-5 if pk_key == "thalf_kel" else None,
                    max=self.pk_limits[pk_key],
                ),
            )
            plot.rule(
                1.575, orientation="vertical", color="grey", line="dashed", width=1.5
            )

            for key in self.cirrhosis_map:
                sim_key = f"scan_FVli_{key}"
                xres = self.results[self.to_sid(f"task_{sim_key}")]
                df = self.pk_dfs[self.to_sid(sim_key)]

                x = self.scan_values(xres, "Vli", "l")
                self.plot_pk(
                    plot,
                    x,
                    df,
                    pk_key,
                    self.pk_units[pk_key],
                    color=self.cirrhosis_colors[key],
                    label=key,
                )

            if pk_key == "cl_kel":
                # the clearances of Roberts1976 (700 - 1700 ml/min) are taken
                # as blood clearances, the plasma clearance with the hematocrit
                # of the model
                hct = float(np.asarray(xres["HCT"].values).flat[0])
                x_data = self._datasets["Roberts1976_Fig1"]["x"] / 1000
                y_data = self._datasets["Roberts1976_Fig1"]["y"] * (1 - hct)
                errorbar(
                    plot,
                    x_data,
                    y_data,
                    color="black",
                    marker="square",
                    label="Roberts 1976 controls",
                )
                errorbar(
                    plot,
                    np.mean(x_data),
                    np.mean(y_data),
                    xerr=np.std(x_data),
                    yerr=np.std(y_data),
                    color="black",
                    marker="square",
                )

            if pk_key == "icgpdr":
                lv_dset = self._datasets["Haimerl2016_Tab1_liver_volume"]
                pdr_dset = self._datasets["Haimerl2016_Tab1_pdr"]
                x_data = lv_dset["mean"].to_numpy() / 1000  # ml->l
                x_sd = lv_dset["mean_sd"].to_numpy() / 1000  # ml->l
                y_data = pdr_dset["mean"].to_numpy()
                y_sd = pdr_dset["mean_sd"].to_numpy()
                errorbar(
                    plot,
                    x_data[0],
                    y_data[0],
                    xerr=x_sd[0],
                    yerr=y_sd[0],
                    marker="square",
                    color="black",
                    label="Haimerl 2016 controls",
                )
                for k, color in enumerate(list(self.cirrhosis_colors.values())[1:]):
                    errorbar(
                        plot,
                        x_data[k + 1],
                        y_data[k + 1],
                        xerr=x_sd[k + 1],
                        yerr=y_sd[k + 1],
                        marker="square",
                        color=color,
                        label="Haimerl 2016 CTP A-C" if k == 0 else None,
                    )

            if pk_key in ["icgpdr", "icgr15"]:
                lv_dset = self._datasets["Hashimoto2000_Tab1_liver_volume"]
                x_data = lv_dset["mean"].to_numpy() / 1000  # ml->l
                x_sd = lv_dset["mean_sd"].to_numpy() / 1000  # ml->l
                if pk_key == "icgpdr":
                    pdr_dset = self._datasets["Hashimoto2000_Tab1_kel"]
                    y_data = pdr_dset["mean"].to_numpy() * 100  # kel -> pdr
                    y_sd = pdr_dset["mean_sd"].to_numpy() * 100  # kel -> pdr
                else:
                    r15_dset = self._datasets["Hashimoto2000_Tab1_retention_ratio"]
                    y_data = r15_dset["mean"].to_numpy()
                    y_sd = r15_dset["mean_sd"].to_numpy()
                errorbar(
                    plot,
                    x_data[0],
                    y_data[0],
                    xerr=x_sd[0],
                    yerr=y_sd[0],
                    marker="diamond",
                    color="black",
                    label="Hashimoto 2000 controls",
                )
                errorbar(
                    plot,
                    x_data[1],
                    y_data[1],
                    xerr=x_sd[1],
                    yerr=y_sd[1],
                    marker="diamond",
                    color="purple",
                    label="Hashimoto 2000 cirrhosis",
                )

            figures[f"fig_{pk_key}"] = chart
        return figures
