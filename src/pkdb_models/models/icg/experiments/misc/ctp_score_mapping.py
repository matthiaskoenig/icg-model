"""Mapping of the Child-Turcotte-Pugh score on the degree of cirrhosis."""

import logging
from typing import ClassVar, override

import numpy as np
import pandas as pd
from sbmlsim import Q
from sbmlsim.data import DataSet
from sbmlsim.plot.chart import Chart, ChartAxis
from sbmlsim.simulation import Dimension, Scan

from pkdb_models.models.icg.experiments.base_experiment import ICGSimulationExperiment
from pkdb_models.models.icg.experiments.fig_templates import (
    base_chart,
    scan_colors,
    scatter,
)

logger = logging.getLogger(__name__)


class CTPscoremapping(ICGSimulationExperiment):
    """Mapping of the CTP score on the degree of cirrhosis (`f_cirrhosis`).

    The pharmacokinetic parameters of a scan of the degree of cirrhosis are
    compared to the parameters of the CTP classes of Figg1995, Moeller1998,
    Moeller2018 and Herold2001. The mean body weight of Moeller1998 is 73 kg.
    """

    sampling: ClassVar[np.ndarray] = np.linspace(0, 0.9, num=50)

    #: the CTP score or class of the groups of the studies; the scores of
    #: Figg1995 are the means of the Pugh scores of the groups (Fig 1)
    ctps: ClassVar[dict[str, dict[str, str | float]]] = {
        "Figg1995": {
            "Controls": 5.0,
            "Mild_cirrhosis": 6.0,
            "Moderate_cirrhosis": 8.5,
            "Severe_cirrhosis": 11.0,
        },
        "Herold2001": {"Child_A": "A", "Child_B": "B", "Child_C": "C"},
        "Moeller1998": {"Child_A": "A", "Child_B": "B", "Child_C": "C"},
        "Moeller2018": {
            "Controls": "Controls",
            "Child_A": "A",
            "Child_B": "B",
            "Child_C": "C",
        },
    }

    def _group_means(self, df: pd.DataFrame, study: str) -> pd.DataFrame:
        """Get the means of the groups of a study with their CTP, in the order of `ctps`."""
        groups = self.ctps[study]
        df = df[df.individual.isna()].set_index("group").loc[list(groups)]
        return df.reset_index().assign(ctp=list(groups.values()))

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}

        # Figg1995: the means of the groups (Fig 1) and the subjects (the
        # scatter of the clearance and the Pugh score), the group of a subject
        # from its characteristics
        df = self.load_dataframe("Fig1", study="Figg1995")
        dsets["Figg1995_Fig1mean"] = DataSet.from_df(
            self._group_means(df, "Figg1995"), self.ureg
        )
        df = self.load_dataframe("Fig1Scatter", study="Figg1995")
        df_individuals = self.load_dataframe("TabIndividuals", study="Figg1995")
        groups = df_individuals.drop_duplicates("name").set_index("name").group
        df["group"] = df.individual.map(groups)
        for group in self.ctps["Figg1995"]:
            dsets[f"Figg1995_Fig1_{group}"] = DataSet.from_df(
                df[df.group == group], self.ureg
            )

        # Herold2001: the means of the classes (Fig 1)
        df = self.load_dataframe("Fig1", study="Herold2001")
        dsets["Herold2001_Fig1mean"] = DataSet.from_df(
            self._group_means(df, "Herold2001"), self.ureg
        )

        # Moeller1998: the plasma clearance per body weight of 73 kg
        df = self.load_dataframe("Tab2", study="Moeller1998")
        dset = DataSet.from_df(
            self._group_means(df[df.measurement_type == "clearance"], "Moeller1998"),
            self.ureg,
        )
        # FIXME: mean and mean_sd converted from l/min to meter^3/kilogram/second
        dset.unit_conversion("mean", factor=1000 * 60 * 1000 / Q(73, "kg"))
        dsets["Moeller1998_Tab2"] = dset

        # Moeller2018: every parameter, a data set holds the rows of one
        # measurement in its unit
        df = self.load_dataframe("Tab2", study="Moeller2018")
        for measurement in df.measurement_type.unique():
            df_subset = df[df.measurement_type == measurement]
            groups_measured = [
                group
                for group in self.ctps["Moeller2018"]
                if group in set(df_subset.group)
            ]
            df_subset = df_subset.set_index("group").loc[groups_measured].reset_index()
            df_subset["ctp"] = [self.ctps["Moeller2018"][g] for g in groups_measured]
            dsets[self.to_sid(f"Moeller2018_Tab2_{measurement}")] = DataSet.from_df(
                df_subset, self.ureg
            )

        return dsets

    @override
    def simulations(self) -> dict[str, Scan]:
        return {
            "scan_cirrhosis": Scan(
                simulation=self.normal_timecourse(),
                dimensions=[
                    Dimension(
                        "dim_cirrhosis",
                        values={
                            **self.cirrhosis_scan_changes(num=50),
                        },
                    ),
                ],
            )
        }

    @override
    def charts(self) -> dict[str, Chart]:
        self.pk_dfs = self.calculate_icg_pk()
        return self.fig_icgpk_vs_cirrhosis()

    def fig_icgpk_vs_cirrhosis(self) -> dict[str, Chart]:
        """Map the CTP classes on the degree of cirrhosis.

        Every CTP class of the data is mapped on the degree of cirrhosis of the
        scan with the closest pharmacokinetic parameter. The mean of the
        mappings of the parameters is the degree of cirrhosis of a CTP class.

        Returns:
            The figures by id, `fig_<parameter>` of the mappings of the
            parameters and `fig_mapping` of the CTP classes.
        """
        figures = {}
        markers = ["square", "triangle", "diamond", "circle"]

        figg1995_groups = [
            "Controls",
            "Mild_cirrhosis",
            "Moderate_cirrhosis",
            "Severe_cirrhosis",
        ]

        # the data, its label and the unit of every parameter
        data_map: dict[str, tuple[pd.DataFrame, str, str]] = {
            "thalf_kel": (
                self._datasets["Moeller2018_Tab2_thalf"],
                "Moeller 2018",
                "min",
            ),
            "kel": (
                pd.concat(
                    [
                        self._datasets["Moeller2018_Tab2_kel"],
                        self._datasets["Herold2001_Fig1mean"],
                    ]
                ),
                "Moeller 2018 & Herold 2001",
                "1/min",
            ),
            "icgr15": (
                self._datasets["Moeller2018_Tab2_retention_ratio"],
                "Moeller 2018",
                "%",
            ),
            "cl_kel": (
                pd.concat(
                    [
                        self._datasets["Figg1995_Fig1mean"],
                        self._datasets["Moeller1998_Tab2"],
                    ]
                ),
                "Figg 1995 & Moeller 1998",
                "ml/min/kg",
            ),
        }

        # f_cirrhosis of every CTP score or class (A, B, C, ...) by parameter
        ctp_vs_f_dict: dict[str, dict[str | float, float]] = {}
        scan_label = "Scan: cirrhosis"

        for pk_key, (dset, data_label, unit) in data_map.items():
            chart, plot = base_chart(
                # the annotations reach beyond the data at the right, the axis
                # holds them
                x=ChartAxis(label="Degree of cirrhosis [-]", frame=(0.0, 1.0)),
                y=ChartAxis(label=f"{self.pk_labels[pk_key]} [{unit}]", min=0),
                legend_loc="lower left" if pk_key == "kel" else None,
                legend_order=[scan_label, *self.cirrhosis_colors, data_label],
            )

            # cirrhosis scan, the median and the band of the draws in a run
            # over them; the clearance per body weight of 75 kg
            df = self.pk_dfs["scan_cirrhosis"]
            x = np.asarray(self.sampling, dtype=float)
            per_kg = 75.0 if pk_key == "cl_kel" else 1.0
            y, lower, upper = self.pk_band(
                df, pk_key, "ml/min" if pk_key == "cl_kel" else unit
            )
            y = y / per_kg

            # ctp mapping: the degree of cirrhosis of the scan with the closest
            # parameter of every CTP score or class
            pk_vec = dset["mean"]
            x_indices = [int(np.nanargmin(np.abs(y - value))) for value in pk_vec]
            x_values: dict[str | float, float] = {
                ctp: x[x_index]
                for ctp, x_index in zip(dset["ctp"], x_indices, strict=True)
            }

            # the elements in the order of matplotlib's layers: the line of the
            # scan and the vertical lines below the band of the draws, the
            # points of the scan, the data and the stages of cirrhosis on top
            plot.curve(x, y, color="C0", width=1.5)
            for value, x_index in zip(pk_vec, x_indices, strict=True):
                plot.curve(
                    [x[x_index], x[x_index]],
                    [0, value],
                    color="dimgrey",
                    line="dashed",
                    width=2,
                )
            if lower is not None and upper is not None:
                plot.band(
                    x,
                    lower / per_kg,
                    upper / per_kg,
                    color="black",
                    fill_opacity=self.band_alpha,
                    line="none",
                )
            scatter(plot, x, y, scan_colors(x), label=scan_label)

            for value, sd, x_index in zip(
                pk_vec, dset["mean_sd"], x_indices, strict=True
            ):
                label = data_label if value == pk_vec.iloc[0] else None
                plot.curve(
                    [x[x_index]],
                    [value],
                    yerr=[sd],
                    error_cap=3,
                    error_width=2,
                    color="black",
                    marker="square",
                    line="none",
                    label=label,
                    legend=label,
                )

            # individual data points
            individual_max: list[float] = []
            if pk_key == "cl_kel":
                x_vec = np.array(list(x_values.values()))  # for subscriptability
                for k, group in enumerate(figg1995_groups):
                    individual_dset = self._datasets[
                        self.to_sid(f"Figg1995_Fig1_{group}")
                    ]
                    # the axis of the clearance (pkdb_data has the
                    # clearance on x, the figure on y)
                    axis = (
                        "x"
                        if individual_dset["x_measurement_type"].iloc[0] == "clearance"
                        else "y"
                    )
                    y_individual = individual_dset.get_quantity(axis).magnitude
                    individual_max.append(float(np.nanmax(y_individual)))
                    plot.curve(
                        np.full(len(y_individual), x_vec[k]),
                        y_individual,
                        line="none",
                        color="black",
                        marker="square",
                        size=3,
                    )

            x_stars = list(self.cirrhosis_map.values())
            y_stars = np.interp(x_stars, x, y)
            for k, (key, color) in enumerate(self.cirrhosis_colors.items()):
                plot.curve(
                    [x_stars[k]],
                    [y_stars[k]],
                    marker="star",
                    line="none",
                    size=20,
                    color=color,
                    label=key,
                    legend=key,
                )

            # annotations, only those at a position inside the limits which
            # matplotlib takes from the data (its margins of 5 %): matplotlib
            # leaves out an annotation at a position outside of the axes and
            # draws the others whole, beyond the edge of the panel too
            x_low, x_high = x.min() - 0.05 * np.ptp(x), x.max() + 0.05 * np.ptp(x)
            y_high = 1.05 * max(
                float(np.nanmax(y)),
                float(np.nanmax(pk_vec + dset["mean_sd"])),
                *([] if upper is None else [float(np.nanmax(upper / per_kg))]),
                *individual_max,
            )
            for ctp, value, sd, count, x_index in zip(
                dset["ctp"],
                pk_vec,
                dset["mean_sd"],
                dset["count"],
                x_indices,
                strict=True,
            ):
                if pk_key in ["icgr15", "thalf_kel"]:
                    xy = (x[x_index] - 0.09, value + sd + 0.8)
                elif pk_key == "kel":
                    xy = (x[x_index] + 0.02, value + sd)
                elif ctp in [5.0, 6.0, "A", "B"]:
                    xy = (x[x_index], value + sd + 0.6)
                elif ctp == "C":
                    xy = (x[x_index] + 0.005, value - sd + 0.5)
                elif ctp == 8.5:
                    xy = (x[x_index], value + sd + 0.7)
                else:
                    xy = (x[x_index], value + sd)
                if x_low <= xy[0] <= x_high and 0 <= xy[1] <= y_high:
                    plot.text(
                        *xy,
                        f"CTP: {ctp} (n={count})",
                        size=10,
                        color="black",
                        clip=False,
                    )

            ctp_vs_f_dict[pk_key] = x_values
            figures[f"fig_{pk_key}"] = chart

        # ctp vs f_cirrhosis plot:
        mean_dict: dict[str | float, list[float]] = {
            "Controls": [],
            "A": [],
            "B": [],
            "C": [],
        }
        classes = [str(key) for key in mean_dict]
        chart_mapping, plot = base_chart(
            x=ChartAxis(label="Degree of cirrhosis [-]"),
            y=ChartAxis(
                label="CTP-class",
                scale="category",
                categories=classes,
                min=-0.2,
                # the upper margin of matplotlib
                max=3.2,
            ),
        )

        for value_dict in ctp_vs_f_dict.values():
            # only the CTP classes, not the CTP scores
            for key in list(value_dict):
                if isinstance(key, float):
                    del value_dict[key]

            for key, value in value_dict.items():
                mean_dict[key].append(value)

        means = [np.mean(values) for values in mean_dict.values()]
        sds = [np.std(values) for values in mean_dict.values()]
        logger.info(
            "f_cirrhosis of the CTP classes (mean, SD): %s",
            {
                key: (mean, sd)
                for key, mean, sd in zip(mean_dict, means, sds, strict=True)
            },
        )

        # the line of the means, the stages of cirrhosis and their vertical
        # lines below the mappings of the parameters
        plot.curve(means, np.arange(len(means)), color="black", width=1.5)
        for k, key in enumerate(self.cirrhosis_map):
            if k != 0:
                plot.curve(
                    [means[k]],
                    [k],
                    xerr=[sds[k]],
                    error_width=1.5,
                    color=self.cirrhosis_colors[key],
                    marker="star",
                    size=20,
                    width=1.5,
                )
            plot.curve(
                [means[k], means[k]],
                [-1, k],
                color=self.cirrhosis_colors[key],
                line="dashed",
                width=2,
            )

        for (pk_key, value_dict), marker in zip(
            ctp_vs_f_dict.items(), markers, strict=True
        ):
            plot.curve(
                list(value_dict.values()),
                [str(key) for key in value_dict],
                color="black",
                line="none",
                marker=marker,
                label=self.pk_labels[pk_key],
            )
        plot.curve(
            [means[0]],
            [0],
            xerr=[sds[0]],
            error_width=1.5,
            color="black",
            label="Mean±SD",
            marker="star",
            size=20,
            width=1.5,
        )

        # position of the label of every stage of cirrhosis
        label_offsets = {
            "Control": (-0.09, 0.1),
            "Mild cirrhosis": (-0.2, 0.1),
            "Moderate cirrhosis": (-0.31, 0.1),
        }
        # only the labels at a position inside the limits which matplotlib
        # takes from the data (its margins of 5 %), drawn whole as matplotlib
        # draws its annotations (see above)
        x_data = [
            *(v for value_dict in ctp_vs_f_dict.values() for v in value_dict.values()),
            *(m - sd for m, sd in zip(means, sds, strict=True)),
            *(m + sd for m, sd in zip(means, sds, strict=True)),
        ]
        x_low = min(x_data) - 0.05 * (max(x_data) - min(x_data))
        for k, key in enumerate(self.cirrhosis_map):
            dx, dy = label_offsets.get(key, (-0.25, 0.08))
            if means[k] + dx >= x_low:
                plot.text(
                    means[k] + dx, k + dy, key, size=12, color="black", clip=False
                )

        figures["fig_mapping"] = chart_mapping

        return figures
