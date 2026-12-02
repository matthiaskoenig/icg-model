"""Classification of the survival after hepatectomy (Koeller2021).

Classifiers for the prediction of the survival after hepatectomy based on
indocyanine green data. The following models are fitted

- data based models: survival ~ pre-operative ICG-R15 (Data1A), survival ~
  post-operative ICG-R15 of the data (Data1B) and survival ~ (pre-operative
  ICG-R15, resection rate) (Data2)
- PBPK based models: survival ~ post-operative ICG-R15 of the model (PBPK1)
  and survival ~ (f_cirrhosis, resection rate) (PBPK2)

The classification dataset is written by the experiment `ClassificationData`;
the figures and the results of the cross validation are written to
`RESULTS_PATH_CLASSIFICATION`. The figures are charts of sbmlsim: the ROC
curves, the metrics over the cutoff, the histogram with its inset and the
decision boundaries (filled contours).
"""

import logging
from collections import Counter
from pprint import pprint
from typing import NamedTuple, TypedDict

import numpy as np
import pandas as pd
from sbmlsim.plot.chart import Chart, ChartAxis, ChartPlot
from sklearn.metrics import (
    balanced_accuracy_score,
    confusion_matrix,
    f1_score,
    make_scorer,
    precision_score,
    recall_score,
    roc_auc_score,
    roc_curve,
)
from sklearn.model_selection import ShuffleSplit, cross_validate, train_test_split
from sklearn.svm import SVC

from pkdb_models.models.icg import RESULTS_PATH_CLASSIFICATION
from pkdb_models.models.icg.classification.classification_data import (
    CLASSIFICATION_DATASET_PATH,
)
from pkdb_models.models.icg.experiments.base_experiment import ICGSimulationExperiment

logger = logging.getLogger(__name__)

RANDOM_SEED = 42

#: the classification models with a single feature, the post-operative or
#: pre-operative ICG-R15
MODELS_1D = ("Data1A", "Data1B", "PBPK1")


class RocCurves(NamedTuple):
    """The ROC curves of a classification model."""

    #: the color of the model
    color: str
    #: the area under the ROC curve of the model fitted to all data
    auc: float
    #: the false positive rates of the mean ROC curve of the cross validation
    fpr: np.ndarray
    #: the mean true positive rates of the cross validation
    mean_tpr: np.ndarray
    #: the means minus the standard deviations
    lower_tpr: np.ndarray
    #: the means plus the standard deviations
    upper_tpr: np.ndarray
    #: the false positive rates of the model fitted to all data
    optimal_fpr: np.ndarray
    #: the true positive rates of the model fitted to all data
    optimal_tpr: np.ndarray


class ClassificationModel(TypedDict):
    """Classification model: the features of the classifier and the plot color."""

    features: list[str]
    color: str


def data_prep(df: pd.DataFrame) -> pd.DataFrame:
    """Prepare the classification dataset, the outcome `nonsurvival` as bool.

    Args:
        df: classification dataset, changed in place.

    Returns:
        The classification dataset.
    """
    pd.set_option("display.max_columns", None)
    pd.set_option("display.width", None)
    print("-" * 80, "\nData preparation\n", "-" * 80)

    df["nonsurvival"] = df["nonsurvival"].astype(bool)
    print(df.head())
    return df


def y_data(df: pd.DataFrame) -> np.ndarray:
    """Outcome (non-survival) of the patients."""
    return np.array(df["nonsurvival"])


def X_data(df: pd.DataFrame, features: list[str]) -> np.ndarray:
    """Features of the patients, one row per patient."""
    data = [df[feature] for feature in features]
    return np.array(data).T


def outcome_ids(df: pd.DataFrame) -> tuple[list[int], list[int]]:
    """Indices of the survivors and of the non-survivors.

    Args:
        df: classification dataset.

    Returns:
        The indices of the survivors and the indices of the non-survivors.
    """
    y = y_data(df)
    survivor_ids = [k for k, outcome in enumerate(y) if not outcome]
    nonsurvivor_ids = [k for k, outcome in enumerate(y) if outcome]
    return survivor_ids, nonsurvivor_ids


def histogram(df: pd.DataFrame, features: list[str], features_inset: list[str]) -> None:
    """Histogram of the post-operative ICG-R15 of survivors and non-survivors.

    The inset shows the histogram of the pre-operative ICG-R15.

    Args:
        df: classification dataset.
        features: feature of the histogram.
        features_inset: feature of the histogram in the inset.
    """
    survivor_ids, nonsurvivor_ids = outcome_ids(df)
    X = X_data(df=df, features=features)
    X_inset = X_data(df=df, features=features_inset)
    bins = np.linspace(0, 1, 21) * 100

    chart, plot = create_chart(
        xlabel="Postoperative ICG-R15 (predicted) [%]",
        ylabel="Count",
        size=(7.2, 6),
        model_description="PBPK1",
    )
    # the inset of 2.5 x 1.8 inches with its lower left corner at (0.53,
    # 0.45) of the panel of about 5.9 x 4.9 inches
    inset = chart.plot(
        inset=(plot, (0.53, 0.45, 2.5 / 5.9, 1.8 / 4.9)),
        x=ChartAxis(label="Preoperative ICG-R15 [%]"),
        y=ChartAxis(label="Count"),
        legend=False,
        # the frame of all four sides of matplotlib's inset axes
        frame_color="black",
    )
    for target, x in [(plot, X), (inset, X_inset)]:
        for ids, label, fill in [
            (survivor_ids, "Survivors", "white"),
            (nonsurvivor_ids, "Non-survivors", "#045a8d"),
        ]:
            counts, _ = np.histogram(x[ids].T.flatten() * 100, bins=bins)
            # the bins as bars with their edges, the rectangles of
            # matplotlib's `hist`, whose legend shows the edge of a bin
            target.bar(
                (bins[:-1] + bins[1:]) / 2,
                counts,
                bar_width=float(bins[1] - bins[0]),
                line="solid",
                width=1.0,
                color="black",
                fill=fill,
                opacity=0.7,
                label=label if target is plot else None,
            )
    label_plot(inset, "Data1A", fontsize=12, loc="upper right")

    chart.save(RESULTS_PATH_CLASSIFICATION / "histogram_PBPK1_Data1A.svg")


def metrics_vs_cutoff(
    cv: ShuffleSplit, X: np.ndarray, y: np.ndarray
) -> tuple[np.ndarray, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Evaluation metrics of the classification by a cutoff of a single feature.

    The patients with the feature at or above the cutoff are classified as
    non-survivors. The metrics are evaluated on the test data of the cross
    validation splits.

    Args:
        cv: cross validation splits.
        X: feature of the patients, one column.
        y: outcome of the patients.

    Returns:
        The cutoffs, the means of the metrics over the splits and the means
        plus and minus the standard deviations.
    """
    cutoffs = np.linspace(0.01, 1, 100)
    means = []
    sds = []
    for cutoff in cutoffs:
        cutoff_df = pd.DataFrame(
            [
                evaluation_metrics(y_true=y[test], y_pred=X[test][:, 0] >= cutoff)
                for _, test in cv.split(X, y)
            ]
        )
        means.append(cutoff_df.mean())
        sds.append(cutoff_df.std())
    metric_means = pd.DataFrame(means)
    metric_sds = pd.DataFrame(sds)

    return cutoffs, metric_means, metric_means + metric_sds, metric_means - metric_sds


def decision_boundary(
    classifier: SVC, plot: ChartPlot, stepsize: float = 0.002
) -> None:
    """Plot the decision boundary of a 2D classification.

    The non-survivors are blue and the survivors white, the bands of filled
    contours of the predictions on a grid of the features.

    Args:
        classifier: fitted classifier with two features in [0, 1].
        plot: panel to plot on.
        stepsize: step size of the grid of the features.
    """
    x_vec = np.arange(0, 1, stepsize)
    y_vec = np.arange(0, 1, stepsize)
    xx, yy = np.meshgrid(x_vec, y_vec)
    Z = classifier.predict(np.c_[xx.ravel(), yy.ravel()]).reshape(xx.shape)
    plot.contour(
        x_vec,
        y_vec,
        Z.astype(float),
        [-0.5, 0.5, 1.5],
        filled=True,
        # survival (0) white, non-survival (1) blue
        scale=[(0.0, "white"), (0.5, "white"), (0.5, "#045a8d"), (1.0, "#045a8d")],
    )


def get_cutoff(classifier: SVC) -> float:
    """Cutoff of a 1D classification.

    The classifier is evaluated on 1000 values in [0, 1].

    Args:
        classifier: fitted classifier with a single feature.

    Returns:
        The value before the first value (after the first one) which is
        classified as non-survival.

    Raises:
        ValueError: if no value is classified as non-survival.
    """
    cutoff_samples = np.linspace(0, 1, 1000)
    y_pred = classifier.predict(cutoff_samples.reshape(-1, 1))
    for k, cutoff in enumerate(cutoff_samples[:-1]):
        if y_pred[k + 1]:
            return float(cutoff)
    raise ValueError("No value in [0, 1] is classified as non-survival.")


def npv(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    """Negative predictive value (NPV), tn / (tn + fn).

    Args:
        y_true: true outcome.
        y_pred: predicted outcome.

    Returns:
        The negative predictive value, 1 without true negatives.
    """
    tn, _fp, fn, _tp = confusion_matrix(y_true=y_true, y_pred=y_pred).ravel()
    # FIXME: npv is not defined for tn, fn = 0
    if tn == 0:
        return 1  # fix for zero division
    return tn / (tn + fn)


def evaluation_metrics(
    y_true: np.ndarray,
    y_pred: np.ndarray,
    y_score: np.ndarray | None = None,
    ndigits: int = 3,
) -> dict[str, float]:
    """Evaluation metrics.

    -> precision, recall, sensitivity, specificity, F1-score (balanced methods,
       e.g. balanced accuracy, f1-score instead of f-score)
    -> matthews_corrcoef
    see:
    - https://scikit-learn.org/stable/modules/model_evaluation.html#
    - https://en.wikipedia.org/wiki/Confusion_matrixClassification
    - https://bmcgenomics.biomedcentral.com/articles/10.1186/s12864-019-6413-7

    Args:
        y_true: true outcome.
        y_pred: predicted outcome.
        y_score: score of the outcome, the ROC AUC is calculated if given.
        ndigits: digits the metrics are rounded to.

    Returns:
        The metrics by name.
    """
    metrics = {
        # unbalanced
        "precision": precision_score(y_true=y_true, y_pred=y_pred, zero_division=0),
        "recall": recall_score(y_true=y_true, y_pred=y_pred),
        # balanced
        "balanced_accuracy": balanced_accuracy_score(y_true=y_true, y_pred=y_pred),
        "f1": f1_score(y_true=y_true, y_pred=y_pred),
        "npv": npv(y_true=y_true, y_pred=y_pred),
    }
    if y_score is not None:
        metrics["roc_auc"] = roc_auc_score(y_true=y_true, y_score=y_score)
    return {k: round(v, ndigits=ndigits) for k, v in metrics.items()}


def mean_roc_curve(
    classifier: SVC, cv: ShuffleSplit, X: np.ndarray, y: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Mean ROC curve over the cross validation splits.

    The classifier is fitted to the train data of every split and the ROC
    curve of the test data is interpolated.

    Args:
        classifier: classifier, fitted on every split.
        cv: cross validation splits.
        X: features of the patients.
        y: outcome of the patients.

    Returns:
        The false positive rates, the mean true positive rates and the means
        plus and minus the standard deviations.
    """
    ip_fpr = np.linspace(start=0, stop=1, num=100)
    tprs = []

    # reusing the existing cross-validation splits
    for k, (train, test) in enumerate(cv.split(X, y)):
        classifier.fit(X[train], y[train])
        roc_y_score = classifier.predict_proba(X[test])[:, 1]
        fpr, tpr, _thresholds = roc_curve(y_true=y[test], y_score=roc_y_score)
        counts = Counter(fpr)
        for x, count in counts.items():
            if count > 1 and x < 1:
                for addition in np.linspace(0.001, count * 0.001, count):
                    fpr[list(fpr).index(x)] = x + addition
        ip_tpr = np.interp(x=ip_fpr, xp=fpr, fp=tpr)
        if ip_tpr[-1] != 1.0:
            logger.warning(
                "Interpolated ROC Curve #%s does not end at tpr=1, but instead at y=%s",
                k,
                ip_tpr[-1],
            )
        tprs.append(ip_tpr)

    mean_tpr = np.mean(tprs, axis=0)
    std_tpr = np.std(tprs, axis=0)
    upper_tpr = np.add(mean_tpr, std_tpr)
    lower_tpr = np.subtract(mean_tpr, std_tpr)
    return ip_fpr, mean_tpr, upper_tpr, lower_tpr


def label_plot(
    plot: ChartPlot, model_description: str, fontsize: int = 14, loc: str = "upper left"
) -> None:
    """Label the plot with the name of the classification model.

    The name in a framed box in a corner of the panel, matplotlib's
    `AnchoredText`.

    Args:
        plot: panel to label.
        model_description: name of the classification model.
        fontsize: font size of the label.
        loc: location of the label.
    """
    plot.text(None, None, model_description, loc=loc, size=fontsize, weight="bold")


#: the fonts of the charts of the classification
FONTS: dict[str, float | str] = {
    "label": ICGSimulationExperiment.font["size"],
    "label_weight": ICGSimulationExperiment.font["weight"],
    "tick": ICGSimulationExperiment.tick_font_size,
    "legend": ICGSimulationExperiment.legend_font_size,
}


def create_chart(
    xlabel: str = "xlabel",
    ylabel: str = "ylabel",
    size: tuple[float, float] = (6, 6),
    roc: bool = False,
    legend_loc: str | None = None,
    model_description: str | None = None,
) -> tuple[Chart, ChartPlot]:
    """Create a chart of a single panel.

    Args:
        xlabel: label of the x-axis.
        ylabel: label of the y-axis.
        size: size of the chart in inches.
        roc: ROC plot, with the labels of a ROC curve and the diagonal.
        legend_loc: the location of the legend, `best` for `None`.
        model_description: the name of the classification model in a box in
            the upper left corner, `None` for none.

    Returns:
        The chart and its panel.
    """
    if roc:
        xlabel = "1 - Specificity [-]"
        ylabel = "Sensitivity [-]"
    chart = Chart(size[0] * 72.0, size[1] * 72.0, fonts=FONTS)
    plot = chart.plot(
        x=ChartAxis(label=xlabel),
        y=ChartAxis(label=ylabel),
        legend_loc=legend_loc,
    )
    if roc:
        plot.curve([0, 1], [0, 1], color="dimgrey", opacity=0.4, width=1.5)
    if model_description is not None:
        label_plot(plot, model_description)
    return chart, plot


def plot_decision_boundary(
    df: pd.DataFrame,
    X: np.ndarray,
    classifier: SVC,
    model_description: str,
    features: list[str],
) -> None:
    """Plot the decision boundary of a 2D classification with the patients.

    Args:
        df: classification dataset.
        X: features of the patients, the second one is the resection rate.
        classifier: fitted classifier.
        model_description: name of the classification model.
        features: features of the classification model.
    """
    labels = {"preop_r15": "Preoperative ICG-R15 [%]", "f_cirrhosis": "f_cirrhosis [-]"}
    survivor_ids, nonsurvivor_ids = outcome_ids(df=df)

    # the pre-operative ICG-R15 of Data2 in percent
    ticks = [0, 0.2, 0.4, 0.6, 0.8, 1.0] if model_description == "Data2" else None
    chart = Chart(6 * 72.0, 6 * 72.0, fonts=FONTS)
    plot = chart.plot(
        x=ChartAxis(
            label=labels[features[0]],
            min=0.0,
            max=1.0,
            ticks=ticks,
            tick_labels=None if ticks is None else ["0", "20", "40", "60", "80", "100"],
        ),
        y=ChartAxis(label="Resection Rate [-]", min=0.0, max=1.0),
    )
    decision_boundary(classifier=classifier, plot=plot)
    for ids, label, fill in [
        (survivor_ids, "Survivors", "white"),
        (nonsurvivor_ids, "Non-survivors", "black"),
    ]:
        plot.curve(
            X[ids][:, 0],
            X[ids][:, 1],
            line="none",
            marker="square",
            color="black",
            marker_fill=fill,
            label=label,
        )
    label_plot(plot, model_description)
    chart.save(RESULTS_PATH_CLASSIFICATION / f"{model_description}_db.svg")


def plot_metrics_vs_cutoff(
    cv: ShuffleSplit, X: np.ndarray, y: np.ndarray, model_description: str
) -> None:
    """Plot the evaluation metrics of a 1D classification over the cutoff.

    Args:
        cv: cross validation splits.
        X: feature of the patients, one column.
        y: outcome of the patients.
        model_description: name of the classification model.
    """
    cutoff_labels = {
        "Data1A": "Preoperative ICG-R15 cutoff [%]",
        "Data1B": "Postoperative ICG-R15 cutoff [%]",
        "PBPK1": "Postoperative ICG-R15 cutoff [%]",
    }
    metric_labels = {
        "precision": "Precision (PPV)",
        "recall": "Recall",
        # balanced
        "balanced_accuracy": "Balanced accuracy",
        "f1": "f1-score",
        "npv": "NPV",
    }
    cutoffs, metric_means, metric_upperbounds, metric_lowerbounds = metrics_vs_cutoff(
        cv, X, y
    )

    chart, plot = create_chart(
        xlabel=cutoff_labels[model_description],
        ylabel="Evaluation metrics [-]",
        model_description=model_description,
    )
    # the bands below all lines, as matplotlib's layers
    for k, metric in enumerate(metric_means.columns):
        plot.band(
            cutoffs * 100,
            metric_lowerbounds[metric].to_numpy(),
            metric_upperbounds[metric].to_numpy(),
            color=f"C{k}",
            fill_opacity=0.35,
            line="none",
        )
    for k, metric in enumerate(metric_means.columns):
        plot.curve(
            cutoffs * 100,
            metric_means[metric].to_numpy(),
            color=f"C{k}",
            width=1.5,
            label=metric_labels[metric],
        )
    chart.save(RESULTS_PATH_CLASSIFICATION / f"{model_description}_metrics.svg")


def classification(
    df: pd.DataFrame, classification_models: dict[str, ClassificationModel]
) -> None:
    """Classification of the survival status.

    Every classification model is fitted to the train data and to all data,
    evaluated by cross validation and plotted. The results of the cross
    validation are written to `crossvalidation_results.tsv`.

    Args:
        df: classification dataset.
        classification_models: classification models by name.
    """
    classifier = SVC(
        kernel="poly",
        degree=2,
        probability=True,
        class_weight="balanced",
        random_state=RANDOM_SEED,
    )
    optimal_classifier = SVC(
        kernel="poly",
        degree=2,
        probability=True,
        class_weight="balanced",
        random_state=RANDOM_SEED,
    )
    test_size = 0.25
    comparison_table = {}
    chart_roc1, plot_roc1 = create_chart(roc=True)
    chart_roc2, plot_roc2 = create_chart(roc=True)
    roc_curves: dict[str, RocCurves] = {}

    for model_description, model in classification_models.items():
        color = model["color"]
        features = model["features"]
        print(model_description)
        print(f"non-survival ~ {features}")

        X = X_data(df, features=features)
        y = y_data(df)

        # test and train data
        X_train, X_test, y_train, y_test = train_test_split(
            X, y, test_size=test_size, random_state=RANDOM_SEED
        )

        # --- classification ---
        print(f"\nClassifier: {classifier}")
        # fit classification model
        classifier.fit(X=X_train, y=y_train)
        optimal_classifier.fit(X=X, y=y)
        # predict test data
        y_pred = classifier.predict(X_test)
        y_score = classifier.predict_proba(X_test)[:, 1]
        # predict all data
        optimal_y_pred = optimal_classifier.predict(X)
        optimal_y_score = optimal_classifier.predict_proba(X)[:, 1]
        # confusion matrix
        conf_matrix = confusion_matrix(y_true=y_test, y_pred=y_pred)
        print("\nConfusion matrix")
        print(conf_matrix)
        # evaluation metrics
        metrics = evaluation_metrics(y_true=y_test, y_pred=y_pred, y_score=y_score)
        optimal_metrics = evaluation_metrics(
            y_true=y, y_pred=optimal_y_pred, y_score=optimal_y_score
        )
        print("\nEvaluation metrics")
        pprint(metrics)
        print("\nOptimal Evaluation metrics")
        pprint(optimal_metrics)
        if model_description in MODELS_1D:
            cutoff = get_cutoff(classifier=classifier)
            print(f"\nCutoff is at: {cutoff}")
        print("-" * 80)

        # --- cross validation ---
        cv = ShuffleSplit(n_splits=200, test_size=test_size, random_state=RANDOM_SEED)
        scoring = {
            "roc_auc": make_scorer(roc_auc_score),
            "balanced_accuracy": make_scorer(balanced_accuracy_score),
            "f1": make_scorer(f1_score),
            "precision": make_scorer(precision_score, zero_division=0),
            "recall": make_scorer(recall_score),
            "npv": make_scorer(npv),
        }
        scores = cross_validate(classifier, X, y, cv=cv, scoring=scoring)

        cross_validation = {}
        for score in scoring:
            mean = round(float(np.mean(scores[f"test_{score}"])), ndigits=3)
            std = round(float(np.std(scores[f"test_{score}"])), ndigits=3)
            cross_validation[score] = rf"{optimal_metrics[score]} ({mean} $\pm$ {std})"
        comparison_table[model_description] = cross_validation

        # --- mean roc curves ---
        ip_fpr, mean_tpr, upper_tpr, lower_tpr = mean_roc_curve(
            classifier=classifier, cv=cv, X=X, y=y
        )
        # refit the classifier with train data
        classifier.fit(X_train, y_train)

        # --- optimal roc curves ---
        optimal_fpr, optimal_tpr, _optimal_thresholds = roc_curve(
            y_true=y, y_score=optimal_y_score
        )

        # ------------------ figures ------------------
        # supplemental roc figures
        if model_description in ["Data1A", "Data1B", "Data2"]:
            chart_roc_supp, plot_roc_supp = create_chart(
                roc=True, legend_loc="lower right", model_description=model_description
            )
            # the band below the lines, as matplotlib's layers
            plot_roc_supp.band(
                ip_fpr,
                lower_tpr,
                upper_tpr,
                color=color,
                fill_opacity=0.3,
                line="none",
            )
            plot_roc_supp.curve(
                optimal_fpr,
                optimal_tpr,
                line="dashed",
                width=1.5,
                color=color,
                label=f"{model_description} ROC (AUC={optimal_metrics['roc_auc']})",
            )
            plot_roc_supp.curve(
                ip_fpr, mean_tpr, width=1.5, color=color, label="CV ROC (Mean±SD)"
            )
            chart_roc_supp.save(
                RESULTS_PATH_CLASSIFICATION / f"{model_description}_roc.svg"
            )

        # decision boundary plots
        if model_description in ["PBPK2", "Data2"]:
            plot_decision_boundary(
                df=df,
                X=X,
                classifier=classifier,
                model_description=model_description,
                features=features,
            )

        # metrics vs cutoff plots
        if model_description in MODELS_1D:
            plot_metrics_vs_cutoff(cv=cv, X=X, y=y, model_description=model_description)

        # roc plots
        roc_curves[model_description] = RocCurves(
            color,
            optimal_metrics["roc_auc"],
            ip_fpr,
            mean_tpr,
            lower_tpr,
            upper_tpr,
            optimal_fpr,
            optimal_tpr,
        )

    # the bands below all lines, as matplotlib's layers
    for model_description, roc in roc_curves.items():
        plot_roc = plot_roc1 if model_description in MODELS_1D else plot_roc2
        plot_roc.band(
            roc.fpr,
            roc.lower_tpr,
            roc.upper_tpr,
            color=roc.color,
            fill_opacity=0.3,
            line="none",
        )
    for model_description, roc in roc_curves.items():
        plot_roc = plot_roc1 if model_description in MODELS_1D else plot_roc2
        plot_roc.curve(
            roc.fpr,
            roc.mean_tpr,
            width=1.5,
            color=roc.color,
            label=f"{model_description} CV ROC (Mean±SD)",
        )
        plot_roc.curve(
            roc.optimal_fpr,
            roc.optimal_tpr,
            label=f"{model_description} ROC (AUC={roc.auc})",
            line="dashed",
            width=1.5,
            color=roc.color,
        )

    for chart, name in zip([chart_roc1, chart_roc2], ["1D", "2D"], strict=True):
        chart.save(RESULTS_PATH_CLASSIFICATION / f"{name}_roc.svg")

    # show cross validation results
    print("-" * 80)
    print("Cross validation")
    print("-" * 80)
    comparison_df = pd.DataFrame(comparison_table)
    print(comparison_df)
    comparison_df.to_csv(
        RESULTS_PATH_CLASSIFICATION / "crossvalidation_results.tsv",
        sep="&",
        index=False,
    )


def main() -> None:
    """Run the classification of the survival on the classification dataset."""
    df = pd.read_csv(CLASSIFICATION_DATASET_PATH, sep="\t", index_col=False)
    data_prep(df=df)

    classification_models: dict[str, ClassificationModel] = {
        "Data1A": {"features": ["preop_r15"], "color": "tab:red"},
        "Data1B": {"features": ["postop_r15_data"], "color": "tab:green"},
        "PBPK1": {"features": ["postop_r15_model"], "color": "black"},
        "Data2": {"features": ["preop_r15", "resection_rate"], "color": "tab:orange"},
        "PBPK2": {"features": ["f_cirrhosis", "resection_rate"], "color": "black"},
    }

    classification(df=df, classification_models=classification_models)
    histogram(
        df=df,
        features=classification_models["PBPK1"]["features"],
        features_inset=classification_models["Data1A"]["features"],
    )


if __name__ == "__main__":
    main()
