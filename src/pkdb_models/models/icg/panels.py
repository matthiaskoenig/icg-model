"""The interactive panels of the indocyanine green model.

The panels are declared as data, which the factory writes into the flat SBML of
the model (`sbmlsim.panel_sbml.write_panels`, `models/factory.py`), and the
service reads them from the SBML (`Project.panels_of`, `Project.populations_of`).
The module imports only `sbmlsim.panel`, `sbmlsim.population`, numpy and the
classes of cirrhosis of `pkpdsim.impairment` and reads the two json files of
the distributions of the NHANES individuals (`nhanes/data`), no model and no
simulator, so the package imports it at once.

The page `test` answers one question: how do liver cirrhosis, a hepatectomy,
the hepatic blood flow and the body weight change the indocyanine green (ICG)
liver function test after the standard intravenous bolus of 0.5 mg/kg? The
test is read in the first 15 to 20 minutes after the bolus, so the time axis is
the half hour of the test. Its four panels share the knobs:

- `plasma`, the concentration of ICG in venous plasma (`[Cve_icg]`, µM), the
  observable of the plasma data of the fits;
- `retention`, the same concentration relative to the bolus mixed into the
  plasma, in percent on a logarithmic axis: its value at 15 min is the
  retention ICG-R15, its slope the plasma disappearance rate ICG-PDR (a
  straight line on the log axis falls by the PDR in %/min). The model has no
  variable of the retention: the curve is the concentration over the
  concentration of the bolus in the plasma volume of the model, the dose over
  the plasma volume (`MIXING_CONCENTRATION`, the same for every body weight
  at a dose per body weight and for both sexes). The test of the clinic divides by the back
  extrapolation of its log-linear regression of 2 - 15 min (`icg_pk.py`); the
  two R15 agree within 0.6 percentage points in healthy subjects (6.5 against
  7.0 %) and in the classes of cirrhosis, within 0.8 points in the reference
  woman (5.2 against 6.0 %) and within about 2 points at the ends
  of the resection and of the blood flow (2.8 against 4.9 % at twice the
  flow), where the distribution after the bolus is no longer short against
  the disappearance (`tests/models/test_icg.py`);
- `liver`, the amounts of ICG in the liver (`LI__icg`), in the bile
  (`LI__icg_bi`) and excreted with the bile (`Afeces_icg`) in µmol: where the
  ICG goes. The amounts are the only readouts which change with the body weight,
  see below;
- `extraction`, the concentrations in the arterial plasma (`[Car_icg]`) and in
  the plasma of the hepatic vein (`[Chv_icg]`) in µM: the gap between the
  plasma which reaches the liver and the plasma which leaves it is what the
  liver extracts, which the blood flow, the shunts and the tissue set.

The knobs are the four questions:

- `cirrhosis`, the degree of cirrhosis of the model in percent, which sets the
  loss of functional liver tissue and the shunts around the liver together
  (`f_tissue_loss` = `f_shunts`), as the experiments of the model do; from 0 to
  90 %, the range of the scans of the model (`ICGPKCirrhosisScan`). Its stops
  are the Child-Turcotte-Pugh classes the experiments and their figures run,
  `cirrhosis_map` of the experiments, read from `pkpdsim.impairment.CIRRHOSIS`
  (39.9, 69.8 and 81.3 %), which the CTP mapping of the refitted model
  (`CTPscoremapping`, `TODO.md`: A 34 +- 12, B 68 +- 5 and C 80 +- 4 %)
  reproduces within one SD; the patient with cirrhosis of Burns1991 is
  simulated at CTP B, the study reports no class. The knob ids and ranges of the cirrhosis,
  the resection and the body weight are the ones a page of the risk prediction
  of the ICG app of the published model (Köller 2021) will share;
- `resection`, the resection rate of a partial hepatectomy in percent
  (`resection_rate`), from 0 to 90 %, the range of `ICGPKHepatectomyScan`;
  the remnant liver keeps the hepatic blood flow, as the model has it. The
  hepatectomy studies of the model measured the PDR or the elimination rate
  against the remnant and no timecourse, so the knob has no study data;
- `bloodflow`, the hepatic blood flow relative to the normal flow of the
  model in percent (`f_bloodflow`), from 25 to 200 % (`ICGPKBloodFlowScan`
  scans 10 to 200 %). Its stops are the factors of the experiments of the
  interactions, the observed change of the clearance of ICG applied to the
  hepatic blood flow: propranolol (Niemann2000, 69 %), diltiazem and
  isradipine (Klockowski1990, 638/560 and 667/560 of the placebo), and the
  values of the scan of the page, 50, 150 and 200 %;
- `bw`, the body weight (`BW`) from 30 to 140 kg, the range of the ICG app of
  the published model; the bolus follows it, 0.5 mg/kg (`IVDOSE_icg`, set at
  the start by a change of the simulation). Every volume and flow of the model
  scales with the body weight, so at a dose per body weight the concentrations
  and the retention are the same for every weight, which is why the test is
  dosed per kilogram, and the series of the study data are drawn whatever the
  weight; the amounts in the liver and the bile scale with the weight;
- `sex`, male or female (`SEX`), the reference man of the model or the
  reference woman, see "The sex" below.

The study data is the plasma data of the fits of the model at 0.5 mg/kg, the
training data of the healthy subjects (Andersen1999 control, Burns1991 healthy
subject, the luteal phase of the 13 women of Kamimori2000), the placebo and the arms of
Klockowski1990 (control, training; diltiazem and
isradipine, the validation of the interactions) and the patient with cirrhosis
of Burns1991 (Fig 3), which no fit uses and its experiment compares with the
model. The samples of Burns1991 after 30 min, and with them its tail after
60 min (the limitation of the model), lie beyond the time axis. A series is drawn only while the knobs are at the
condition it was measured under (`PanelData.at`), and the scenarios of the page
(`STUDY_CONDITIONS`) set the knobs to every condition. The sex of a condition is
the sex of the study population where the study states it: female for the women
of Kamimori2000, male for the mostly men of the controls of Andersen1999 (5 men
and 2 women), and male, the reference man of the model, for Burns1991 (the sex of
its experiment 2 is not reported) and Klockowski1990 (not reported). The panel
at the condition of a series agrees with the simulation of the series in its own
experiment, at the parameters of the sex of the condition, which
`tests/models/test_icg.py` checks: the experiment of Kamimori2000 and the fit
simulate its women with the reference man (`TODO.md`), so the panel draws its
data at the reference woman, against which the fit did not see them.

The band of every curve of the plasma is the uncertainty of the adopted fit:
the draws of the fitted parameters, which the SBML carries as their
distributions, 64 draws (`UNCERTAINTY`, which says why the band is skewed and
where its edge kinks); the amounts and the extraction carry none
(`CURVE_SIMULATION`).
The page scans the classes of cirrhosis, the resection and the blood flow, a
curve per value (`SCANS`). The labels
follow the style of the panels of the repository: the knobs in lower case, a
number joined to its unit by a no-break space, no `x_label`.

The page `risk` answers the question of the risk prediction of the ICG app of
the published model (Köller 2021, its Streamlit app is retired): what is the
risk of liver failure after a hepatectomy of a patient, by the resection rate?
Its one panel (`RISK`, a population panel of sbmlsim) draws 256 virtual
patients around the patient, simulates the bolus of 0.5 mg/kg in every one of
them after a resection of 10, 20, ..., 90 % of the liver (the scan of the
resection, the x of its box plots) and reads the post-operative ICG-R15 of
every patient and the probability of survival of the classifier at that R15.
The knobs are the patient:

- `cirrhosis`, `bw`, `sex`: the knobs of the page `test` (the degree of
  cirrhosis, 0 to 90 %, with the stops of the Child-Turcotte-Pugh classes, the
  body weight, 30 to 140 kg, which sets the bolus, `IVDOSE_icg` = 0.5 mg/kg,
  and the sex, which sets the cardiac output and the split of the hepatic blood
  flow of the reference woman as on the page `test`, see "The sex");
- `resection`, the knob of the page `test` as well, the knob of the scan, which
  the page shows as the axis of the box plots and not as a control;
- `age`, 18 to 84 years, the range of the NHANES individuals of the
  distributions, which chooses the age class of the liver volume and the
  hepatic blood flow (18-40, 41-65 and 66-84 years, the edges closed on the
  right as in the ICG app of Köller 2021);
- `liver_volume` (ml) and `liver_bloodflow` (ml/min), 500 to 3000, the range
  of the ICG app of Köller 2021: a measured liver volume and hepatic blood flow
  of the patient, which a reader may leave unknown (optional knobs).

The draws of a patient:

- `FOATP1B3`, the amount of the hepatic uptake transporter OATP1B3 relative to
  its mean (`LI__f_oatp1b3`), lognormal, fitted to the OATP1B3 of human livers
  of Peng2015 (`nhanes/data/oatp1b3_distribution.json`), independent of the
  other draws;
- `LIVVOLKG` and `LIVBFKG`, the liver volume [ml/kg] and the hepatic blood flow
  [ml/min/kg] per body weight, the joint normal distribution of the NHANES
  individuals of the age class (`nhanes/data/cov_liver_volume_bloodflow.json`),
  which set `FVli` (`LIVVOLKG` / 1000 in l/kg) and `f_bloodflow` (`LIVBFKG` over
  the hepatic blood flow of the model per body weight of the sex, `COBW` * 60 *
  `FQh`, so the hepatic blood flow of a patient is the drawn one at either sex).
  The distributions are those of the women and the men of Wynne1989 together,
  see "The sex".
  A measured value replaces the draw by the value per body weight with a
  measurement error of 5 % (`Measured`), and the other one of the two is then
  drawn from its normal distribution conditional on the measured one, so it
  keeps its correlation with it (the ICG app of Köller 2021 drew it from its
  marginal distribution).

The patients are the same for every state of the knobs (a fixed seed), 256 of
them, the most a population panel allows, whose 2304 simulations of the scan
answer in about a second in the browser (`RISK_POPULATION`).

The scalars of a patient are the R15 of `icg_pk.py`, the concentration in
venous plasma at 15 min over the back extrapolation of the log-linear
regression of 2 - 15 min (in %, the definition the classifier was trained on),
the PDR (%/min, not drawn) and the probability of survival
(`survival_probability`): the support vector classifier of the post-operative
R15 with Platt scaling, fitted on the 141 patients of the classification data
of the model (`classification/`, the survival after a hepatectomy of
Seyama2009 and Wakabayashi2004 with the post-operative R15 the model simulates
for them). The page is a research tool: the classifier is one of 141 patients
of two studies, the population varies only the uptake, the liver volume and
the blood flow, and the probability is no clinical decision.

The sex. The model is of the reference man (75 kg); the knob `sex` (`SEX`)
sets the parameters which differ between the sexes per body weight with a
source, the reference individuals of ICRP 89 (Valentin 2002, `ICRP89`), which
`models/model_body.py` cites for the cardiac output, the liver and the hepatic blood
flow, read as the table of the reference physiology of pkpdsim has them
(`physiology_human`, which `tests/models/test_icg.py` compares). The body
weight is a knob of its own, so a woman of the panel differs from a man of the
same weight by the values of the reference woman per kilogram (60 kg) over the
ones of the reference man (73 kg), applied to the values of the model, which
stay those of the man (`SEX_TARGETS`):

- `COBW`, the cardiac output per body weight, times (5.9 l/min / 60 kg) /
  (6.5 l/min / 73 kg) = 1.104 (Table 2.39), 82.8 instead of 75 ml/min/kg;
- `FVli`, the liver volume per body weight, times (1.4 kg / 60 kg) / (1.8 kg
  / 73 kg) = 0.946 (Table 2.8), 19.9 instead of 21.0 ml/kg;
- `FQgi` and `FQh`, the flows of the portal organs (stomach, small and large
  intestine, spleen and pancreas) and of the liver as fractions of the cardiac
  output, 0.21 and 0.275 instead of 0.19 and 0.255 (Table 2.40, the hepatic
  artery 0.065 for both). Table 2.40 states a total of 27.0 % for the liver
  of the woman, which its rows do not add up to (6.5 + 21 %); the PBPK library
  of pkpdsim, which the female builds of the repository use, takes the rows,
  and so does the panel. The hepatic blood flow per body weight of the woman is
  1.19 times the one of the man (22.8 against 19.1 ml/min/kg).

The hematocrit stays 0.45: ICRP 89 gives a lower hematocrit of the woman (0.38
against 0.43, Section 7.3) and a smaller blood volume per body weight (3.9 l /
60 kg against 5.3 l / 73 kg, Section 7.4), which cancel in the plasma volume
per body weight (40 against 41 ml/kg), the volume indocyanine green is
confined to. The hematocrit alone would raise the plasma volume of the woman
by 9 %, and the curve of the retention, the concentration over the mixing
concentration of the plasma volume of the model (`MIXING_CONCENTRATION`), would
no longer be the retention; the cost is a plasma fraction of the flows of the
woman 9 % below ICRP 89.

On the page `risk` the liver volume and the hepatic blood flow per body weight
of a patient are drawn, so the knob sets only the cardiac output and the split
of the hepatic blood flow there, which change the R15 little: the patients of
both sexes are drawn from the distributions of the age classes of the 65
subjects of Wynne1989, women and men together. Wynne1989 reports the sex of
every subject, 9 to 13 per sex and age class, but its women and men do not
differ per body weight (the liver volume 19.4 against 18.0 ml/kg, p = 0.13,
the hepatic blood flow 19.4 against 20.5 ml/min/kg, p = 0.38, t-tests of the
32 women and 33 men), and the lookup of a multivariate normal of sbmlsim
chooses its table by the class of one knob, so the draws by sex and age class
would need a lookup by two knobs. Wynne1989 and ICRP 89 disagree on the
direction of the differences per body weight (the liver of the women of
Wynne1989 is larger per kilogram, its hepatic blood flow smaller), which
`TODO.md` keeps. The classifier was trained on patients of both sexes and is
the same for both.
"""

import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from pkpdsim.impairment import CIRRHOSIS as CIRRHOSIS_CLASSES
from sbmlsim.panel import (
    AppPage,
    Choice,
    DrawHistogram,
    Knob,
    LinearConversion,
    PageScan,
    Panel,
    PanelCurve,
    PanelData,
    PanelPopulation,
    PanelScalar,
    PanelScanAxis,
    PanelSimulation,
    PanelUncertainty,
    PopulationPanel,
    ScalarBoxPlot,
    Scenario,
)
from sbmlsim.population import LogNormal, Lookup, Measured, MultivariateNormal, MvnTable

#: the id of the panel of the plasma concentration
PLASMA = "plasma"
#: the id of the panel of the retention
RETENTION = "retention"
#: the id of the panel of the amounts in the liver and the bile
LIVER = "liver"
#: the id of the panel of the extraction, the plasma into and out of the liver
EXTRACTION = "extraction"

#: the no-break space which joins a number and its unit in a label
NBSP = " "

#: the body weight of the reference individual of the model [kg], `BW`
BODYWEIGHT = 75.0
#: the dose of the liver function test [mg/kg], the standard intravenous bolus
DOSE_PER_KG = 0.5

#: the molecular weight of indocyanine green as the model has it (`Mr_icg`),
#: with which the mass concentration of a study is the substance the model
#: carries, as the experiments of the model convert it
MR_ICG = "774.96493 g/mole"

#: the concentration of the bolus mixed into the plasma [µM]: the dose of 0.5
#: mg/kg over the plasma volume of the model (the plasma of the venous, the
#: arterial, the portal and the hepatic venous blood and of the organs, 3.262 l
#: at 75 kg), the same for every body weight; `tests/models/test_icg.py`
#: recomputes it from the model
MIXING_CONCENTRATION = 14.833

#: the conversion of a mass concentration of a study into the retention in
#: percent, its concentration in µM over the mixing concentration
RETENTION_CONVERSION = f"100 percent / ({MR_ICG}) / ({MIXING_CONCENTRATION} µmol/l)"

#: the end of the simulation in the time unit of the model, minutes: the half
#: hour of the test, read at 15 min (R15) and 20 min (R20)
END = 30.0

#: the degree of cirrhosis of the Child-Turcotte-Pugh classes in percent, the
#: classes the experiments and their figures run (`cirrhosis_map`), read from
#: `pkpdsim.impairment.CIRRHOSIS`, so the app and the figures agree
CTP_A = 100 * CIRRHOSIS_CLASSES["Mild cirrhosis"]
CTP_B = 100 * CIRRHOSIS_CLASSES["Moderate cirrhosis"]
CTP_C = 100 * CIRRHOSIS_CLASSES["Severe cirrhosis"]
#: the degree of cirrhosis of the patient of Burns1991 in percent, the class of
#: its experiment (`cirrhosis_class`, CTP B)
BURNS1991_CIRRHOSIS = CTP_B

#: the hepatic blood flow of the interactions in percent of the normal flow,
#: the `f_bloodflow` of their experiments to three decimals: the ratio of the
#: clearances of propranolol (Niemann2000, 0.83/1.20 l/min, rounded to 0.69 by
#: the experiment), diltiazem and isradipine (Klockowski1990, 638 and 667 over
#: 560 ml/min)
NORMAL_FLOW = 100.0
PROPRANOLOL = 69.0
DILTIAZEM = 113.929
ISRADIPINE = 119.107

#: the knob of the cirrhosis, the degree of the model in percent, the input of
#: the loss of tissue and of the shunts, with the classes and the patient of the
#: study data as its stops; its grid is every 5 %
CIRRHOSIS = Knob(
    id="cirrhosis",
    label="cirrhosis degree",
    icon="liver",
    unit="%",
    kind="range",
    min=0.0,
    max=90.0,
    steps=19,
    choices=(
        Choice(label="none", value=0.0),
        Choice(label="mild (CTP A)", value=CTP_A),
        Choice(label="moderate (CTP B)", value=CTP_B),
        Choice(label="severe (CTP C)", value=CTP_C),
    ),
    default=0.0,
)

#: the knob of the hepatectomy, the resection rate in percent; its grid is
#: every 5 %, its stops the liver without a resection and a resection of a
#: quarter, a half and three quarters of it
RESECTION = Knob(
    id="resection",
    label="liver resection",
    icon="scalpel",
    unit="%",
    kind="range",
    min=0.0,
    max=90.0,
    steps=19,
    choices=(
        Choice(label="none", value=0.0),
        *(
            Choice(label=f"{value:.0f}{NBSP}%", value=value)
            for value in (25.0, 50.0, 75.0)
        ),
    ),
    default=0.0,
)

#: the knob of the hepatic blood flow in percent of the normal flow of the
#: model, with the interactions of the experiments and the half, one and a half
#: and twice the normal flow (the values of its scan) as its stops; its grid is
#: every 5 %
BLOODFLOW = Knob(
    id="bloodflow",
    label="hepatic blood flow",
    icon="blood-flow",
    unit="%",
    kind="range",
    min=25.0,
    max=200.0,
    steps=36,
    choices=(
        Choice(label=f"50{NBSP}%", value=50.0),
        Choice(label="propranolol (Niemann 2000)", value=PROPRANOLOL),
        Choice(label="normal", value=NORMAL_FLOW),
        Choice(label="diltiazem (Klockowski 1990)", value=DILTIAZEM),
        Choice(label="isradipine (Klockowski 1990)", value=ISRADIPINE),
        Choice(label=f"150{NBSP}%", value=150.0),
        Choice(label=f"200{NBSP}%", value=200.0),
    ),
    default=NORMAL_FLOW,
)

#: the knob of the body weight, starting at the reference individual of the
#: model, over the range of the ICG app of the published model; its grid is
#: every 5 kg. The dose follows it, 0.5 mg/kg
BODYWEIGHT_KNOB = Knob(
    id="bw",
    label="body weight",
    icon="body-weight",
    target="BW",
    unit="kg",
    kind="range",
    min=30.0,
    max=140.0,
    steps=23,
    default=BODYWEIGHT,
)

#: the values of the knob of the sex: the reference man of the model and the
#: reference woman
MALE = 0.0
FEMALE = 1.0

#: the knob of the sex, the reference man of the model or the reference woman,
#: which sets the parameters of `SEX_TARGETS`
SEX = Knob(
    id="sex",
    label="sex",
    icon="sex",
    kind="choice",
    choices=(Choice(label="male", value=MALE), Choice(label="female", value=FEMALE)),
    default=MALE,
)

#: the reference individuals of ICRP 89 (Valentin 2002) by the sex, as the table
#: of the reference physiology of pkpdsim has them (`physiology_human`): the body
#: weight [kg] (Table 2.9), the cardiac output [l/min] (Table 2.39), the mass of
#: the liver [kg] (Table 2.8) and the blood flow of the portal organs (stomach,
#: small and large intestine, spleen, pancreas) as fraction of the cardiac output
#: (Table 2.40)
ICRP89: dict[str, dict[str, float]] = {
    "male": {"bodyweight": 73.0, "cardiac_output": 6.5, "liver": 1.8, "portal": 0.19},
    "female": {
        "bodyweight": 60.0,
        "cardiac_output": 5.9,
        "liver": 1.4,
        "portal": 0.21,
    },
}
#: the blood flow of the hepatic artery as fraction of the cardiac output, the
#: same for both sexes (ICRP 89 Table 2.40)
ICRP89_HEPATIC_ARTERY = 0.065


def per_kg_ratio(quantity: str) -> float:
    """Get the ratio of a quantity per body weight of the reference woman and man.

    Args:
        quantity: the key of the quantity in `ICRP89`.

    Returns:
        The quantity per body weight of the reference woman over the one of the
        reference man.
    """
    female, male = ICRP89["female"], ICRP89["male"]
    return (female[quantity] / female["bodyweight"]) / (
        male[quantity] / male["bodyweight"]
    )


#: the parameters of the model which differ by the sex, by their id: the value
#: of the model, which is the one of the reference man (`models/model_body.py`),
#: and the one of the reference woman. The cardiac output (Simone1997, 75
#: ml/min/kg) and the liver volume per body weight of the model times the ratio
#: of the reference individuals per body weight, the flow fractions of the
#: portal organs and of the liver those of ICRP 89, which the model has for the man
SEX_TARGETS: dict[str, tuple[float, float]] = {
    "COBW": (75 / 60, 75 / 60 * per_kg_ratio("cardiac_output")),
    "FVli": (0.0210, 0.0210 * per_kg_ratio("liver")),
    "FQgi": (ICRP89["male"]["portal"], ICRP89["female"]["portal"]),
    "FQh": (
        ICRP89_HEPATIC_ARTERY + ICRP89["male"]["portal"],
        ICRP89_HEPATIC_ARTERY + ICRP89["female"]["portal"],
    ),
}


def by_sex(male: float, female: float) -> str:
    """Get the formula of a value of the man and of the woman over the knob `sex`.

    Args:
        male: the value of the reference man.
        female: the value of the reference woman.

    Returns:
        A formula of the math of PEtab over the knob `sex`.
    """
    return f"piecewise({female!r}, sex == {FEMALE!r}, {male!r})"


#: the formulas of the parameters of the sex, by their id
SEX_FORMULAS: dict[str, str] = {
    pid: by_sex(male, female) for pid, (male, female) in SEX_TARGETS.items()
}

#: the knobs of every panel, in the order they are shown
KNOBS = (CIRRHOSIS, RESECTION, BLOODFLOW, BODYWEIGHT_KNOB, SEX)

#: the concentration of indocyanine green in venous plasma, the observable of
#: the plasma data of the fits
PLASMA_CURVE = PanelCurve(id="[Cve_icg]", label="plasma", unit="µM")

#: the retention, the concentration in venous plasma over the mixing
#: concentration in percent, on a log axis whose slope is the PDR
RETENTION_CURVE = PanelCurve(
    id="[Cve_icg]",
    label="retention",
    unit="%",
    scale="log",
    conversion=LinearConversion(unit="µM", factor=100.0 / MIXING_CONCENTRATION),
)

#: the amounts of indocyanine green in the hepatocytes, in the bile and excreted
#: with the bile (what a drain of the bile duct collects)
LIVER_CURVES = (
    PanelCurve(id="LI__icg", label="liver", unit="µmol"),
    PanelCurve(id="LI__icg_bi", label="bile", unit="µmol"),
    PanelCurve(id="Afeces_icg", label="excreted", unit="µmol"),
)

#: the concentrations of indocyanine green in the arterial plasma, which flows
#: into the liver with the portal plasma, and in the plasma of the hepatic vein,
#: which leaves it: the gap between them is the extraction by the liver
EXTRACTION_CURVES = (
    PanelCurve(id="[Car_icg]", label="arterial plasma", unit="µM"),
    PanelCurve(id="[Chv_icg]", label="hepatic vein plasma", unit="µM"),
)

#: the condition of the healthy subjects: no cirrhosis, no resection and the
#: normal hepatic blood flow, where the knobs start
HEALTHY: dict[str, float] = {
    "cirrhosis": 0.0,
    "resection": 0.0,
    "bloodflow": NORMAL_FLOW,
    "sex": MALE,
}
#: the condition of the women of Kamimori2000, healthy
KAMIMORI2000 = {**HEALTHY, "sex": FEMALE}

#: the series of the study data: the id, the label, the dataset, the columns of
#: the values and their error, the rows and the condition; every one is a mass
#: concentration of the plasma. Meijer1988 (0.5 mg/kg, training data) is not
#: drawn: its patients after a cholecystectomy have half the clearance of the
#: healthy subjects (`TODO.md`), and a fifth series of one condition repeats a
#: marker of the renderer, which cycles four
SERIES: tuple[
    tuple[str, str, str, str, str | None, dict[str, str], dict[str, float]], ...
] = (
    (
        "andersen1999",
        "Andersen 1999",
        "Andersen1999_Fig1",
        "value",
        None,
        {"label": "ICGControl"},
        HEALTHY,
    ),
    (
        "burns1991",
        "Burns 1991",
        "Burns1991_Fig2",
        "value",
        None,
        {"label": "healthy representative timecourse"},
        HEALTHY,
    ),
    (
        "kamimori2000",
        "Kamimori 2000",
        "Kamimori2000_Fig2",
        "mean",
        "mean_sd",
        {"label": "Luteal_ICG"},
        KAMIMORI2000,
    ),
    (
        "klockowski1990",
        "Klockowski 1990",
        "Klockowski1990_Fig3",
        "value",
        None,
        {"label": "control"},
        HEALTHY,
    ),
    (
        "klockowski1990_diltiazem",
        "Klockowski 1990, diltiazem",
        "Klockowski1990_Fig3",
        "value",
        None,
        {"label": "diltiazem"},
        {**HEALTHY, "bloodflow": DILTIAZEM},
    ),
    (
        "klockowski1990_isradipine",
        "Klockowski 1990, isradipine",
        "Klockowski1990_Fig3",
        "value",
        None,
        {"label": "isradipine"},
        {**HEALTHY, "bloodflow": ISRADIPINE},
    ),
    (
        "burns1991_cirrhosis",
        "Burns 1991, cirrhosis",
        "Burns1991_Fig3",
        "value",
        None,
        {"label": "cirrhotic representative timecourse"},
        {**HEALTHY, "cirrhosis": BURNS1991_CIRRHOSIS},
    ),
)


def plasma_data(curve: str, retention: bool) -> tuple[PanelData, ...]:
    """Get the series of the study data under a curve of the plasma.

    Args:
        curve: the id of the curve the series belong under.
        retention: whether the curve is the retention, in percent of the
            mixing concentration, or the concentration in µM.

    Returns:
        The series, in the order of `SERIES`.
    """
    conversion = RETENTION_CONVERSION if retention else f"1/({MR_ICG})"
    return tuple(
        PanelData(
            id=sid,
            label=label,
            curve=curve,
            dataset=dataset,
            x="time",
            y=y,
            yerr=yerr,
            sel=sel,
            at=at,
            conversion=conversion,
        )
        for sid, label, dataset, y, yerr, sel, at in SERIES
    )


#: the band of every curve: the draws of the parameters of the adopted fit,
#: which the SBML carries as their distributions (lognormal, of the five
#: parameters of the uptake, the export, the transit of the bile and the reflux;
#: the Km of the reflux has a standard error as large as its value), 64 of them
#: and at most 64, the most whose run stays within half of the 8 s of a request
#: of sbmlsim-web: a change of the scenario runs the panels in 1.9 to 3.5 s with
#: 64 draws, 3.7 to 7.9 s with 128 and 7.5 to 17 s with 256 (sbmlsim-core 0.64.0
#: queues the draws of a band up to 256; plain headless Chrome on a desktop of
#: 12 cores under a load of 50 to 80, 2026-12-02), and the same sample on every
#: machine (`seed`). The band is the 5th and the 95th percentile of the draws at
#: every output time of the curve: an edge is read between two ranked draws and
#: kinks where the draw of a rank changes, the upper edge of the healthy plasma
#: at 16 min, which more draws make smaller and not smooth. The draws are skewed
#: to a slower disappearance: the curve of the adopted fit is the median of the
#: draws (half of them above it at 15 min) and the band reaches much further
#: above it than below it. It is the uncertainty of the fit and no variability
#: of a population
UNCERTAINTY = PanelUncertainty(draws=64, max_draws=64, level=0.9, seed=0)


def simulation(uncertainty: PanelUncertainty | None) -> PanelSimulation:
    """Get the simulation of the panels, with or without the band of the fit.

    The half hour of the test in minutes, every 5 s, with the bolus of the body
    weight given at the start, the factors of the model derived from the knobs
    in percent and the parameters of the sex. The bolus is a derived target as
    well: `IVDOSE_icg` is the variable of a rate rule (the injection), whose
    initial value is the start of its integration.

    Args:
        uncertainty: the band of every curve, `None` for the curves alone.

    Returns:
        The simulation.
    """
    return PanelSimulation(
        end=END,
        points=360,
        x_unit="min",
        derived={
            "f_tissue_loss": "cirrhosis / 100",
            "f_shunts": "cirrhosis / 100",
            "resection_rate": "resection / 100",
            "f_bloodflow": "bloodflow / 100",
            "IVDOSE_icg": f"{DOSE_PER_KG} * bw",
            **SEX_FORMULAS,
        },
        uncertainty=uncertainty,
    )


#: the simulation of the panels of the plasma, with the band of the fit
SIMULATION = simulation(UNCERTAINTY)

#: the simulation of the amounts and the extraction, without the band:
#: the bands of the biliary export are wide (the Km of MRP2 is bounded above
#: only and its draws are independent of the Vmax it is correlated with in the
#: fit, `TODO.md` P2) and the three of them cover each other, so the panels
#: draw the curves of the adopted fit alone
CURVE_SIMULATION = simulation(None)

#: the concentration in plasma, the curve of the study data
PLASMA_PANEL = Panel(
    id=PLASMA,
    title="Plasma ICG after the bolus",
    subtitle=(
        "indocyanine green in venous plasma after the intravenous bolus of "
        f"0.5{NBSP}mg/kg"
    ),
    y_label="plasma conc.",
    knobs=KNOBS,
    curves=(PLASMA_CURVE,),
    data=plasma_data(PLASMA_CURVE.id, retention=False),
    simulation=SIMULATION,
)

#: the retention, which the clinic reads as the R15 and the PDR
RETENTION_PANEL = Panel(
    id=RETENTION,
    title="ICG retention (R15, PDR)",
    subtitle=(
        "plasma ICG relative to the bolus mixed into the plasma: its value at "
        f"15{NBSP}min is the R15, its slope the PDR"
    ),
    y_label="retention",
    knobs=KNOBS,
    curves=(RETENTION_CURVE,),
    data=plasma_data(RETENTION_CURVE.id, retention=True),
    simulation=SIMULATION,
)

#: the amounts in the liver and the bile, a panel of their own since amounts and
#: concentrations are of other units
LIVER_PANEL = Panel(
    id=LIVER,
    title="Hepatic uptake and biliary excretion",
    subtitle="the amount of indocyanine green in the liver and the bile",
    y_label="amount",
    knobs=KNOBS,
    curves=LIVER_CURVES,
    simulation=CURVE_SIMULATION,
)

#: the arterial and the hepatic venous plasma, whose gap is the extraction of
#: the liver, which the blood flow, the shunts and the tissue set
EXTRACTION_PANEL = Panel(
    id=EXTRACTION,
    title="Hepatic extraction",
    subtitle=(
        "indocyanine green in the plasma of the artery and of the hepatic vein: "
        "the gap is what the liver extracts"
    ),
    y_label="plasma conc.",
    knobs=KNOBS,
    curves=EXTRACTION_CURVES,
    simulation=CURVE_SIMULATION,
)

#: the panels of the model, by their ids
PANELS: dict[str, Panel] = {
    panel.id: panel
    for panel in (PLASMA_PANEL, RETENTION_PANEL, LIVER_PANEL, EXTRACTION_PANEL)
}

#: the study conditions of the page, so that a reader reaches every series in
#: one click: the healthy subjects, where the knobs start, the women of
#: Kamimori2000, the patient with cirrhosis of Burns1991 and the two arms of
#: Klockowski1990
STUDY_CONDITIONS: tuple[Scenario, ...] = (
    Scenario(id="healthy", label="Healthy subjects", values=HEALTHY),
    Scenario(id="kamimori2000", label="Kamimori 2000, women", values=KAMIMORI2000),
    Scenario(
        id="burns1991_cirrhosis",
        label="Burns 1991, cirrhosis",
        values={**HEALTHY, "cirrhosis": BURNS1991_CIRRHOSIS},
    ),
    Scenario(
        id="klockowski1990_diltiazem",
        label="Klockowski 1990, diltiazem",
        values={**HEALTHY, "bloodflow": DILTIAZEM},
    ),
    Scenario(
        id="klockowski1990_isradipine",
        label="Klockowski 1990, isradipine",
        values={**HEALTHY, "bloodflow": ISRADIPINE},
    ),
)

#: the scans of the page: the classes of cirrhosis, the resection rates and
#: the hepatic blood flows, a curve per value
SCANS: tuple[PageScan, ...] = (
    PageScan(knob="cirrhosis", values=(0.0, CTP_A, CTP_B, CTP_C)),
    PageScan(knob="resection", values=(0.0, 25.0, 50.0, 75.0)),
    PageScan(knob="bloodflow", values=(50.0, 100.0, 150.0, 200.0)),
)


# ---------------------------------------------------------------------------
# the page `risk`: the population panel of the risk prediction
# ---------------------------------------------------------------------------

#: the folder of the NHANES data of the sampling of individuals, which the
#: draws of the risk page read (`nhanes/sampling.py` writes the json files)
NHANES_DATA = Path(__file__).parent / "nhanes" / "data"


def nhanes_json(name: str) -> dict[str, Any]:
    """Read a json file of the NHANES data of the package.

    Args:
        name: the name of the file in `nhanes/data`.

    Returns:
        The content of the file.
    """
    return json.loads((NHANES_DATA / name).read_text(encoding="utf-8"))


#: the lognormal distribution of the amount of OATP1B3 relative to its mean,
#: fitted to the hepatic OATP1B3 of Peng2015 (`oatp1b3_distribution` of
#: `nhanes/sampling.py`), scipy's `s` and `scale`
OATP1B3 = nhanes_json("oatp1b3_distribution.json")

#: the joint normal distribution of the liver volume per body weight [ml/kg]
#: and the hepatic blood flow per body weight [ml/min/kg] of the NHANES
#: individuals of the age classes 18-40, 41-65 and 66-84 years
#: (`nhanes/sampling.py`), by the class
LIVER_VOLUME_BLOODFLOW = nhanes_json("cov_liver_volume_bloodflow.json")

#: the age classes of `LIVER_VOLUME_BLOODFLOW` in their order and the upper
#: edges of the first two, closed on the right: 40 years is of the youngest
#: class, 65 of the middle one, as the classes of the ICG app of Köller 2021
AGE_CLASSES = ("18-40", "41-65", "66-84")
AGE_EDGES = (40.0, 65.0)

#: the table of the liver volume and the hepatic blood flow of every age class
LIVER_TABLES = tuple(
    MvnTable(
        mean=(
            LIVER_VOLUME_BLOODFLOW[group]["volbw_mean"],
            LIVER_VOLUME_BLOODFLOW[group]["bfbw_mean"],
        ),
        covariance=tuple(tuple(row) for row in LIVER_VOLUME_BLOODFLOW[group]["cov"]),
    )
    for group in AGE_CLASSES
)

#: the coefficients of the survival classifier, the probability of survival of
#: the post-operative ICG-R15 (a fraction): a support vector classifier of a
#: polynomial kernel of degree 2 (scikit-learn `SVC(kernel="poly", degree=2,
#: class_weight="balanced", random_state=42)`, `coef0` 0, so its decision
#: function is `a * R15^2 + c`) with the sigmoid of Platt scaling
#: (`CalibratedClassifierCV(method="sigmoid", cv=5, ensemble=False)`),
#: `p = 1 / (1 + exp(A * (a * R15^2 + c) + B))`, fitted on the 141 patients of
#: the classification dataset (`classification/classification_data.py`: the
#: survival after a hepatectomy of Seyama2009 and Wakabayashi2004 and the
#: post-operative ICG-R15 the model simulates for them), which the closed form
#: reproduces to 5e-13
SURVIVAL_A = -24.598681860905426
SURVIVAL_C = 1.736028453025909
SURVIVAL_PLATT_A = -0.6900440637259828
SURVIVAL_PLATT_B = -1.315540286304538


def survival_probability(r15: float) -> float:
    """Get the probability of survival of the classifier at a post-operative R15.

    Args:
        r15: the post-operative ICG-R15, a fraction.

    Returns:
        The probability of survival, `SURVIVAL_A` and the others.
    """
    decision = SURVIVAL_A * r15**2 + SURVIVAL_C
    return 1.0 / (1.0 + math.exp(SURVIVAL_PLATT_A * decision + SURVIVAL_PLATT_B))


#: the knob of the age, which chooses the age class of the liver volume and the
#: hepatic blood flow; over the range of the NHANES individuals of the classes,
#: every 2 years
AGE = Knob(
    id="age",
    label="age",
    icon="age",
    unit="yr",
    kind="range",
    min=18.0,
    max=84.0,
    steps=34,
    default=55.0,
)

#: the knob of a measured liver volume, which a reader may leave unknown; the
#: range of the ICG app of Köller 2021, every 50 ml
LIVER_VOLUME = Knob(
    id="liver_volume",
    label="liver volume",
    icon="liver",
    unit="ml",
    kind="range",
    min=500.0,
    max=3000.0,
    steps=51,
    default=1500.0,
    optional=True,
)

#: the knob of a measured hepatic blood flow, which a reader may leave unknown;
#: the range of the ICG app of Köller 2021, every 50 ml/min
LIVER_BLOODFLOW = Knob(
    id="liver_bloodflow",
    label="hepatic blood flow",
    icon="blood-flow",
    unit="ml/min",
    kind="range",
    min=500.0,
    max=3000.0,
    steps=51,
    default=1500.0,
    optional=True,
)

#: the knobs of the risk page, in the order they are shown
RISK_KNOBS = (
    CIRRHOSIS,
    RESECTION,
    BODYWEIGHT_KNOB,
    SEX,
    AGE,
    LIVER_VOLUME,
    LIVER_BLOODFLOW,
)

#: the hepatic blood flow per body weight of the model of the sex [ml/min/kg],
#: `COBW` * 60 * `FQh`, over which a drawn hepatic blood flow is `f_bloodflow`
HEPATIC_BLOODFLOW_PER_KG = by_sex(
    60 * SEX_TARGETS["COBW"][0] * SEX_TARGETS["FQh"][0],
    60 * SEX_TARGETS["COBW"][1] * SEX_TARGETS["FQh"][1],
)

#: the output times of every patient [min]: every 0.5 s over the distribution
#: of the bolus in the first 2 min and every 6 s over the window of the
#: regression, 2 - 15 min, up to the R15
RISK_TIMES = tuple(
    float(t) for t in (*np.linspace(0, 2, 241), *np.linspace(2, 15, 131)[1:])
)

#: the virtual patients: 256 of them, the most a population panel allows (the
#: ICG app of Köller 2021 drew 100), so the quartiles of a box are of many
#: patients; the 2304 simulations of the scan answer in 0.5 to 1 s in plain
#: headless Chrome on a desktop of 12 cores under a load of 10 to 14
#: (sbmlsim-core 0.66.1, 2026-12-03), 900 of them (n = 100) in 0.2 to 0.4 s. A
#: fixed seed, so every reader has the same patients
RISK_POPULATION = PanelPopulation(
    n=256,
    seed=2021,
    draws=(
        LogNormal(name="FOATP1B3", s=OATP1B3["s"], scale=OATP1B3["scale"]),
        MultivariateNormal(
            names=("LIVVOLKG", "LIVBFKG"),
            by=Lookup(knob="age", edges=AGE_EDGES, tables=LIVER_TABLES),
        ),
    ),
    measured=(
        Measured(name="LIVVOLKG", value="liver_volume / bw", cv=0.05),
        Measured(name="LIVBFKG", value="liver_bloodflow / bw", cv=0.05),
    ),
    targets={
        "LI__f_oatp1b3": "FOATP1B3",
        "FVli": "LIVVOLKG / 1000",
        "f_bloodflow": f"LIVBFKG / {HEPATIC_BLOODFLOW_PER_KG}",
        "IVDOSE_icg": f"{DOSE_PER_KG} * bw",
        "f_tissue_loss": "cirrhosis / 100",
        "f_shunts": "cirrhosis / 100",
        "resection_rate": "resection / 100",
        **{pid: SEX_FORMULAS[pid] for pid in ("COBW", "FQgi", "FQh")},
    },
)

#: the retention after 15 min relative to the back extrapolation of the
#: log-linear regression of 2 - 15 min, the R15 of `icg_pk.py` the classifier
#: was trained on, in percent
R15 = PanelScalar(
    id="R15",
    formula="at([Cve_icg], 15) / loglinear_intercept([Cve_icg], 2, 15)",
    unit="%",
    label="ICG-R15",
)

#: the plasma disappearance rate, the negative slope of the regression, in
#: %/min as `icgpdr` of `icg_pk.py`
PDR = PanelScalar(
    id="PDR",
    formula="-loglinear_slope([Cve_icg], 2, 15)",
    unit="%/min",
    label="ICG-PDR",
)

#: the probability of survival of the classifier, which reads the R15 as a
#: fraction (an earlier scalar in its derived unit)
P_SURVIVAL = PanelScalar(
    id="p_survival",
    formula=(
        f"1 / (1 + exp({SURVIVAL_PLATT_A} * ({SURVIVAL_A} * R15^2 + {SURVIVAL_C})"
        f" + {SURVIVAL_PLATT_B}))"
    ),
    label="survival",
)

#: the id of the population panel of the risk prediction
RISK_ID = "risk"

#: the risk prediction: the post-operative R15 and the probability of survival
#: of the virtual patients around a patient over the resection rate
RISK = PopulationPanel(
    id=RISK_ID,
    title="Survival after hepatectomy",
    subtitle=(
        "the post-operative ICG-R15 of 256 virtual patients like the patient "
        "and their probability of survival, by the resection rate; a research "
        "tool, the classifier of 141 patients, no clinical decision"
    ),
    knobs=RISK_KNOBS,
    simulation=PanelSimulation(end=15.0, output="times", times=RISK_TIMES),
    population=RISK_POPULATION,
    scan=PanelScanAxis(
        knob="resection", values=tuple(float(v) for v in range(10, 100, 10))
    ),
    scalars=(R15, PDR, P_SURVIVAL),
    plots=(
        ScalarBoxPlot(scalar="R15", y_label="post-operative ICG-R15", y_min=0.0),
        ScalarBoxPlot(
            scalar="p_survival",
            y_label="probability of survival",
            y_min=0.0,
            y_max=1.0,
        ),
        DrawHistogram(draw="FOATP1B3", x_label="OATP1B3 [relative]"),
        DrawHistogram(draw="LIVVOLKG", x_label="liver volume [ml/kg]"),
        DrawHistogram(draw="LIVBFKG", x_label="hepatic blood flow [ml/min/kg]"),
    ),
)

#: the population panels of the model, by their ids
POPULATIONS: dict[str, PopulationPanel] = {RISK.id: RISK}

#: the pages of the app of the model: the liver function test and the risk
#: prediction
PAGES: tuple[AppPage, ...] = (
    AppPage(
        id="test",
        title="ICG liver function test",
        panels=(PLASMA, RETENTION, LIVER, EXTRACTION),
        scenarios=STUDY_CONDITIONS,
        scan=SCANS,
    ),
    AppPage(id="risk", title="Risk after hepatectomy", panels=(RISK_ID,)),
)
