"""The interactive panels of the indocyanine green model.

The panels are declared as data, which the factory writes into the flat SBML of
the model (`sbmlsim.panel_sbml.write_panels`, `models/factory.py`), and the
service reads them from the SBML (`Project.panels_of`). The module imports only
`sbmlsim.panel` and the classes of cirrhosis of `pkpdsim.impairment`, no model
and no simulator, so the package imports it at once.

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
  at a dose per body weight). The test of the clinic divides by the back
  extrapolation of its log-linear regression of 2 - 15 min (`icg_pk.py`); the
  two R15 agree within 0.6 percentage points in healthy subjects (6.5 against
  7.0 %) and in the classes of cirrhosis and within about 2 points at the ends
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
  weight; the amounts in the liver and the bile scale with the weight.

The study data is the plasma data of the fits of the model at 0.5 mg/kg, the
training data of the healthy subjects (Andersen1999 control, Burns1991 healthy
subject, the luteal phase of Kamimori2000), the placebo and the arms of
Klockowski1990 (control, training; diltiazem and
isradipine, the validation of the interactions) and the patient with cirrhosis
of Burns1991 (Fig 3), which no fit uses and its experiment compares with the
model. The samples of Burns1991 after 30 min, and with them its tail after
60 min (the limitation of the model), lie beyond the time axis. A series is drawn only while the knobs are at the
condition it was measured under (`PanelData.at`), and the scenarios of the page
(`STUDY_CONDITIONS`) set the knobs to every condition. The panel at the
condition of a series agrees with the simulation of the series in its own
experiment, which `tests/models/test_icg.py` checks.

The band of every curve of the plasma is the uncertainty of the adopted fit:
the draws of the fitted parameters, which the SBML carries as their
distributions, 64 draws (`UNCERTAINTY`, which says why the band is skewed and
where its edge kinks); the amounts and the extraction carry none
(`CURVE_SIMULATION`).
The page scans the classes of cirrhosis, the resection and the blood flow, a
curve per value (`SCANS`). The labels
follow the style of the panels of the repository: the knobs in lower case, a
number joined to its unit by a no-break space, no `x_label`.
"""

from pkpdsim.impairment import CIRRHOSIS as CIRRHOSIS_CLASSES
from sbmlsim.panel import (
    AppPage,
    Choice,
    Knob,
    LinearConversion,
    PageScan,
    Panel,
    PanelCurve,
    PanelData,
    PanelSimulation,
    PanelUncertainty,
    Scenario,
)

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
    target="BW",
    unit="kg",
    kind="range",
    min=30.0,
    max=140.0,
    steps=23,
    default=BODYWEIGHT,
)

#: the knobs of every panel, in the order they are shown
KNOBS = (CIRRHOSIS, RESECTION, BLOODFLOW, BODYWEIGHT_KNOB)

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
}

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
        HEALTHY,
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
    weight given at the start and the factors of the model derived from the
    knobs in percent. The bolus is a derived target as well: `IVDOSE_icg` is the
    variable of a rate rule (the injection), whose initial value is the start
    of its integration.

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
#: one click: the healthy subjects, where the knobs start, the patient with
#: cirrhosis of Burns1991 and the two arms of Klockowski1990
STUDY_CONDITIONS: tuple[Scenario, ...] = (
    Scenario(id="healthy", label="Healthy subjects", values=HEALTHY),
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

#: the pages of the app of the model: the liver function test
PAGES: tuple[AppPage, ...] = (
    AppPage(
        id="test",
        title="ICG liver function test",
        panels=(PLASMA, RETENTION, LIVER, EXTRACTION),
        scenarios=STUDY_CONDITIONS,
        scan=SCANS,
    ),
)
