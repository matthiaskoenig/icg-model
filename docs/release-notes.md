# Release notes

## Release notes for icg-model 1.4.0

Made from pkdb_models 83317ecf4f with pkpdsim 0.60.0.

App: <https://matthiaskoenig.github.io/icg-model/icg_app.html>

The changes since 1.3.0.

### Core libraries

pkpdsim 0.59.0 → 0.60.0:

- **Icons on the knobs of the default app** (`pkpdsim.webapp.default_app`).
- **Icons on the knobs of the setup drawing of a perfusion** (`pkpdsim.perfusion.drawing.setup_knobs`): the flow per g names `pump`, the temperature `temperature`, the inflow pO2 `oxygen` and the weight of a liver or a kidney `liver` or `kidney`.
- **Requires sbmlsim 0.68.0 and python-libsbml 5.22.0.**
- The examples of the cardiovascular system and of the lobes of the liver are exported again: the models change only in the spelling of the name of their uncertainties (libsbml 5.22.0, see above), so their sha256 moves; the trajectories are unchanged and the provenance names sbmlsim 0.68.0.

sbmlsim 0.67.0 → 0.68.0 (latest 5 of 17):

- **`Knob.icon`** ([#845](https://github.com/matthiaskoenig/sbmlsim/pull/845)).
- **sbmlsim-web 0.13.0 is vendored**, which draws the icons, with its third-party notices (the sources and licenses of the icons) embedded in the licenses of the web app.
- **The units of a model are a function of its SBML** ([#846](https://github.com/matthiaskoenig/sbmlsim/pull/846)).
- **A unit definition with a factor is named `<id>_<8 hex>`**, the hash of its expression, unless pint knows the id as the same unit.
- **The derived units do not depend on the unit ids read before** ([#849](https://github.com/matthiaskoenig/sbmlsim/pull/849)).

### Libraries

| Package | Previous | New |
| --- | --- | --- |
| `pkpdsim` | 0.59.0 | 0.60.0 |
| `python-libsbml` | 5.21.2 | 5.22.0 |
| `sbmlsim` | 0.67.0 | 0.68.0 |

<details>
<summary>All changed packages</summary>

| Package | Previous | New |
| --- | --- | --- |
| `pkpdsim` | 0.59.0 | 0.60.0 |
| `python-libsbml` | 5.21.2 | 5.22.0 |
| `sbmlsim` | 0.67.0 | 0.68.0 |

</details>

### Data

No changes.

### Analysis

#### Models

- `icg_body.xml`: changed, with the same species, reactions and parameter values
- `icg_body_flat.xml`: changed, with the same species, reactions and parameter values
- `icg_liver.xml`: changed, with the same species, reactions and parameter values

#### Experiments

No changes.

#### Fits

No changes.

## Release notes for icg-model 1.3.0

Made from pkdb_models 695586c9cf with pkpdsim 0.59.0.

App: <https://matthiaskoenig.github.io/icg-model/icg_app.html>

The changes since 1.2.0.

### Core libraries

pkpdsim 0.58.0 → 0.59.0:

- **Requires sbmlsim 0.67.0 and sbmlsim-core 0.66.1.**
- **The web app keeps every number of the SBML as its text** (sbmlsim 0.67.0 strips `distrib` with the DOM), so the compiled model and the app of a model package with the uncertainties of its fitted parameters change toward the numbers the service simulates.
- The examples of the cardiovascular system and of the lobes of the liver are exported again with sbmlsim-core 0.66.1: the runtime is the one of 0.66.1, the models and the trajectories are unchanged and the provenance names the new releases.

sbmlsim 0.66.1 → 0.67.0 (latest 5 of 15):

- **The contracts `populationpanel/1`, `populationresult/1` and `panelbundle/5`.**
- **Requires sbmlsim-core 0.66.1** (`sbmlsim-core>=0.66.1`): 0.65.0 the panel endpoint of `panelbundle/5` with the population panels and the summaries `boxStats` and `histogram`, 0.66.0 and 0.66.1 the room of the tick labels of an axis (`tick_label_room`).
- **sbmlsim-web 0.12.0 is vendored**, which shows population panels and reads `panelbundle/5`.
- **Run the factory again** of every model package and commit the web app (`<name>_app.html`) and the browser exports it writes again: an app of 0.66 embeds a host which refuses `panelbundle/5`.
- **Population panels.**

### Libraries

| Package | Previous | New |
| --- | --- | --- |
| `pkpdsim` | 0.58.0 | 0.59.0 |
| `sbmlsim` | 0.66.1 | 0.67.0 |
| `sbmlsim-core` | 0.64.0 | 0.66.1 |

<details>
<summary>All changed packages</summary>

| Package | Previous | New |
| --- | --- | --- |
| `pkpdsim` | 0.58.0 | 0.59.0 |
| `sbmlsim` | 0.66.1 | 0.67.0 |
| `sbmlsim-core` | 0.64.0 | 0.66.1 |

</details>

### Data

No changes.

### Analysis

#### Models

- `icg_body.xml`: changed, with the same species, reactions and parameter values
- `icg_body_flat.xml`: changed, with the same species, reactions and parameter values
- `icg_liver.xml`: changed, with the same species, reactions and parameter values

#### Experiments

No changes.

#### Fits

No changes.

## Release notes for icg-model 1.2.0

Made from pkdb_models 432233026f with pkpdsim 0.58.0.

App: <https://matthiaskoenig.github.io/icg-model/icg_app.html>

The changes since 1.1.0.

### Core libraries

pkpdsim 0.11.0 → 0.58.0 (latest 5 of 361):

- **Requires sbmlsim 0.66.0 and sbmlsim-core 0.64.0.**
- **`PKPDReleaseSettings` requires `data_license`**, the field of sbmlsim's `ReleaseSettings` without a default: `License.CC_BY_4_0` or `License.CC_BY_SA_4_0` of `sbmlsim.licenses` for a package whose data have a license of their own, `None` for none.
- **The default app names the licenses of the release** (`PKPDModel.default_app` passes `Project.default_app_licenses()`, the data license among them) instead of the fixed `Models: CC BY-SA 4.0` and `Source code: MIT`; a model without release settings names no license.
- **The anatomical figure draws the builds of the model** (`anatomy_figure(..., sexes=...)`, which `create_archive` passes, and the interactive figure): a model of one build shows its body alone, which carries both columns of labels, the blood sample and the intravenous dose, and the cards of the interactive figure give the reference volumes of the drawn builds only.
- The examples of the cardiovascular system and of the lobes of the liver are exported again with sbmlsim-core 0.64.0: the runtime is the one of 0.64.0, the models and the trajectories are unchanged and the provenance names the new releases.

sbmlsim 0.13.0 → 0.66.1 (latest 5 of 594):

- **sbmlsim-web 0.11.6 is vendored** (from 0.11.4, [#829](https://github.com/matthiaskoenig/sbmlsim/pull/829), [#832](https://github.com/matthiaskoenig/sbmlsim/pull/832)).
- **A bundle exported on windows has LF line ends** ([#832](https://github.com/matthiaskoenig/sbmlsim/pull/832)).
- **Requires sbmlsim-core 0.64.0** (`sbmlsim-core>=0.64.0`, from 0.63.0): 0.63.0 lets the memories of wasm32 grow to 4 GiB, 0.63.1 queues a band of many draws instead of refusing it (up to 256 draws), and 0.64.0 reads `panelbundle/4` and answers `panel/2`.
- **The payload of a panel is `panel/2`** (`sbmlsim.panel.CONTRACT`, from `panel/1`), with the field `bands` next to `curves` and `data`, always written.
- **The exported bundle is `panelbundle/4`** (from `panelbundle/3`): every linear form of a change carries the field `when`, the condition of the knobs under which it applies (`null` when it always applies).

sbmlutils 0.17.0 → 0.19.1 (latest 5 of 36):

- An `Uncertainty` is no longer hinted to carry an `sboTerm`, like its `UncertParameter` and `UncertSpan` children: SBO has no term for an uncertainty, a confidence interval, a standard error or a distribution, and the `type` of the children says what the uncertainty states.
- An `InitialAssignment`, an `AssignmentRule` and a `RateRule` are not hinted to carry a `name` or an `sboTerm`: they are identified by the symbol they set, which carries both.
- A `Deletion` is not hinted to carry a `name` or an `sboTerm`, like a replaced element: it is identified by the element of the submodel it references.
- Import `OdeSystem` from `sbmlsim_core`.
- The deprecated `sbmlutils.converters.ode` namespace retains its six public aliases and `system`/`formats` imports.

### Libraries

| Package | Previous | New |
| --- | --- | --- |
| `numpy` | 2.5.3 | 2.5.5 |
| `pandas` | 3.0.6 | 3.1.1 |
| `petab` | 0.9.0 | 0.10.0 |
| `pillow` | 12.3.0 | 13.0.0 |
| `pint` | 0.26.1 | 0.26.2 |
| `pkpdsim` | 0.11.0 | 0.58.0 |
| `pkpdutils` | 1.3.0 | 2.0.2 |
| `pymetadata` | 0.8.1 | 0.9.2 |
| `sbmlsim` | 0.13.0 | 0.66.1 |
| `sbmlsim-core` | - | 0.64.0 |
| `sbmlutils` | 0.17.0 | 0.19.1 |
| `typst` | 0.15.0 | 0.15.2 |

57 other packages changed.

<details>
<summary>All changed packages</summary>

| Package | Previous | New |
| --- | --- | --- |
| `antimony` | 3.1.3 | 3.3.0 |
| `anyio` | - | 4.16.0 |
| `backoff` | 2.2.1 | - |
| `certifi` | 2026.10.19 | 2026.11.20 |
| `chardet` | 7.6.0 | - |
| `charset-normalizer` | 3.5.2 | 3.5.3 |
| `click` | 8.5.0 | 8.5.1 |
| `cloudpickle` | 3.1.2 | 3.1.3 |
| `colorbrewer` | 0.3 | - |
| `colour` | 0.1.5 | - |
| `cycler` | 0.12.1 | - |
| `decorator` | 5.3.1 | - |
| `deepmerge` | 3.0.1 | - |
| `dill` | 0.4.1 | - |
| `fastexcel` | - | 0.21.0 |
| `fonttools` | 4.66.1 | - |
| `h11` | - | 0.16.0 |
| `h5netcdf` | 1.8.1 | 1.8.3 |
| `hdf5plugin` | - | 7.1.0 |
| `httpcore2` | - | 2.16.2 |
| `httpx2` | - | 2.16.2 |
| `httpx2-jsfetch` | - | 1.0 |
| `igraph` | 1.0.0 | - |
| `kiwisolver` | 1.5.1 | - |
| `libroadrunner` | 2.11.0 | - |
| `markdown` | 3.11 | 3.11.3 |
| `markdown-it-py` | 4.2.0 | 4.3.0 |
| `matplotlib` | 3.11.2 | - |
| `multiprocess` | 0.70.19 | - |
| `narwhals` | 2.26.0 | 2.29.0 |
| `networkx` | 3.7 | - |
| `numpy` | 2.5.3 | 2.5.5 |
| `packaging` | 26.3 | 26.4 |
| `pandas` | 3.0.6 | 3.1.1 |
| `petab` | 0.9.0 | 0.10.0 |
| `pillow` | 12.3.0 | 13.0.0 |
| `pint` | 0.26.1 | 0.26.2 |
| `pkdb` | - | 0.12.20 |
| `pkpdsim` | 0.11.0 | 0.58.0 |
| `pkpdutils` | 1.3.0 | 2.0.2 |
| `pkpdutils-core` | - | 0.8.0 |
| `platformdirs` | 4.12.4 | 4.14.8 |
| `polars` | - | 1.44.2 |
| `polars-runtime-32` | - | 1.44.2 |
| `py4cytoscape` | 1.13.0 | - |
| `pydantic` | 2.14.1 | 2.14.4 |
| `pydantic-core` | 2.50.1 | 2.50.5 |
| `pymdown-extensions` | 12.1 | 13.1.2 |
| `pymetadata` | 0.8.1 | 0.9.2 |
| `pymetadata-core` | - | 0.5.0 |
| `pyparsing` | 3.3.3 | - |
| `python-dateutil` | 2.9.0.post0 | 4.0.0 |
| `pyyaml` | 6.0.3 | 6.0.4 |
| `salib` | 1.6.0 | - |
| `sbmlode` | 0.3.0 | - |
| `sbmlsim` | 0.13.0 | 0.66.1 |
| `sbmlsim-core` | - | 0.64.0 |
| `sbmlutils` | 0.17.0 | 0.19.1 |
| `seaborn` | 0.13.2 | - |
| `simrun` | - | 0.7.0 |
| `six` | 1.17.0 | - |
| `texttable` | 1.7.0 | - |
| `threadpoolctl` | 3.7.0 | 3.8.0 |
| `truststore` | - | 0.10.5 |
| `typing-inspection` | 0.4.4 | 0.4.5 |
| `typst` | 0.15.0 | 0.15.2 |
| `tzdata` | 2026.5 | 2026.6 |
| `zensical` | 0.0.70 | 0.1.3 |
| `zensical-ui` | - | 0.0.43 |

</details>

### Data

- Removed: `icg/Jost1987`, `icg/Ott1993`
- Changed: `icg/Andersen1999`, `icg/Anzai2020`, `icg/Branch1976`, `icg/Burns1991`, `icg/Caesar1961`, `icg/Cherrik1960`, `icg/Chijiiwa2000`, `icg/DOnofrio2014`, `icg/Figg1995`, `icg/Gadano1997`, `icg/Gelman1984`, `icg/Geneve1990`, `icg/Grainger1983`, `icg/Grundmann1992`, `icg/Haimerl2016`, `icg/Hashimoto2000`, `icg/Herold2001`, `icg/Huet1980`, `icg/Huet1983`, `icg/Kagawa2017`, `icg/Kamimori2000`, `icg/Kanstrup1987`, `icg/Kawasaki1988`, `icg/Kawasaki1991`, `icg/Kearns1990`, `icg/Keiding1993`, `icg/Klockowski1990`, `icg/Leevy1962`, `icg/Leevy1967`, `icg/Ma2008`, `icg/Marigold1981`, `icg/Martin1975`, `icg/Martin1976`, `icg/Meijer1988`, `icg/Moeller1998`, `icg/Moeller2018`, `icg/Niemann2000`, `icg/Ohwada2006`, `icg/Okochi2002`, `icg/Peng2015`, `icg/Pind2016`, `icg/Roberts1976`, `icg/Sakka2006`, `icg/Seyama2009`, `icg/Skak1987`, `icg/Soons1991`, `icg/Stockmann2009`, `icg/Sunagawa2021`, `icg/SwineLeipzig2014`, `icg/Thomas2015`, `icg/Wakabayashi2004`, `icg/Wood1979`

### Analysis

#### Models

- `icg_body.xml`: changed, with the same species, reactions and parameter values
- `icg_body_flat.xml`: changed, with the same species, reactions and parameter values
- `icg_liver.xml`: changed, with the same species, reactions and parameter values

#### Experiments

No changes.

#### Fits

No changes.

## Release notes for icg-model 1.1.0

Made from pkdb_models 3a0b49144b with pkpdsim 0.11.0.

The changes since 1.0.0.

### Core libraries

The versions of the core libraries cannot be compared, there is no lock file in the previous release. The release uses:

- pkpdsim 0.11.0
- sbmlsim 0.13.0
- sbmlutils 0.17.0

### Libraries

The versions cannot be compared, there is no lock file in the previous release.

### Data

- Added: `galactose/Wynne1989`, `icg/Andersen1999`, `icg/Anzai2020`, `icg/Branch1976`, `icg/Burns1991`, `icg/Caesar1961`, `icg/Cherrik1960`, `icg/Chijiiwa2000`, `icg/DOnofrio2014`, `icg/Figg1995`, `icg/Gadano1997`, `icg/Gelman1984`, `icg/Geneve1990`, `icg/Grainger1983`, `icg/Grundmann1992`, `icg/Haimerl2016`, `icg/Hashimoto2000`, `icg/Herold2001`, `icg/Huet1980`, `icg/Huet1983`, `icg/Jost1987`, `icg/Kagawa2017`, `icg/Kamimori2000`, `icg/Kanstrup1987`, `icg/Kawasaki1988`, `icg/Kawasaki1991`, `icg/Kearns1990`, `icg/Keiding1993`, `icg/Klockowski1990`, `icg/Leevy1962`, `icg/Leevy1967`, `icg/Ma2008`, `icg/Marigold1981`, `icg/Martin1975`, `icg/Martin1976`, `icg/Meijer1988`, `icg/Moeller1998`, `icg/Moeller2018`, `icg/Niemann2000`, `icg/Ohwada2006`, `icg/Okochi2002`, `icg/Ott1993`, `icg/Peng2015`, `icg/Pind2016`, `icg/Roberts1976`, `icg/Sakka2006`, `icg/Seyama2009`, `icg/Skak1987`, `icg/Soons1991`, `icg/Stockmann2009`, `icg/Sunagawa2021`, `icg/SwineLeipzig2014`, `icg/Thomas2015`, `icg/Wakabayashi2004`, `icg/Wood1979`

### Analysis

#### Models

- `icg_body.xml`: added 6 parameters; removed 29 parameters; changed values `COBW` 0.833333 → 1.25, `HCT` 0.51 → 0.45
- `icg_body_flat.xml`: added 1 reaction, 8 parameters; removed 30 parameters; changed values `COBW` 0.833333 → 1.25, `HCT` 0.51 → 0.45, `LI__ICGIM_Km` 0.0216592 → 0.025, `LI__ICGIM_Vmax` 0.0369599 → 0.0981896, `LI__ICGLI2CA_Km` 0.0123887 → 0.0063872, `LI__ICGLI2CA_Vmax` 0.000943673 → 0.000649489
- `icg_liver.xml`: added 1 reaction, 2 parameters; removed 1 parameter; changed values `ICGIM_Km` 0.0216592 → 0.025, `ICGIM_Vmax` 0.0369599 → 0.0981896, `ICGLI2CA_Km` 0.0123887 → 0.0063872, `ICGLI2CA_Vmax` 0.000943673 → 0.000649489

#### Experiments

- Added: `Andersen1999`, `Branch1976`, `Burns1991`, `CTPscoremapping`, `Caesar1961`, `Cherrik1960`, `Chijiiwa2000`, `ClassificationData`, `DOnofrio2014`, `DoseDependencyExperiment`, `Gadano1997`, `Grainger1983`, `Grundmann1992`, `Huet1983`, `ICGPKBilirubinScan`, `ICGPKBloodFlowScan`, `ICGPKBodyweightScan`, `ICGPKCirrhosisScan`, `ICGPKDoseScan`, `ICGPKHepatectomyScan`, `ICGPKLiverVolumeScan`, `ICGPKOatp1b3Scan`, `ICGPKcorrelation`, `Kamimori2000`, `Kanstrup1987`, `Kawasaki1988`, `Kawasaki1991`, `Keiding1993`, `Klockowski1990`, `Leevy1962`, `Leevy1967`, `Martin1975`, `Martin1976`, `Meijer1988`, `Niemann2000`, `Ohwada2006`, `ReferenceTimecourse`, `Sakka2006`, `Soons1991`, `Thomas2015`

#### Fits

- `PK`: `PK_20261020_010006__506c2`, no fit record in the previous release

## Release notes for icg-model 1.0.0

We are pleased to release a new version of the icg-model including the 
following changes:

### Features
- sbml4humans report
- model visualization with cy3sbml
- model annotations
- zenodo integration

Your icg-model team

## Release notes for icg-model 0.9.0

We are pleased to release a new version of the icg-model including the 
following changes:

### Features
- sbml4humans report
- model visualization with cy3sbml
- model annotations

Your icg-model team

