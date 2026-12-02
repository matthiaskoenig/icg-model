# Physiologically based pharmacokinetic (PBPK) model of indocyanine green

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.5552397.svg)](https://doi.org/10.5281/zenodo.5552397)
[![Release](https://img.shields.io/github/v/release/matthiaskoenig/icg-model)](https://github.com/matthiaskoenig/icg-model/releases)
[![Documentation](https://github.com/matthiaskoenig/icg-model/actions/workflows/docs.yml/badge.svg)](https://matthiaskoenig.github.io/icg-model/)
[![CI](https://github.com/matthiaskoenig/icg-model/actions/workflows/ci.yml/badge.svg)](https://github.com/matthiaskoenig/icg-model/actions/workflows/ci.yml)
[![Docker](https://img.shields.io/docker/v/matthiaskoenig/icg?sort=semver&label=docker)](https://hub.docker.com/r/matthiaskoenig/icg)
[![Python](https://img.shields.io/badge/python-3.14%20%7C%203.15-blue)](https://www.python.org)
[![Code license: MIT](https://img.shields.io/badge/code%20license-MIT-blue)](https://opensource.org/license/MIT)
[![Model license: CC BY-SA 4.0](https://img.shields.io/badge/model%20license-CC%20BY--SA%204.0-lightgrey)](https://creativecommons.org/licenses/by-sa/4.0/)

This repository provides the indocyanine green (ICG) physiologically based pharmacokinetic (PBPK) model of the ICG liver function tests: the distribution of ICG in the plasma, its hepatic uptake, its reflux into the plasma and its biliary excretion, with the effects of cirrhosis, hepatectomy, hepatic blood flow and bilirubin.

The model as an app, simulated in your browser. [Open the app on its own page](app.md) for a larger view.

<iframe id="model-app" src="icg_app.html" title="Physiologically based pharmacokinetic (PBPK) model of indocyanine green, app" style="width: 100%; height: 1200px; border: 0;"></iframe>
<script>
(() => {
  const frame = document.getElementById("model-app");
  const fit = () => {
    const page = frame.contentDocument?.body;
    if (page) frame.style.height = `${page.scrollHeight}px`;
  };
  frame.addEventListener("load", () => {
    fit();
    if (frame.contentDocument) new ResizeObserver(fit).observe(frame.contentDocument.body);
  });
})();
</script>

![model overview](images/icg_model.png)

## How to cite

> Köller, A. & König, M. (2026). *Physiologically based pharmacokinetic (PBPK) model of indocyanine green*. Zenodo. https://doi.org/10.5281/zenodo.5552397

## License

* Source Code: [MIT](https://opensource.org/license/MIT)
* Documentation: [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/)
* Models: [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/)

This program is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
PARTICULAR PURPOSE.

## Funding

Adrian Köller and Matthias König were supported by the Federal Ministry of Education and Research (BMBF, Germany) within the research network Systems Medicine of the Liver (LiSyM) by grant number 031L0054. Matthias König was supported by the Federal Ministry of Research, Technology and Space (BMFTR, Germany) within ATLAS by grant number 031L0304B and by the German Research Foundation (DFG) within the Research Unit Program FOR 5151 QuaLiPerF (Quantifying Liver Perfusion-Function Relationship in Complex Resection - A Systems Medicine Approach) by grant number 436883643 and by grant number 465194077 (Priority Programme SPP 2311, Subproject SimLivA). This work was supported by the BMBF-funded de.NBI Cloud within the German Network for Bioinformatics Infrastructure (de.NBI) (031A537B, 031A533A, 031A538A, 031A533B, 031A535A, 031A537C, 031A534A, 031A532B).

&copy; 2021-2026 Adrian Köller and Matthias König
