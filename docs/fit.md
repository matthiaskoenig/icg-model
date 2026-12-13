# Fit

The adopted fits with their parameters and the figures of their reports. Every figure is interactive: a click on a legend entry hides its curves, a click on a curve selects it and the pointer reads out the point under it.

## PK_20261020_010006__506c2

[Fit report](https://matthiaskoenig.github.io/icg-model/fit/PK_20261020_010006__506c2/index.html) · [Methods report (PDF)](https://matthiaskoenig.github.io/icg-model/fit/PK_20261020_010006__506c2/report.pdf)

| Parameter | Value | Unit | Confidence interval | Identifiability |
| --- | --- | --- | --- | --- |
| `LI__ICGEX_k` | 0.03754 | 1/(min) | 0.01174 - 0.2314 | identifiable |
| `LI__ICGIM_Vmax` | 0.09819 | (mmol)/(min)/l | 0.05451 - 0.586 | identifiable |
| `LI__ICGLI2BI_k` | 0.005782 | 1/(min) | 0.002843 - 0.03903 | identifiable |
| `LI__ICGLI2CA_Km` | 0.006387 | mmol/l | open - 0.07235 | non_identifiable_lower |
| `LI__ICGLI2CA_Vmax` | 0.0006495 | (mmol)/(min)/l | 0.000234 - 0.002398 | identifiable |

### Traces of the optimizers

<figure class="release-figure" data-figure="fit/PK_20261020_010006__506c2/plots/traces" data-figure-spec-src="fit/PK_20261020_010006__506c2/plots/traces.spec.js"><img src="fit/PK_20261020_010006__506c2/plots/traces.svg" alt="Traces of the optimizers" loading="lazy"><figcaption>Cost of the optimizers over their steps.</figcaption></figure>

### Waterfall

<figure class="release-figure" data-figure="fit/PK_20261020_010006__506c2/plots/waterfall" data-figure-spec-src="fit/PK_20261020_010006__506c2/plots/waterfall.spec.js"><img src="fit/PK_20261020_010006__506c2/plots/waterfall.svg" alt="Waterfall" loading="lazy"><figcaption>Cost of the optimization runs, ordered.</figcaption></figure>

### Goodness of fit

<figure class="release-figure" data-figure="fit/PK_20261020_010006__506c2/plots/goodness_of_fit" data-figure-spec-src="fit/PK_20261020_010006__506c2/plots/goodness_of_fit.spec.js"><img src="fit/PK_20261020_010006__506c2/plots/goodness_of_fit.svg" alt="Goodness of fit" loading="lazy"><figcaption>Prediction against the measured data points, per kind of fit mapping, with the agreement of the training data, the lines of twofold and the metrics of the panel.</figcaption></figure>

### Bland-Altman

<figure class="release-figure" data-figure="fit/PK_20261020_010006__506c2/plots/bland_altman" data-figure-spec-src="fit/PK_20261020_010006__506c2/plots/bland_altman.spec.js"><img src="fit/PK_20261020_010006__506c2/plots/bland_altman.svg" alt="Bland-Altman" loading="lazy"><figcaption>Agreement of prediction and measurement as a ratio, per kind of fit mapping, with the agreement of the training data and the agreement of the panel.</figcaption></figure>

### Profile likelihood

<figure class="release-figure" data-figure="fit/PK_20261020_010006__506c2/plots/profiles" data-figure-spec-src="fit/PK_20261020_010006__506c2/plots/profiles.spec.js"><img src="fit/PK_20261020_010006__506c2/plots/profiles.svg" alt="Profile likelihood" loading="lazy"><figcaption>Profile likelihood of every parameter: the cost with the parameter fixed and the other parameters optimized, the threshold of the confidence level and the confidence interval.</figcaption></figure>

<script src="figures.js" defer></script>
