# Escapee Assessment Tool — Onset Deviation Score Calculator

An interactive tool for quantifying how much later an individual's age at
symptom onset (AAO) lies compared to a reference group of individuals with
the same genetic variant, and for classifying whether the individual is an
"escapee": someone whose onset is at least a threshold number of standard
deviations later than the reference mean.

The tool accompanies the paper *Smulders et al., submitted* (reference to
be updated upon acceptance).

**Live version:** https://michellesmulders.shinyapps.io/escapee-assessment-tool/

## What it does

Given a reference sample (either summary statistics or raw values) and an
individual's AAO, the tool computes:

- the **onset deviation score**: the individual's deviation from the
  reference mean in units of the reference SD;
- its **95% confidence interval**, accounting for sampling uncertainty in
  the reference mean and SD (Crawford & Garthwaite, 2002);
- the **probability** that the true onset deviation score exceeds the
  escapee threshold;
- a **classification**: escapee (entire CI above the threshold),
  inconclusive (CI spans the threshold), or not an escapee.

For asymptomatic individuals, the score is a lower bound that increases
with each additional symptom-free year; the tool takes this into account
and reports the age from which the individual would be classified as an
escapee.

## Running the tool

The live version runs in any browser (link above). To run locally:

```r
install.packages("shiny")
shiny::runGitHub("escapee-assessment-tool", "OssenkoppeLab")
```

Or clone/download this repository and run app.R in RStudio.

## How to use
1.	Reference sample — enter the mean, SD and sample size of the reference group
(e.g. as reported in a publication on the variant), or paste raw values. The
  individual being assessed should not be part of the reference sample.
2.	Individual — enter the age at symptom onset, or (for asymptomatic individuals)
the current age / age at last assessment, and check "Individual is asymptomatic".
3.	Threshold — the escapee threshold in SDs (default: 2).

## Methodology
The confidence interval is derived by inverting the noncentral t distribution 
(Crawford & Garthwaite, 2002), treating the individual's observed value as fixed 
and accounting for sampling uncertainty in the reference mean and SD. The classification 
rule requires the entire 95% CI to lie above the threshold, which corresponds to at least 
97.5% confidence that the true onset deviation score exceeds the threshold.

The framework can also be applied with an individual-level reference point instead of a 
population-based reference mean (e.g. comparing co-twins in monozygotic twin pairs discordant 
for onset) — see the accompanying paper.

## Validation cases

| Case | Reference (mean, SD, n) | Individual AAO | Onset deviation score | 95% CI | Classification |
|------|------------------------|----------------|-------|--------|----------------|
| PSEN1 P264L (paper, case 1) | 50.1, 4.8, 37 | 59.8 | +2.0 | 1.5–2.6 | Meets threshold, not established |
| APOE ε4/ε4 (paper, case 2) | 65.6, 8.2, 273 | 90.4 | +3.0 | 2.7–3.3 | Escapee |
| MZ twin (paper, case 3) | 3.66, 3.63, 25 | 11.3 | +2.1 | 1.4–2.8 | Meets threshold, not established |

## Privacy
The tool performs all calculations in memory and does not store or transmit any entered data. 
No personally identifiable information should be entered.

## References
Crawford, J. R., & Garthwaite, P. H. (2002). Investigation of the single case in neuropsychology: 
Confidence limits on the abnormality of test scores and test score differences. Neuropsychologia, 40(8), 1196–1208.

Smulders, M., et al. (submitted). [Full reference upon acceptance.]

## Contact
For questions or bug reports, please contact m.n.c.a.smulders@amsterdamumc.nl.
