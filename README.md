# Physical activity and depressive symptoms in US adults

**A propensity-score analysis of NHANES 2009–2012.** This project shows a standard real-world evidence workflow on public data: defining the population, fitting a propensity score, matching and weighting, checking covariate balance, estimating effects and testing sensitivity to unmeasured confounding.

## Question

Among US adults, are people who do moderate or vigorous recreational physical activity less likely to report depressive symptoms than comparable inactive adults?

| Element | Definition |
|---|---|
| Population | Adults aged 20 or older in the NHANES 2009–2010 and 2011–2012 cycles |
| Exposure | Moderate or vigorous sports, fitness or recreational activity (`PhysActive` = Yes) |
| Comparator | No such activity |
| Outcome | Feeling down, depressed or hopeless on several days or more in the past two weeks (PHQ-9 item 2, `Depressed`) |
| Confounders | Age, sex, race/ethnicity, education, income-to-poverty ratio, BMI, smoking (100+ cigarettes ever), alcohol use, diabetes, survey cycle |

## Methods

The primary analysis is in R ([`R/analysis.Rmd`](R/analysis.Rmd), rendered to `reports/analysis.html`) and uses MatchIt, WeightIt and cobalt. A Python version ([`src/analysis.py`](src/analysis.py)) reproduces it independently.

1. **Population.** Duplicate participants from the resampled teaching data were removed, then adults with complete data were kept.
2. **Propensity score.** Logistic regression of exposure on all confounders, with quadratic terms for age and BMI.
3. **Matching (ATT).** 1:1 nearest-neighbour matching on the logit of the propensity score, without replacement, in random order, with a caliper of 0.2 SD (Austin, 2011). Standard errors are clustered on matched pairs.
4. **Weighting (ATE).** Stabilized inverse probability of treatment weights. In R, standard errors come from M-estimation, which accounts for estimating the weights (`glm_weightit`). In Python they come from a 500-sample bootstrap that refits the propensity model each time.
5. **Balance.** Standardized mean differences (SMD), with |SMD| < 0.1 as the target.
6. **Effect measures.** Risk difference, risk ratio and odds ratio.
7. **Sensitivity.** E-value for the matched risk ratio (VanderWeele & Ding, 2017).

## Results

| Step | n |
|---|---|
| Rows in teaching data | 10,000 |
| Unique participants | 6,779 |
| Adults aged 20 or older | 4,654 |
| Complete data (analytic sample) | 3,779 (1,984 active, 1,795 inactive) |
| Matched pairs | 1,277 (R), 1,275 (Python) |

Before adjustment, active adults were better educated, had higher incomes, were younger and had lower BMI (largest |SMD| = 0.54). After matching and after weighting, every covariate had |SMD| < 0.1 (largest 0.047 after matching and 0.016 after weighting in the Python run).

Primary estimates (R):

| Analysis | Risk difference | Risk ratio | Odds ratio |
|---|---|---|---|
| Crude | −8.6 pp (−11.3 to −6.0) | 0.68 (0.60–0.76) | 0.60 (0.52–0.71) |
| PS matched (ATT) | −5.2 pp (−8.5 to −2.0) | 0.79 (0.68–0.92) | 0.74 (0.61–0.89) |
| IPTW (ATE) | −5.5 pp (−8.5 to −2.6) | 0.78 (0.68–0.89) | 0.73 (0.61–0.86) |

The Python run agrees: matched risk ratio 0.80 (0.69–0.92), IPTW risk ratio 0.78 (0.67–0.89). The small differences come from the random matching order and the different variance estimators.

The crude prevalence of depressive symptoms was 18.0% in active and 26.6% in inactive adults. Confounder adjustment shrank the association by about 40% but did not remove it, and both estimators agree. **E-value:** an unmeasured confounder would need a risk-ratio association of about 1.85 with both exposure and outcome to explain away the matched estimate, and about 1.41 to move its confidence interval to the null.

![Covariate balance](figures/love_plot_R.png)
![Propensity score overlap](figures/ps_overlap.png)

## Limitations

- **Cross-sectional data.** Exposure and outcome were measured at the same time, so reverse causation is likely: depression reduces activity. The estimates are associations adjusted for measured confounders, not causal effects.
- **Teaching data, not the survey design.** The NHANES R package resamples the survey to approximate the US population. Strata, PSUs and survey weights are not available, so the confidence intervals do not reflect the complex survey design.
- **Self-report.** Activity and symptoms are self-reported, and the outcome is one PHQ-9 item, not a validated depression diagnosis.
- **Complete-case analysis.** 875 adults were excluded for missing data, mainly on the depression item (550), alcohol use (534) and income (366), which overlap. Multiple imputation would be the next step.
- **Matching discards treated participants.** About 700 of the 1,984 active adults had no match within the caliper, so the matched ATT refers to the matchable part of the population.

## Run it

R (primary):

```r
install.packages(c("MatchIt", "WeightIt", "cobalt", "sandwich", "lmtest", "ggplot2", "rmarkdown"))
```

```bash
./scripts/get_data.sh
cd R && Rscript -e 'rmarkdown::render("analysis.Rmd", output_dir = "../reports")'
```

Python:

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
./scripts/get_data.sh
python src/analysis.py
```

R writes `reports/analysis.html`, `results/R/effects.csv` and `figures/love_plot_R.png`. Python writes `results/*.csv` and `figures/*.png`. Tested with R 4.5.3 (MatchIt 4.7.2, WeightIt 2.2.0, cobalt 5.1.0) and Python 3.13.

## Data and references

- NHANES teaching data: R package `NHANES` by Randall Pruim, from CDC/NCHS NHANES 2009–2012.
- Austin, P. C. (2011). Optimal caliper widths for propensity-score matching. *Pharmaceutical Statistics, 10*(2), 150–161.
- VanderWeele, T. J., & Ding, P. (2017). Sensitivity analysis in observational research: Introducing the E-value. *Annals of Internal Medicine, 167*(4), 268–274.
