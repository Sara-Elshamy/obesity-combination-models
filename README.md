# Do obesity drugs add up? Testing combination models on public trial results

A small, reproducible study of one question: when two weight-loss drugs are given together, is the combined effect the sum of the parts, something less, or something more?

I used only results that sponsors posted on ClinicalTrials.gov, pulled live from the API v2 by the script. No patient-level data is used.

**This is a personal learning project. It is not affiliated with, reviewed by, or endorsed by Roche, Genentech, Novo Nordisk, Eli Lilly or any trial sponsor, and it is not medical advice.**

## Data

| Trial | What it tests | Endpoint used |
|---|---|---|
| NCT05616013 (BELIEVE, phase 2) | bimagrumab 0/10/30 mg/kg x semaglutide 0/1.0/2.4 mg, full 3x3 factorial | LS-mean change in body weight (kg) at week 48, with SE, converted to % of arm baseline weight |
| NCT02453711 (phase 2) | once-daily semaglutide 0.05 to 0.4 mg vs placebo | % change in body weight at week 52 |
| NCT03856047 (phase 2) | weekly cagrilintide 0.3 to 4.5 mg vs placebo | % change in body weight at week 26 |
| NCT04982575 (phase 2, type 2 diabetes) | cagrilintide 2.4 + semaglutide 2.4 vs semaglutide 2.4 | % change in body weight at week 32 |

The factorial trial is the useful one: every combination arm has its own monotherapy arms and a shared placebo arm in the same population, so the combination models can be tested without crossing trials.

## Models compared

Effects are weight lost beyond placebo, as a fraction of body weight (E1, E2 for each drug alone).

- **Additive:** E1 + E2
- **Multiplicative (Bliss-type):** 1 - (1 - E1)(1 - E2). Each drug removes a share of the weight that is left.
- **Highest single agent:** max(E1, E2)
- **Shared ceiling (Loewe-type):** both drugs push toward one common maximum effect. The ceiling is fitted on three combination arms and used to predict the fourth (leave-one-out), so the score is a fair out-of-sample check.

## Results (BELIEVE, week 48, % body weight lost beyond placebo)

| Combination | Bima alone | Sema alone | Observed (SE) | Additive | Multiplicative | Highest single | Shared ceiling |
|---|---|---|---|---|---|---|---|
| bima 10 + sema 1.0 | 2.7 | 6.2 | 8.7 (1.7) | 8.9 | 8.7 | 6.2 | 7.8 |
| bima 10 + sema 2.4 | 2.7 | 10.6 | 10.1 (1.8) | 13.3 | 13.0 | 10.6 | 12.0 |
| bima 30 + sema 1.0 | 5.5 | 6.2 | 9.8 (1.7) | 11.7 | 11.3 | 6.2 | 9.7 |
| bima 30 + sema 2.4 | 5.5 | 10.6 | 13.4 (1.7) | 16.1 | 15.5 | 10.6 | 12.5 |

| Model | Mean error (pts) | RMSE (pts) | Chi-square, 4 arms | Approx. p |
|---|---|---|---|---|
| Additive | +2.0 | 2.3 | 6.7 | 0.16 |
| Multiplicative | +1.6 | 1.9 | 4.8 | 0.31 |
| Highest single agent | -2.1 | 2.6 | 9.1 | 0.06 |
| Shared ceiling (leave-one-out) | 0.0 | 1.1 | 1.7 | 0.80 |

![combination models](outputs/combination_models.png)

What I take from it:

1. **The combination helps, but less than the sum.** Additivity over-predicted all 4 arms: by only 0.2 points at the lowest doses, but by 2 to 3 points once either drug was at its higher dose. The gap grows as the single-drug effects grow, which is what a shared ceiling predicts. Three of the four combinations beat the better single drug; bimagrumab 10 mg/kg added nothing measurable on top of semaglutide 2.4 mg (10.1 vs 10.6).
2. **A shared ceiling of about 29% body weight beyond placebo fits best.** It predicts the held-out arm within about 1 point on average. With only four combination arms and SEs near 1.7 points, none of the models can be rejected at 5%, so this is a lean, not a verdict.
3. **Dose-response for the single agents.** Emax fits give semaglutide (daily oral, 52 weeks) Emax 14.7% with ED50 0.14 mg, and cagrilintide (weekly, 26 weeks) Emax 8.6% with ED50 0.66 mg. The cagrilintide trial was only 26 weeks, so its ceiling is likely underestimated.
4. **CagriSema looks different.** In NCT04982575, adding cagrilintide 2.4 mg on top of semaglutide 2.4 mg added about 9.7 points, more than cagrilintide alone gave vs placebo in the obesity trial (6.5 points). That points to at least additive, maybe more, for that pair. But it crosses populations (diabetes vs obesity), durations and has no placebo arm, so I treat it as a question, not a finding.

![dose grid](outputs/dose_grid.png)

The dose-grid figure is an illustration, not a prediction: it combines the two single-agent Emax curves (from different trials and durations) and borrows the ceiling fitted on the bimagrumab pair. It shows why the model choice matters for trial design. At the top doses, additivity predicts about 18% beyond placebo and the shared ceiling about 14%. Under a ceiling, the contours flatten, so past a point a higher dose of either drug buys little, and the better choice is often the dose with fewer side effects.

## Caveats

- Percent changes are LS-mean kg changes divided by each arm's mean baseline weight, so they are approximations of the sponsor's % endpoint.
- The SEs treat arms as independent, but all are compared to one placebo arm, so the arm errors are correlated. The chi-square values are rough.
- Total weight hides what is lost. Bimagrumab is meant to preserve lean mass, so a combination that looks "less than additive" on the scale could still be better on fat mass. The posted results include body composition outcomes that a next version should model.
- Summary-level data only. Arms are small (31 to 51 people).

## What I would do with patient-level data

- A longitudinal exposure-response model (mixed-effects, with time course toward a plateau) instead of single time points.
- A general response-surface model with an interaction parameter (Greco-type) and its confidence interval, fitted across all nine arms at once.
- Separate fat-mass and lean-mass endpoints, and covariates such as baseline BMI and diabetes status.
- Simulate candidate dose combinations for a phase 2b design, with power to detect departure from additivity.

## Run it

```
pip install numpy scipy matplotlib
python obesity_combo.py
```

Writes `outputs/results.json`, `outputs/combination_table.csv` and two figures.

Sara Elshamy, M.S. Data Science student, University of Rochester.
