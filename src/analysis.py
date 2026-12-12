"""Physical activity and depressive symptoms in US adults (NHANES 2009-2012).

Observational analysis with propensity-score methods:
  1. Cohort definition and complete-case selection
  2. Propensity-score model (logistic regression)
  3. 1:1 nearest-neighbour matching with caliper, plus inverse probability of
     treatment weighting (IPTW) as a second estimator
  4. Covariate balance (standardized mean differences)
  5. Outcome models: risk difference, risk ratio, odds ratio
  6. Sensitivity to unmeasured confounding (E-value)

Run:  python src/analysis.py data/NHANES.rda
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyreadr
import statsmodels.api as sm
import statsmodels.formula.api as smf

ROOT = Path(__file__).resolve().parents[1]
RES, FIG = ROOT / "results", ROOT / "figures"
RNG = np.random.default_rng(2026)
COVARIATES = ["Age", "Gender", "Race1", "Education", "Poverty", "BMI",
              "Smoke100", "Alcohol12PlusYr", "Diabetes", "SurveyYr"]


def load(path):
    d = pyreadr.read_r(path)["NHANES"]
    n_raw = len(d)
    # The NHANES teaching data set was resampled from the survey and
    # contains repeated participants: keep one row per ID.
    d = d.drop_duplicates("ID")
    flow = [("Rows in NHANES teaching data (2009-2012)", n_raw),
            ("Unique participants", len(d))]
    d = d[d.Age >= 20]
    flow.append(("Adults aged 20 or older", len(d)))
    need = COVARIATES + ["PhysActive", "Depressed"]
    d = d.dropna(subset=need).copy()
    flow.append(("Complete data on exposure, outcome and covariates", len(d)))
    d["treat"] = (d.PhysActive == "Yes").astype(int)
    d["outcome"] = d.Depressed.isin(["Several", "Most"]).astype(int)
    for c in ["Gender", "Race1", "Education", "Smoke100", "Alcohol12PlusYr",
              "Diabetes", "SurveyYr"]:
        d[c] = d[c].astype(str)
    return d.reset_index(drop=True), flow


PS_FORMULA = ("treat ~ Age + I(Age**2) + C(Gender) + C(Race1) + C(Education) + "
              "Poverty + BMI + I(BMI**2) + C(Smoke100) + C(Alcohol12PlusYr) + "
              "C(Diabetes) + C(SurveyYr)")


def design(d):
    """Numeric covariate matrix used for balance diagnostics."""
    x = pd.get_dummies(d[COVARIATES], drop_first=False, dtype=float)
    return x


def smd(x, t, w=None):
    w = np.ones(len(t)) if w is None else w
    out = {}
    for c in x.columns:
        a, b = x[c][t == 1], x[c][t == 0]
        wa, wb = w[t == 1], w[t == 0]
        ma, mb = np.average(a, weights=wa), np.average(b, weights=wb)
        # pooled SD from the unweighted sample, as is conventional
        sd = np.sqrt((x[c][t == 1].var() + x[c][t == 0].var()) / 2)
        out[c] = 0.0 if sd == 0 else (ma - mb) / sd
    return pd.Series(out)


def match(d, caliper_sd=0.2):
    """1:1 greedy nearest-neighbour matching on the logit of the PS,
    without replacement, caliper = 0.2 SD of the logit (Austin 2011)."""
    lp = np.log(d.ps / (1 - d.ps))
    cal = caliper_sd * lp.std()
    treated = d.index[d.treat == 1].to_numpy()
    controls = set(d.index[d.treat == 0])
    ctrl_lp = lp[list(controls)]
    pairs = []
    for i in RNG.permutation(treated):
        if ctrl_lp.empty:
            break
        dist = (ctrl_lp - lp[i]).abs()
        j = dist.idxmin()
        if dist[j] <= cal:
            pairs.append((i, j))
            ctrl_lp = ctrl_lp.drop(j)
    m = []
    for k, (i, j) in enumerate(pairs):
        m += [(i, k), (j, k)]
    idx, pair = zip(*m)
    out = d.loc[list(idx)].copy()
    out["pair"] = pair
    return out


def effect(df, cluster=None):
    """Risk difference (linear model), risk ratio (Poisson model) and odds
    ratio (logistic model), with robust or pair-clustered standard errors."""
    kw = ({"cov_type": "cluster", "cov_kwds": {"groups": cluster}}
          if cluster is not None else {"cov_type": "HC1"})
    res = {}
    for name, fam, transform in [
        ("Risk difference", sm.families.Gaussian(), lambda b: b),
        ("Risk ratio", sm.families.Poisson(), np.exp),
        ("Odds ratio", sm.families.Binomial(), np.exp),
    ]:
        mod = smf.glm("outcome ~ treat", data=df, family=fam).fit(**kw)
        b, se = mod.params["treat"], mod.bse["treat"]
        res[name] = (transform(b), transform(b - 1.96 * se),
                     transform(b + 1.96 * se), mod.pvalues["treat"])
    return pd.DataFrame(res, index=["estimate", "ci_low", "ci_high", "p"]).T


def iptw_weights(d):
    """Stabilized ATE weights from a fresh PS fit, truncated at the
    1st/99th percentile."""
    ps = smf.glm(PS_FORMULA, data=d, family=sm.families.Binomial()).fit().predict(d)
    t = d.treat.to_numpy()
    p1 = t.mean()
    w = np.where(t == 1, p1 / ps, (1 - p1) / (1 - ps))
    return np.clip(w, *np.percentile(w, [1, 99]))


def iptw_point(d, w):
    t, y = d.treat.to_numpy(), d.outcome.to_numpy()
    r1 = np.average(y[t == 1], weights=w[t == 1])
    r0 = np.average(y[t == 0], weights=w[t == 0])
    return np.array([r1 - r0, r1 / r0, (r1 / (1 - r1)) / (r0 / (1 - r0))])


def iptw_effect(d, n_boot=500):
    """IPTW estimates with percentile bootstrap CIs; the propensity model is
    refitted in every bootstrap sample."""
    est = iptw_point(d, iptw_weights(d))
    boots = []
    for _ in range(n_boot):
        b = d.sample(len(d), replace=True,
                     random_state=int(RNG.integers(1 << 31))).reset_index(drop=True)
        boots.append(iptw_point(b, iptw_weights(b)))
    boots = np.array(boots)
    lo, hi = np.percentile(boots, [2.5, 97.5], axis=0)
    null = np.array([0, 1, 1])
    p = [min(1, 2 * min((boots[:, k] <= null[k]).mean(), (boots[:, k] >= null[k]).mean()))
         for k in range(3)]
    return pd.DataFrame({"estimate": est, "ci_low": lo, "ci_high": hi, "p": p},
                        index=["Risk difference", "Risk ratio", "Odds ratio"])


def evalue(rr, lo, hi):
    """E-value (VanderWeele & Ding 2017) for a risk ratio and its CI limit
    closest to the null."""
    def ev(r):
        r = 1 / r if r < 1 else r
        return r + np.sqrt(r * (r - 1))
    ci = hi if rr < 1 else lo
    ci_ev = 1.0 if (lo <= 1 <= hi) else ev(ci)
    return ev(rr), ci_ev


def main(path):
    RES.mkdir(exist_ok=True)
    FIG.mkdir(exist_ok=True)
    d, flow = load(path)
    pd.DataFrame(flow, columns=["step", "n"]).to_csv(RES / "flow.csv", index=False)

    ps_mod = smf.glm(PS_FORMULA, data=d, family=sm.families.Binomial()).fit()
    d["ps"] = ps_mod.predict(d)
    x = design(d)
    t = d.treat.to_numpy()

    w = iptw_weights(d)

    m = match(d)
    xm, tm = design(m), m.treat.to_numpy()

    bal = pd.DataFrame({
        "SMD unadjusted": smd(x, t),
        "SMD matched": smd(xm, tm),
        "SMD IPTW": smd(x, t, w),
    }).round(3)
    bal.to_csv(RES / "balance.csv")

    crude = effect(d)
    matched = effect(m, cluster=m.pair.to_numpy())
    iptw = iptw_effect(d)
    out = pd.concat({"Crude": crude, "PS matched (ATT)": matched,
                     "IPTW (ATE)": iptw}, names=["analysis", "measure"])
    out.index.names = ["analysis", "measure"]
    out.round(4).to_csv(RES / "effects.csv")

    rr = matched.loc["Risk ratio"]
    ev_point, ev_ci = evalue(rr.estimate, rr.ci_low, rr.ci_high)

    summary = {
        "n_analytic": len(d), "n_active": int(t.sum()),
        "n_matched_pairs": int(m.pair.nunique()),
        "prev_active": d.outcome[t == 1].mean(),
        "prev_inactive": d.outcome[t == 0].mean(),
        "max_abs_smd_unadjusted": bal["SMD unadjusted"].abs().max(),
        "max_abs_smd_matched": bal["SMD matched"].abs().max(),
        "max_abs_smd_iptw": bal["SMD IPTW"].abs().max(),
        "evalue_point": ev_point, "evalue_ci": ev_ci,
        "max_iptw_weight": float(w.max()),
    }
    pd.Series(summary).round(4).to_csv(RES / "summary.csv", header=["value"])

    # Figures: propensity-score overlap and love plot
    fig, ax = plt.subplots(figsize=(6, 3.5))
    bins = np.linspace(0, 1, 41)
    ax.hist(d.ps[t == 1], bins, alpha=.6, label="Physically active")
    ax.hist(d.ps[t == 0], bins, alpha=.6, label="Not active")
    ax.set_xlabel("Propensity score")
    ax.set_ylabel("Participants")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(FIG / "ps_overlap.png", dpi=150)

    b = bal.reindex(bal["SMD unadjusted"].abs().sort_values().index)
    fig, ax = plt.subplots(figsize=(6, 0.22 * len(b) + 1))
    y = np.arange(len(b))
    ax.scatter(b["SMD unadjusted"].abs(), y, label="Unadjusted", marker="o")
    ax.scatter(b["SMD matched"].abs(), y, label="Matched", marker="s")
    ax.scatter(b["SMD IPTW"].abs(), y, label="IPTW", marker="^")
    ax.axvline(0.1, ls="--", c="grey", lw=1)
    ax.set_yticks(y, b.index, fontsize=7)
    ax.set_xlabel("Absolute standardized mean difference")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "love_plot.png", dpi=150)

    print(pd.DataFrame(flow, columns=["step", "n"]).to_string(index=False))
    print(out.round(3).to_string())
    print(pd.Series(summary).round(3).to_string())


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "data" / "NHANES.rda"))
