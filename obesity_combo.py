"""Do anti-obesity drugs add up? Testing combination-efficacy models on public ClinicalTrials.gov results.

Data (all pulled live from the ClinicalTrials.gov API v2, results posted by sponsors):
  NCT05616013  bimagrumab x semaglutide 3x3 factorial (BELIEVE, phase 2), change in body weight (kg) at week 48 + baseline weight
  NCT02453711  once-daily semaglutide dose ranging (phase 2), % change in body weight at week 52
  NCT03856047  cagrilintide dose ranging (phase 2), % change in body weight at week 26
  NCT04982575  cagrilintide + semaglutide vs semaglutide in type 2 diabetes (phase 2), % change at week 32
Run: python obesity_combo.py   (writes outputs/)
"""
import json, os, re, urllib.request
import numpy as np
from scipy.optimize import least_squares
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs"); os.makedirs(OUT, exist_ok=True)
def study(nct):
    return json.loads(urllib.request.urlopen(urllib.request.Request(f"https://clinicaltrials.gov/api/v2/studies/{nct}", headers={"User-Agent": "student-project/0.1"}), timeout=60).read())

def outcome(d, title_re):
    for o in d["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]:
        if re.search(title_re, o["title"], re.I):
            g = {x["id"]: x["title"] for x in o["groups"]}
            n = {c["groupId"]: int(c["value"]) for c in o["denoms"][0]["counts"]}
            rows = []
            for c in o["classes"]:
                for cat in c["categories"]:
                    for m in cat["measurements"]:
                        rows.append({"arm": g[m["groupId"]], "value": float(m["value"]), "spread": float(m["spread"]) if m.get("spread") else None, "n": n.get(m["groupId"])})
            return rows, o.get("dispersionType")
    raise KeyError(title_re)

# ---------- 1. factorial trial: bimagrumab x semaglutide ----------
d = study("NCT05616013")
kg, disp = outcome(d, r"^Change From Baseline in Body Weight at Week 48")
bl = {}
for me in d["resultsSection"]["baselineCharacteristicsModule"]["measures"]:
    if me["title"] == "Body Weight":
        g = {x["id"]: x["title"] for x in d["resultsSection"]["baselineCharacteristicsModule"]["groups"]}
        for m in me["classes"][0]["categories"][0]["measurements"]: bl[g[m["groupId"]]] = float(m["value"])

def doses(arm):
    # Arm names describe the full 72-week schedule; through week 48 "Placebo/30" got placebo and "10/30" got 10 mg/kg.
    bima = 0
    if arm.startswith("10 mg/kg") or arm.startswith("10/30"): bima = 10
    if arm.startswith("30 mg/kg"): bima = 30
    sema = 2.4 if "2.4 mg Semaglutide" in arm else (1.0 if "1.0 mg Semaglutide" in arm else 0)
    return bima, sema

fac = []
for r in kg:
    bima, sema = doses(r["arm"])
    pct = 100 * r["value"] / bl[r["arm"]]
    se = 100 * r["spread"] / bl[r["arm"]]          # LS-mean SE, scaled to % of mean baseline weight
    fac.append({"arm": r["arm"], "bimagrumab_mg_kg": bima, "semaglutide_mg": sema, "n": r["n"], "baseline_kg": bl[r["arm"]], "change_kg": r["value"], "change_pct": round(pct, 2), "se_pct": round(se, 2)})
pbo = next(f for f in fac if f["bimagrumab_mg_kg"] == 0 and f["semaglutide_mg"] == 0)
for f in fac:
    f["effect_vs_placebo_pct"] = round(f["change_pct"] - pbo["change_pct"], 2)     # negative = more weight lost
    f["se_vs_placebo_pct"] = round(float(np.hypot(f["se_pct"], pbo["se_pct"])), 2)
mono = {(f["bimagrumab_mg_kg"], f["semaglutide_mg"]): f for f in fac}
E = lambda b, s: -mono[(b, s)]["effect_vs_placebo_pct"] / 100                       # weight-loss effect as a positive fraction

# combination models (effects as fractions of body weight lost beyond placebo)
def additive(a, b, **k): return a + b
def multiplicative(a, b, **k): return 1 - (1 - a) * (1 - b)                        # each drug removes a share of the weight that is left
def hsa(a, b, **k): return max(a, b)                                                   # highest single agent
def shared_ceiling(a, b, emax): # both drugs push toward one common ceiling (Loewe-type with a shared Emax)
    s = a / (emax - a) + b / (emax - b); return emax * s / (1 + s)

combos = [f for f in fac if f["bimagrumab_mg_kg"] and f["semaglutide_mg"]]
obs = np.array([-f["effect_vs_placebo_pct"] / 100 for f in combos])
se = np.array([f["se_vs_placebo_pct"] / 100 for f in combos])
pairs = [(E(f["bimagrumab_mg_kg"], 0), E(0, f["semaglutide_mg"])) for f in combos]

def fit_emax(idx):
    r = least_squares(lambda p: [(shared_ceiling(*pairs[i], emax=p[0]) - obs[i]) / se[i] for i in idx], x0=[0.25], bounds=([max(max(pairs[i]) for i in idx) + 1e-3], [1.0]))
    return float(r.x[0])
emax_all = fit_emax(range(len(combos)))
preds = {"additive": [additive(*p) for p in pairs], "multiplicative": [multiplicative(*p) for p in pairs], "highest single agent": [hsa(*p) for p in pairs],
         "shared ceiling (leave-one-out Emax)": [shared_ceiling(*pairs[i], emax=fit_emax([j for j in range(len(combos)) if j != i])) for i in range(len(combos))]}
table = []
for i, f in enumerate(combos):
    row = {"arm": f["arm"], "bimagrumab_alone_pct": round(100 * pairs[i][0], 2), "semaglutide_alone_pct": round(100 * pairs[i][1], 2), "observed_pct": round(100 * obs[i], 2), "observed_se_pct": round(100 * se[i], 2)}
    for k, v in preds.items(): row[k] = round(100 * v[i], 2)
    table.append(row)
score = {k: {"mean_error_pct_points": round(float(np.mean(100 * (np.array(v) - obs))), 2), "rmse_pct_points": round(float(np.sqrt(np.mean((100 * (np.array(v) - obs)) ** 2))), 2),
             "chi2": round(float(np.sum(((np.array(v) - obs) / se) ** 2)), 2)} for k, v in preds.items()}

# ---------- 2. dose-response (Emax) for each monotherapy ----------
def emax_fit(rows, dose_re, pbo_re):
    p = next(r for r in rows if re.search(pbo_re, r["arm"], re.I))["value"]
    pts = []
    for r in rows:
        m = re.search(dose_re, r["arm"])
        if m and "Fast" not in r["arm"]: pts.append((float(m.group(1)), -(r["value"] - p)))
    x, y = np.array([a for a, _ in pts]), np.array([b for _, b in pts])
    res = least_squares(lambda q: q[0] * x / (q[1] + x) - y, x0=[y.max() * 1.2, np.median(x)], bounds=([0, 1e-4], [60, 100]))
    return {"doses": x.tolist(), "effect_vs_placebo_pct": y.round(2).tolist(), "Emax_pct": round(float(res.x[0]), 2), "ED50": round(float(res.x[1]), 3), "placebo_pct": p}
sema_rows, _ = outcome(study("NCT02453711"), r"Relative Change in Body Weight")
cagri_rows, _ = outcome(study("NCT03856047"), r"^Change in Body Weight \(%\)")
dr = {"semaglutide_daily_52wk (NCT02453711)": emax_fit(sema_rows, r"Semaglutide ([\d.]+) mg", r"Placebo"),
      "cagrilintide_weekly_26wk (NCT03856047)": emax_fit(cagri_rows, r"Cagrilintide ([\d.]+) mg", r"Placebo")}

# ---------- 3. cross-trial check: CagriSema in type 2 diabetes ----------
cs_rows, _ = outcome(study("NCT04982575"), r"^Percentage Change in Body Weight")
cs = {("combo" if "Cagrilintide 2.4 mg +" in r["arm"] else "sema"): r["value"] for r in cs_rows}
cagri_24 = next(v for dd, v in zip(dr["cagrilintide_weekly_26wk (NCT03856047)"]["doses"], dr["cagrilintide_weekly_26wk (NCT03856047)"]["effect_vs_placebo_pct"]) if dd == 2.4)
cagrisema = {"observed_combo_pct": cs["combo"], "observed_sema_alone_pct": cs["sema"], "observed_added_by_cagrilintide_pct": round(cs["combo"] - cs["sema"], 2),
             "cagrilintide_2.4_alone_vs_placebo_from_obesity_trial_pct": -cagri_24,
             "note": "Different populations (T2D vs obesity), durations (32 vs 26 weeks) and no placebo arm in NCT04982575, so this is a rough cross-trial check, not a test."}

# ---------- 4. simulate a dose grid under two models ----------
sm = dr["semaglutide_daily_52wk (NCT02453711)"]; cm = dr["cagrilintide_weekly_26wk (NCT03856047)"]
sd, cd = np.linspace(0, 0.4, 41), np.linspace(0, 4.5, 46)
es = sm["Emax_pct"] * sd / (sm["ED50"] + sd) / 100; ec = cm["Emax_pct"] * cd / (cm["ED50"] + cd) / 100
grid_add = 100 * (es[:, None] + ec[None, :]); grid_sc = 100 * shared_ceiling(es[:, None], ec[None, :], emax=emax_all)

# ---------- figures ----------
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
lab = [re.sub(r" Bimagrumab \+ ", " bima + ", f["arm"]).replace(" Semaglutide", " sema") for f in combos]
xs = np.arange(len(combos)); w = 0.17
ax[0].errorbar(xs - 2 * w, 100 * obs, yerr=196 * se, fmt="o", color="black", label="observed (95% CI)")
for k, (name, v) in enumerate(preds.items()):
    ax[0].plot(xs + (k - 1) * w, 100 * np.array(v), "s", label=name)
ax[0].set_xticks(xs); ax[0].set_xticklabels(lab, rotation=20, fontsize=8, ha="right"); ax[0].set_ylabel("% body weight lost beyond placebo, week 48")
ax[0].set_title("BELIEVE 3x3 factorial: observed vs predicted", fontsize=10); ax[0].legend(fontsize=7)
for name, m in dr.items():
    x = np.linspace(0, max(m["doses"]) * 1.1, 100)
    ln, = ax[1].plot(x / max(m["doses"]), m["Emax_pct"] * x / (m["ED50"] + x), label=f"{name.split('_')[0]} Emax fit")
    ax[1].plot(np.array(m["doses"]) / max(m["doses"]), m["effect_vs_placebo_pct"], "o", color=ln.get_color())
ax[1].set_xlabel("dose / highest tested dose"); ax[1].set_ylabel("% weight lost beyond placebo"); ax[1].set_title("Monotherapy dose-response", fontsize=10); ax[1].legend(fontsize=8)
plt.tight_layout(); plt.savefig(os.path.join(OUT, "combination_models.png"), dpi=150)

fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for a, g, t in [(ax[0], grid_add, "Additive"), (ax[1], grid_sc, f"Shared ceiling (Emax {100*emax_all:.0f}%)")]:
    im = a.contourf(cd, sd, g, levels=np.arange(0, 32, 2), cmap="viridis"); a.set_title(t + " prediction", fontsize=10)
    a.set_xlabel("cagrilintide weekly dose (mg)"); a.set_ylabel("semaglutide daily dose (mg)"); plt.colorbar(im, ax=a, label="% weight lost beyond placebo")
plt.tight_layout(); plt.savefig(os.path.join(OUT, "dose_grid.png"), dpi=150)

json.dump({"factorial_arms": fac, "combination_table": table, "model_scores": score, "shared_ceiling_Emax_pct_all_combos": round(100 * emax_all, 2),
           "dose_response": dr, "cagrisema_cross_trial": cagrisema}, open(os.path.join(OUT, "results.json"), "w"), indent=1)
import csv
with open(os.path.join(OUT, "combination_table.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(table[0])); w.writeheader(); w.writerows(table)
print(json.dumps({"table": table, "scores": score, "emax": round(100 * emax_all, 2), "dr": dr, "cagrisema": cagrisema}, indent=1))

