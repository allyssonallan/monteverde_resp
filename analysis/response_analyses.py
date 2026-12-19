# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "pandas", "scipy", "openpyxl", "matplotlib"]
# ///
"""
Quantitative analyses supporting the response paper to
Surovell et al. (2026), Science 391, 1283-1288 (doi:10.1126/science.adw9217).

  1. Section S7 coevalness test: replication of the published procedure, a forward
     14C-space null model, correct n for leave-one-out tests, and Ward & Wilson tests.
  2. Table S6 luminescence: error-propagation check, dose-rate reconstruction from the
     reported radionuclide activities, water-content sensitivity bounded by
     saturation, and a simulation of bootstrapped MAM-3 standard errors.
  3. Data S1 geochemistry: conservative screen for analyses that cannot be
     glass-dominated, and the behaviour of Zr/Th and Zr/Nb under dilution.

Inputs (see README.md):
    data/raw/         downloaded by scripts/fetch_data.py and checksum-verified
    data/transcribed/ values transcribed from published tables, with sources
Run from the repository root:
    uv run scripts/fetch_data.py
    uv run analysis/response_analyses.py
Outputs: results/results_log.txt and results/fig*.png.
"""

from __future__ import annotations

import io
import sys
from contextlib import redirect_stdout
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
import pandas as pd
from scipy import optimize, special, stats

ROOT = Path(__file__).resolve().parents[1]
DATA_S1 = ROOT / "data" / "raw" / "science.adw9217_data_s1.xlsx"
SHCAL20 = ROOT / "data" / "raw" / "shcal20.14c"
DATES_CSV = ROOT / "data" / "transcribed" / "mv2_radiocarbon_dates.csv"
OSL_CSV = ROOT / "data" / "transcribed" / "osl_table_s6.csv"
OUT = ROOT / "results"

# Figure colours: three categorical series colours plus neutrals
C1, C2, C3 = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#666666", "#e5e5e5"
plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "savefig.dpi": 300,
    "font.family": "DejaVu Sans",
})

RNG = np.random.default_rng(20261212)


# ---------------------------------------------------------------------------
# 1. Section S7 coevalness test
# ---------------------------------------------------------------------------
# The 16 MV-II "cultural" dates identifiable in Table S7 (SU2/creek, cultural material)
# whose span reproduces the published observed range (13,565 - 11,790 = 1,775 14C yr).
# Section S7 used n = 18 from Dillehay et al. (2021); the two further dates are not
# listed in the SM. Because the range of a superset is >= the range of any subset in
# every simulated draw, P-values computed for n = 16 are LOWER bounds on the n = 18
# values under the same null model (provided the two missing dates fall inside the
# observed span, as the published range implies).
_DATES = pd.read_csv(DATES_CSV)
DATES = [(r.lab_id, r.c14_age_bp, r.sd) for r in _DATES[_DATES.in_s7_set == 1].itertuples()]
T0 = 14381.0  # published Long & Rippeteau mean of calibrated means (cal BP)


def load_shcal():
    d = pd.read_csv(SHCAL20, comment="#", names=["cal", "c14", "sd", "d14c", "dsd"]).sort_values("cal")
    return d["cal"].to_numpy(), d["c14"].to_numpy(), d["sd"].to_numpy()


def ward_wilson(a, s):
    w = 1 / s**2
    m = np.sum(a * w) / np.sum(w)
    t = np.sum((a - m) ** 2 / s**2)
    return m, 1 / np.sqrt(np.sum(w)), t, len(a) - 1, stats.chi2.sf(t, len(a) - 1)


def coevalness(n_iter=400_000):
    print("=" * 78)
    print("1. SECTION S7 COEVALNESS TEST")
    print("=" * 78)
    cal, c14, csd = load_shcal()
    names = np.array([d[0] for d in DATES])
    a = np.array([d[1] for d in DATES], float)
    s = np.array([d[2] for d in DATES], float)
    mu0 = np.interp(T0, cal, c14)
    sc0 = np.interp(T0, cal, csd)
    print(f"SHCal20 at {T0:.0f} cal BP: {mu0:.0f} +/- {sc0:.0f} 14C BP")

    # local slope of the curve around T0 (14C yr per cal yr), +/- 300 yr window
    sl = (np.interp(T0 + 300, cal, c14) - np.interp(T0 - 300, cal, c14)) / 600
    print(f"Mean SHCal20 slope over {T0-300:.0f}-{T0+300:.0f} cal BP: {sl:.2f} 14C yr / cal yr")

    def sim_published(sds):
        x = RNG.normal(T0, sds[None, :], size=(n_iter, len(sds)))
        y = np.interp(x, cal, c14)  # Bchron::unCalibrate returns the curve mean (deterministic)
        return y.max(1) - y.min(1)

    def sim_forward(sds):
        y = RNG.normal(mu0, np.sqrt(sds**2 + sc0**2)[None, :], size=(n_iter, len(sds)))
        return y.max(1) - y.min(1)

    obs = a.max() - a.min()
    r_pub, r_fwd = sim_published(s), sim_forward(s)
    p_pub, p_fwd = (r_pub >= obs).mean(), (r_fwd >= obs).mean()
    print(f"\nObserved range, n=16: {obs:.0f} 14C yr")
    print(f"  Published procedure : mean null range {r_pub.mean():.0f}, 95th pct {np.percentile(r_pub,95):.0f}, P = {p_pub:.6f}")
    print(f"  Forward 14C null    : mean null range {r_fwd.mean():.0f}, 95th pct {np.percentile(r_fwd,95):.0f}, P = {p_fwd:.5f}")
    print(f"  Ratio of P-values (forward / published): {p_fwd / max(p_pub, 1/n_iter):.0f}x")

    # Leave-one-out with the correct n-1 null
    print("\nLeave-one-out (forward null simulated with n = 15 and the remaining SDs):")
    loo = []
    for i in range(len(a)):
        keep = np.arange(len(a)) != i
        o = a[keep].max() - a[keep].min()
        r = sim_forward(s[keep])
        loo.append((names[i], o, (r >= o).mean()))
    loo_df = pd.DataFrame(loo, columns=["dropped", "obs_range", "P_forward"])
    print(loo_df.sort_values("P_forward").to_string(index=False, float_format=lambda v: f"{v:.4f}"))
    i_tx = int(np.where(names == "TX-3208")[0][0])
    keep = np.arange(len(a)) != i_tx
    r15_fwd, r15_pub = sim_forward(s[keep]), sim_published(s[keep])
    obs15 = a[keep].max() - a[keep].min()
    print(f"\nWithout TX-3208: observed {obs15:.0f} yr; P_forward = {(r15_fwd>=obs15).mean():.4f}; "
          f"P_published-procedure = {(r15_pub>=obs15).mean():.4f}")
    print(f"TX-3208 share of the published range: {(obs-obs15)/obs*100:.0f}% ({obs-obs15:.0f} of {obs:.0f} yr)")

    print("\nWard & Wilson (1978) chi-square tests in 14C space (curve error ignored):")
    subsets = {
        "All 16": np.ones(len(a), bool),
        "All except TX-3208": keep,
        "AMS only (sd <= 60)": s <= 60,
        "Marine algae (Beta-238355, Beta-239650, D-AMS 044324)": "algae",
        "Gomphothere bone (UCIAMS-10738, UCR-4015, UCR-4014)": "bone",
    }
    ww = {}
    for lab, m in subsets.items():
        if isinstance(m, str):  # material subsets are defined in the dates table
            sub = _DATES[_DATES.subset == m]
            aa, ss = sub.c14_age_bp.to_numpy(float), sub.sd.to_numpy(float)
        else:
            aa, ss = a[m], s[m]
        mean, se, t, df, p = ward_wilson(aa, ss)
        ww[lab] = p
        print(f"  {lab:58s} n={len(aa):2d}  mean={mean:6.0f}+/-{se:3.0f}  T={t:6.2f} df={df:2d}  P={p:.2e}")
    print("  Note: D-AMS 044324 (12,251 +/- 44; charred Porphyra) is from Dillehay et al. 2026, PaleoAmerica; it is not in Table S7.")
    return dict(r_pub=r_pub, r_fwd=r_fwd, obs=obs, obs15=obs15, r15_fwd=r15_fwd, p_pub=p_pub, p_fwd=p_fwd)


def fig_coevalness(res):
    fig, ax = plt.subplots(figsize=(6.3, 3.4))
    bins = np.arange(0, 2200, 20)
    for r, col, lab in [(res["r_pub"], C2, "Published procedure (calendar-space scatter)"),
                        (res["r_fwd"], C1, "Forward model (14C-space scatter)")]:
        h, e = np.histogram(r, bins=bins, density=True)
        ax.plot(0.5 * (e[1:] + e[:-1]), h, color=col, lw=2, label=lab)
    for x, lab in [(res["obs"], f"Observed, all 16 dates ({res['obs']:.0f} yr)"),
                   (res["obs15"], f"Observed without TX-3208 ({res['obs15']:.0f} yr)")]:
        ax.axvline(x, color=INK2, lw=1, ls="--")
        ax.text(x + 18, 0.00008, lab, color=INK, fontsize=7.5, va="bottom", rotation=90)
    ax.set_xlabel("Simulated range of 16 radiocarbon ages under a single-event null (14C yr)")
    ax.set_ylabel("Density")
    ax.legend(frameon=False, fontsize=7.5, loc="upper right")
    ax.set_xlim(0, 2100)
    fig.tight_layout()
    fig.savefig(OUT / "fig1_coevalness_null.png")
    plt.close(fig)


# ---------------------------------------------------------------------------
# 2. Luminescence (Table S6)
# ---------------------------------------------------------------------------
# Surovell et al. (2026) SM Table S6, with the Table S4 depth for comparison.
# Columns: radionuclide activities (Bq/kg), n grains or aliquots, CAM overdispersion (%),
# MAM-3 De (Gy), total dose rate DR (Gy/ka), faded age Af and fading-corrected age Ac (ka).
OSL = pd.read_csv(OSL_CSV)

# Adamiec & Aitken (1998) dose-rate conversion factors (Gy/ka per ppm or per % K)
CF = {"U": (0.146, 0.113), "Th": (0.0286, 0.0514), "K": (0.782, 0.243)}  # (beta, gamma)
BQ_PER = {"U": 12.35, "Th": 4.06, "K": 309.0}  # Bq/kg per ppm U, per ppm Th, per % K
BETA_ATT = {"U": 0.83, "Th": 0.79, "K": 0.88}  # approx. Mejdahl (1979) for ~250 um grains


def external_dry(row):
    beta = gamma = 0.0
    for el, col in [("U", "U_bq"), ("Th", "Th_bq"), ("K", "K_bq")]:
        c = row[col] / BQ_PER[el]
        beta += CF[el][0] * c * BETA_ATT[el]
        gamma += CF[el][1] * c
    return beta, gamma


def ext_wet(beta, gamma, w):
    return beta / (1 + 1.25 * w) + gamma / (1 + 1.14 * w)


def luminescence():
    print("\n" + "=" * 78)
    print("2. LUMINESCENCE (Tables 2, S4, S6)")
    print("=" * 78)
    d = OSL.copy()
    d["De_rel"] = 100 * d.De_e / d.De
    d["DR_rel"] = 100 * d.DR_e / d.DR
    d["min_age_rel"] = np.hypot(d.De_rel, d.DR_rel)
    d["Af_rel"] = 100 * d.Af_e / d.Af
    d["Ac_rel"] = 100 * d.Ac_e / d.Ac
    d["Af_check"] = d.De / d.DR
    print("Error-propagation check (relative errors, %):")
    print(d[["lab", "depth_S6", "depth_S4", "n", "OD", "De_rel", "DR_rel", "min_age_rel", "Af_rel", "Ac_rel", "Af", "Af_check"]]
          .round(2).to_string(index=False))
    r = d.set_index("lab").loc["VLL-0676-L"]
    print(f"\nVLL-0676-L: quadrature minimum on faded age = {r.min_age_rel:.1f}% "
          f"-> {r.Af:.1f} +/- {r.Af*r.min_age_rel/100:.1f} ka (reported +/- {r.Af_e}); "
          f"scaled to corrected age {r.Ac:.1f} +/- {r.Ac*r.min_age_rel/100:.1f} ka (reported +/- {r.Ac_e}).")
    alt = np.hypot(r.De_rel, 100 * 0.13 / 2.15)
    print(f"  With DR error 0.13 instead of 0.33 the minimum would be {alt:.1f}% (reported {r.Af_rel:.1f}%/{r.Ac_rel:.1f}%) "
          "-> consistent with a transcription error.")

    # Dose-rate reconstruction and water sensitivity
    print("\nDose-rate reconstruction (A&A 1998 factors, approximate Mejdahl beta attenuation, W = 20%):")
    rows = []
    for _, row in d.iterrows():
        b, g = external_dry(row)
        ext20 = ext_wet(b, g, 0.20)
        resid = row.DR - ext20  # internal (12.5% K) + cosmic + alpha, implied by reported total
        rows.append((row.lab, b, g, ext20, resid))
    rec = pd.DataFrame(rows, columns=["lab", "beta_dry", "gamma_dry", "ext_W20", "implied_int+cos"])
    print(rec.round(3).to_string(index=False))
    print("  Implied internal+cosmic should be roughly constant (~0.6-1.0 Gy/ka) if the reconstruction is sound.")

    print("\nWater-content sensitivity of VLL-0675-L (fading-corrected age scaled by dose-rate ratio):")
    row = d.set_index("lab").loc["VLL-0675-L"]
    rr = rec.set_index("lab").loc["VLL-0675-L"]
    out = {}
    for w in [0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40]:
        dr = rr["implied_int+cos"] + ext_wet(rr.beta_dry, rr.gamma_dry, w)
        age = row.Ac * row.DR / dr
        out[w] = age
        print(f"  W = {w*100:4.0f}%  DR = {dr:.2f} Gy/ka  age = {age:.2f} ka  ({100*(age/row.Ac-1):+.1f}%)")
    for phi in (0.30, 0.35, 0.40, 0.45):
        print(f"  Saturation water content for porosity {phi:.2f}, grain density 2.65: W_sat = {phi/((1-phi)*2.65)*100:.0f}% (dry-weight basis)")
    return d


# --- MAM-3 (Galbraith et al. 1999) and CAM ---------------------------------
def cam(de, se):
    z, s = np.log(de), se / de
    sig = 0.2
    for _ in range(500):
        w = 1 / (sig**2 + s**2)
        mu = np.sum(w * z) / np.sum(w)
        sig_new = np.sqrt(max(np.sum(w**2 * (z - mu) ** 2) / np.sum(w), 1e-12))
        if abs(sig_new - sig) < 1e-9:
            break
        sig = sig_new
    return np.exp(mu), sig


def mam3_nll(theta, z, s2):
    lg, ls, lp = theta  # gamma (log De), log sigma, logit p
    sig = np.exp(ls)
    p = special.expit(lp)
    si = np.sqrt(s2)
    # component 1: well-bleached grains centred on gamma
    f1 = np.exp(-0.5 * ((z - lg) / si) ** 2) / (si * 2.5066282746)
    # component 2: half-normal (mu = gamma) dose excess convolved with measurement error
    tot = np.sqrt(sig**2 + s2)
    mu_i = (lg / sig**2 + z / s2) / (1 / sig**2 + 1 / s2)
    sd_i = 1 / np.sqrt(1 / sig**2 + 1 / s2)
    f2 = np.exp(-0.5 * ((z - lg) / tot) ** 2) / (tot * 2.5066282746) * special.ndtr((mu_i - lg) / sd_i) * 2.0
    L = p * f1 + (1 - p) * f2
    return -np.sum(np.log(np.maximum(L, 1e-300)))


def mam3(de, se, sigmab):
    z = np.log(de)
    s2 = (se / de) ** 2 + sigmab**2
    best = None
    for g0 in np.quantile(z, [0.1, 0.25]):
        for lp0 in (0.0,):
            r = optimize.minimize(mam3_nll, [g0, np.log(max(z.std(), 0.2)), lp0], args=(z, s2),
                                  method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-5, "maxiter": 1500})
            if best is None or r.fun < best.fun:
                best = r
    return np.exp(best.x[0])


def simulate_dataset(n, d0, fb, tau, rng):
    rel_err = rng.uniform(0.06, 0.20, n)
    bleached = rng.random(n) < fb
    true = d0 * np.exp(rng.normal(0, 0.30, n))  # intrinsic scatter sigma_b = 0.30
    true[~bleached] *= np.exp(np.abs(rng.normal(0, tau, (~bleached).sum())))
    obs = true * np.exp(rng.normal(0, rel_err))
    return obs, obs * rel_err


def mam_simulation(n_sets=40, n_boot=100):
    print("\nMAM-3 standard-error simulation for VLL-0675-L summary statistics")
    print("(n = 89; target arithmetic mean 35.7 Gy, SD 46.2 Gy, CAM OD 88%, MAM-3 ~14.3 Gy)")
    rng = np.random.default_rng(7)
    # calibrate the generating mixture to the published summary statistics
    best = None
    for fb in (0.25, 0.35, 0.45, 0.55):
        for tau in (0.9, 1.1, 1.3, 1.5):
            stats_ = []
            for _ in range(40):
                de, se = simulate_dataset(89, 14.3, fb, tau, rng)
                c, od = cam(de, se)
                stats_.append((de.mean(), de.std(ddof=1), od))
            m, sd, od = np.mean(stats_, 0)
            score = ((m - 35.7) / 35.7) ** 2 + ((sd - 46.2) / 46.2) ** 2 + ((od - 0.88) / 0.88) ** 2
            if best is None or score < best[0]:
                best = (score, fb, tau, m, sd, od)
    _, fb, tau, m, sd, od = best
    print(f"  Calibrated mixture: bleached fraction {fb:.2f}, tail scale {tau:.2f} "
          f"-> mean {m:.1f} Gy, SD {sd:.1f} Gy, CAM OD {od*100:.0f}% (averaged over 40 draws)")
    fixed, boot = [], []
    for k in range(n_sets):
        de, se = simulate_dataset(89, 14.3, fb, tau, rng)
        est_fixed, est_boot = [], []
        for _ in range(n_boot):
            idx = rng.integers(0, 89, 89)
            est_fixed.append(mam3(de[idx], se[idx], 0.30))
            est_boot.append(mam3(de[idx], se[idx], max(rng.normal(0.30, 0.10), 0.02)))
        fixed.append(np.std(est_fixed, ddof=1) / np.median(est_fixed) * 100)
        boot.append(np.std(est_boot, ddof=1) / np.median(est_boot) * 100)
    fixed, boot = np.array(fixed), np.array(boot)
    q = lambda x: np.percentile(x, [5, 50, 95])
    print(f"  Relative SE, sigma_b fixed at 0.30         : median {np.median(fixed):.1f}%  (5-95%: {q(fixed)[0]:.1f}-{q(fixed)[2]:.1f}%)")
    print(f"  Relative SE, sigma_b ~ N(0.30, 0.10) [boot]: median {np.median(boot):.1f}%  (5-95%: {q(boot)[0]:.1f}-{q(boot)[2]:.1f}%)")
    print(f"  Fraction of simulated datasets with SE <= 3.0%: fixed {np.mean(fixed<=3.0):.2f}, bootstrapped {np.mean(boot<=3.0):.2f}")
    print("  CAVEAT: the raw single-grain data are not published; these values depend on the assumed"
          " shape of the dose distribution and should be read as indicative only.")
    return fixed, boot


def fig_osl(d, fixed, boot):
    fig, ax = plt.subplots(figsize=(6.3, 3.4))
    ax.scatter(d.OD, d.De_rel, s=48, color=C1, edgecolor="white", linewidth=1.5, zorder=3,
               label="Reported MAM-3 SE (Table S6)")
    offs = {"VLL-0671-L": (-78, 10), "VLL-0674-L": (-62, -14), "VLL-0672-L": (6, -12),
            "VLL-0673-L": (6, 4), "VLL-0675-L": (-40, -14), "VLL-0676-L": (6, 4)}
    for _, r in d.iterrows():
        ax.annotate(f"{r.lab} (n={r.n})", (r.OD, r.De_rel), xytext=offs[r.lab], textcoords="offset points",
                    fontsize=7, color=INK)
    x = 88 + 2.5
    for arr, col, lab, dx in [(fixed, C3, "Simulated, σb fixed", 0), (boot, C2, "Simulated, σb bootstrapped", 3)]:
        lo, md, hi = np.percentile(arr, [5, 50, 95])
        ax.errorbar(x + dx, md, yerr=[[md - lo], [hi - md]], fmt="o", color=col, ms=6, capsize=3, lw=2, label=lab + " (SIMULATED, 5-95%)")
    ax.set_xlabel("CAM overdispersion (%)")
    ax.set_ylabel("Relative standard error of De (%)")
    ax.set_xlim(25, 100)
    ax.set_ylim(0, max(25, np.percentile(boot, 97) + 2))
    ax.legend(frameon=False, fontsize=7, loc="upper left")
    fig.tight_layout()
    fig.savefig(OUT / "fig3_osl_mam3_se.png")
    plt.close(fig)


# ---------------------------------------------------------------------------
# 3. Data S1 geochemistry
# ---------------------------------------------------------------------------
def load_data_s1():
    wb = openpyxl.load_workbook(DATA_S1, data_only=True)
    ws = wb["Sheet1"]
    block, cols = "META", []
    for c in range(1, ws.max_column + 1):
        v1, v2 = ws.cell(1, c).value, ws.cell(2, c).value
        if v1 is not None:
            block = str(v1).strip()
        if v2 is not None:
            cols.append((c, block, str(v2).strip()))
    n_mgg = sum(1 for c, b, _ in cols if b in ("Concentrations in µg/g", "Limit of Detection in µg/g") and ws.cell(3, c).value == "mg/g")
    keep = [(c, h) for c, b, h in cols if b in ("META", "Concentrations in µg/g", "Normalized REE") or 213 <= c <= 221]
    rows = []
    for r in range(4, 124):
        rec = {"row": r}
        for c, h in keep:
            rec[h if h not in rec else f"{h}_{c}"] = ws.cell(r, c).value
        rows.append(rec)
    df = pd.DataFrame(rows)
    fac = {"SiO2": ("29Si", 60.0843 / 28.0855), "TiO2": ("47Ti", 79.866 / 47.867), "Al2O3": ("27Al", 101.9613 / (2 * 26.981538)),
           "FeOt": ("57Fe", 71.844 / 55.845), "MgO": ("24Mg", 40.3044 / 24.305), "CaO": ("43Ca", 56.0774 / 40.078),
           "Na2O": ("23Na", 61.9789 / (2 * 22.98977)), "K2O": ("39K", 94.196 / (2 * 39.0983))}
    for ox, (el, f) in fac.items():
        df[ox] = pd.to_numeric(df[el], errors="coerce") * f / 1e4
    for c in ["90Zr", "93Nb", "232Th", "Time (s)"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df["Zr_Th"] = df["90Zr"] / df["232Th"]
    df["Zr_Nb"] = df["90Zr"] / df["93Nb"]
    df["alk"] = df.Na2O + df.K2O
    flagged = ["mix w/ feldspar", "mg-fe-mn phase throughout", "some mineral phases present as well"]
    df["author_excluded"] = df["Comment"].fillna("").astype(str).str.strip().str.lower().isin(flagged)
    return df, n_mgg


def geochem():
    print("\n" + "=" * 78)
    print("3. DATA S1 GEOCHEMISTRY")
    print("=" * 78)
    df, n_mgg = load_data_s1()
    ret = df[~df.author_excluded].copy()
    print(f"Analyses: {len(df)}; flagged by authors' comments: {df.author_excluded.sum()}; retained: {len(ret)}")
    print(f"Columns under 'µg/g' block headers whose unit row reads 'mg/g': {n_mgg}")
    print(f"Spots with integration time < 10 s: {(df['Time (s)'] < 10).sum()} of {len(df)}")
    # Conservative screen: compositions that no volcanic glass (basaltic andesite to rhyolite) can have
    cons = (ret.SiO2 > 80) | (ret.SiO2 < 45) | (ret.FeOt > 15) | (ret.Al2O3 > 22) | (ret.alk < 1.0)
    ret["non_glass"] = cons
    print(f"\nRetained analyses failing a conservative glass screen "
          f"(SiO2 >80 or <45, FeOt >15, Al2O3 >22, or Na2O+K2O <1 wt%): {cons.sum()} of {len(ret)}")
    show = ret[cons][["row", "Sample", "Section", "SiO2", "Al2O3", "FeOt", "MgO", "CaO", "alk", "90Zr", "Zr_Th", "Zr_Nb"]]
    print(show.round(2).to_string(index=False))
    lo_t, hi_t = 47.1 - 6.5, 47.1 + 6.5
    lo_n, hi_n = 22.8 - 4.5, 22.8 + 4.5
    inwin = lambda x: ((x.Zr_Th.between(lo_t, hi_t)) & (x.Zr_Nb.between(lo_n, hi_n)))
    print(f"\nWithin Pearce et al. (2019) 1-sigma windows (Zr/Th {lo_t:.1f}-{hi_t:.1f}, Zr/Nb {lo_n:.1f}-{hi_n:.1f}):")
    print(f"  glass-compatible retained analyses: {inwin(ret[~cons]).sum()} of {(~cons).sum()}")
    print(f"  non-glass retained analyses       : {inwin(ret[cons]).sum()} of {cons.sum()}")
    r_th = stats.pearsonr(ret["90Zr"], ret["232Th"])
    r_nb = stats.pearsonr(ret["90Zr"], ret["93Nb"])
    print(f"Zr-Th r = {r_th[0]:.3f}; Zr-Nb r = {r_nb[0]:.3f} (retained analyses; collinear arrays through the origin"
          " are the expected signature of variable dilution of one HFSE-bearing component)")
    print(f"Zr range in retained analyses: {ret['90Zr'].min():.0f}-{ret['90Zr'].max():.0f} µg/g")
    print("\nSection means of Zr/Th and Zr/Nb (retained, all analyses) for comparison with SM Section S3:")
    print(ret.groupby("Section")[["Zr_Th", "Zr_Nb"]].mean().round(1).to_string())
    return ret, (lo_t, hi_t)


def fig_geochem(ret, win):
    fig, axes = plt.subplots(1, 2, figsize=(6.6, 3.2))
    ng = ret.non_glass
    ax = axes[0]
    ax.axhspan(*win, color=GRID, zorder=0, lw=0)
    ax.text(23, win[0] + 0.8, "Lepué, Pearce et al. (2019)\nmean ± 1σ", fontsize=6.5, color=INK2, va="bottom")
    ax.scatter(ret.SiO2[~ng], ret.Zr_Th[~ng], s=18, color=C1, edgecolor="white", lw=0.6, label="Glass-compatible")
    ax.scatter(ret.SiO2[ng], ret.Zr_Th[ng], s=30, color=C2, edgecolor="white", lw=0.8, marker="D", label="Fails glass screen")
    ax.set_xlabel("SiO$_2$ (wt%, recalculated from Data S1)")
    ax.set_ylabel("Zr/Th")
    ax.set_ylim(20, 105)
    ax.legend(frameon=False, fontsize=6.5, loc="upper left", bbox_to_anchor=(0, 0.92))
    ax = axes[1]
    ax.scatter(ret["232Th"][~ng], ret["90Zr"][~ng], s=18, color=C1, edgecolor="white", lw=0.6)
    ax.scatter(ret["232Th"][ng], ret["90Zr"][ng], s=30, color=C2, edgecolor="white", lw=0.8, marker="D")
    xx = np.linspace(0, ret["232Th"].max() * 1.05, 10)
    ax.plot(xx, 47.1 * xx, color=INK2, lw=1, ls="--")
    ax.text(0.5, 690, "Dashed line: Zr/Th = 47.1", fontsize=6.5, color=INK2)
    ax.set_xlabel("Th (µg/g)")
    ax.set_ylabel("Zr (µg/g)")
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)
    for a, l in zip(axes, "AB"):
        a.text(-0.2, 1.02, l, transform=a.transAxes, fontweight="bold", fontsize=10, color=INK)
    fig.tight_layout()
    fig.savefig(OUT / "fig2_tephra_screen.png")
    plt.close(fig)


def main():
    for f in (DATA_S1, SHCAL20):
        if not f.exists():
            sys.exit(f"Missing input {f.relative_to(ROOT)}. Run: uv run scripts/fetch_data.py")
    OUT.mkdir(exist_ok=True)
    buf = io.StringIO()

    class Tee:
        def write(self, s):
            sys.__stdout__.write(s)
            buf.write(s)

        def flush(self):
            sys.__stdout__.flush()

    with redirect_stdout(Tee()):
        res = coevalness()
        fig_coevalness(res)
        d = luminescence()
        fixed, boot = mam_simulation()
        fig_osl(d, fixed, boot)
        ret, win = geochem()
        fig_geochem(ret, win)
    (OUT / "results_log.txt").write_text(buf.getvalue())


if __name__ == "__main__":
    main()
