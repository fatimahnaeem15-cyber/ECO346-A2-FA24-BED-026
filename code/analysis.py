"""ECO346 Assignment 2 - FA24-BED-026 (focus: Uruguay). Python 3.
Reads data straight from the course repository (no local copies)."""
import json, os, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import squareform
import scipy.sparse as sp, scipy.sparse.linalg as spl

BASE = "https://raw.githubusercontent.com/rafi-amiruddin/DVTE/main/data/"
wdi = pd.read_csv(BASE + "wdi_multi.csv")
mpd = pd.read_csv(BASE + "mpd2023.csv")

FOCUS = "URY"
GROUP = ["URY", "PSE", "BGR", "GBR", "VNM", "PAK"]          # focus first, Pakistan added
NAMES = {"URY": "Uruguay", "PSE": "West Bank and Gaza", "BGR": "Bulgaria",
         "GBR": "United Kingdom", "VNM": "Viet Nam", "PAK": "Pakistan"}
COL = {"URY": "#d95f02", "PSE": "#1b9e77", "BGR": "#7570b3", "GBR": "#e7298a", "VNM": "#66a61e", "PAK": "#1f78b4"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "svg.fonttype": "none",
                     "axes.spines.top": False, "axes.spines.right": False})
HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "..", "figures") + os.sep
os.makedirs(FIG, exist_ok=True)
R = {}

# ---------------- cross-section ----------------
IND = ["gdppc_ppp", "life_exp", "u5mr", "ter_gross", "internet", "lfp_female", "fertility", "urban"]
w = wdi[(wdi.year >= 2019) & (wdi.year <= 2024)]
cs = pd.DataFrame({i: w.dropna(subset=[i]).sort_values("year").groupby("iso3").tail(1).set_index("iso3")[i]
                   for i in IND}).dropna()
assert len(cs) == 137, len(cs)
R["n_cross"] = len(cs)

# ---------------- Q1 ----------------
def sc(x, lo, hi): return ((x - lo) / (hi - lo)).clip(0, 1)
S = pd.DataFrame(index=cs.index)
S["gdppc_ppp"] = sc(np.log(cs.gdppc_ppp), np.log(100), np.log(75000))
S["life_exp"] = sc(cs.life_exp, 20, 85)
S["u5mr"] = sc(cs.u5mr, 200, 0)            # reversed
S["ter_gross"] = sc(cs.ter_gross, 0, 100)
S["internet"] = sc(cs.internet, 0, 100)
S["lfp_female"] = sc(cs.lfp_female, 0, 100)
five = S.iloc[:, :5]
I = pd.DataFrame({"I1": five.mean(axis=1),
                  "I2": np.exp(np.log(five.where(five > 0)).mean(axis=1)).where((five > 0).all(axis=1), 0.0),
                  "I3": S.mean(axis=1)})
RK = I.rank(ascending=False, method="min").astype(int)
R["ties"] = {k: int(I[k].duplicated().sum()) for k in I}
R["ranks"] = {c: RK.loc[c].to_dict() for c in GROUP}
R["index"] = {c: I.loc[c].round(4).to_dict() for c in GROUP}
R["scores"] = {c: S.loc[c].round(4).to_dict() for c in GROUP}
R["raw"] = {c: cs.loc[c].round(2).to_dict() for c in GROUP}
R["mean_abs_rank_change"] = {"I1_to_I2": float((RK.loc[GROUP, "I2"] - RK.loc[GROUP, "I1"]).abs().mean()),
                             "I1_to_I3": float((RK.loc[GROUP, "I3"] - RK.loc[GROUP, "I1"]).abs().mean())}
R["world_mean_abs_rank_change"] = {"I1_to_I2": float((RK.I2 - RK.I1).abs().mean()),
                                   "I1_to_I3": float((RK.I3 - RK.I1).abs().mean())}
R["index_rank_corr"] = RK.corr(method="spearman").round(3).to_dict()

# Figure 1 slopegraph
def spread(y, gap):
    o = np.argsort(y); y = np.array(y, float); out = y.copy()
    for k in range(1, len(o)):
        if out[o[k]] - out[o[k - 1]] < gap: out[o[k]] = out[o[k - 1]] + gap
    return out
fig, ax = plt.subplots(figsize=(9, 7))
xs = [0, 1, 2]; labs = ["I1\narithmetic, 5", "I2\ngeometric, 5", "I3\narithmetic, 6"]
for c in GROUP:
    r = [RK.loc[c, k] for k in ("I1", "I2", "I3")]
    ax.plot(xs, r, "-o", color=COL[c], lw=3 if c == FOCUS else 1.8, ms=7 if c == FOCUS else 5)
for j, side in ((0, -1), (2, 1)):
    ys = [RK.loc[c, ("I1", "I2", "I3")[j]] for c in GROUP]; adj = spread(ys, 4.5)
    for c, y, a in zip(GROUP, ys, adj):
        ax.text(j + side * 0.06, a, f"{NAMES[c]} ({y})", ha="right" if side < 0 else "left", va="center",
                color=COL[c], fontsize=10, fontweight="bold" if c == FOCUS else "normal")
ax.set_ylim(RK.loc[GROUP].values.max() + 8, 0); ax.set_xlim(-1.15, 3.1)
ax.set_xticks(xs); ax.set_xticklabels(labs); ax.set_ylabel("World rank among 137 countries (1 = highest)")
ax.set_title("Figure 1. World ranks of the six countries under three indices", loc="left", fontweight="bold")
fig.tight_layout(); fig.savefig(FIG + "fig1_slopegraph.svg"); plt.close(fig)

# ---------------- Q2 ----------------
X = cs.copy(); X["gdppc_ppp"] = np.log(X.gdppc_ppp); X = X.rename(columns={"gdppc_ppp": "ln_gdppc_ppp"})
rho = pd.DataFrame(spearmanr(X.values).statistic, index=X.columns, columns=X.columns)
Z = linkage(squareform(1 - rho.values, checks=False), "average"); order = leaves_list(Z)
ro = rho.iloc[order, order]
R["order"] = list(ro.columns)
R["rho"] = rho.round(3).to_dict()
off = (rho.abs().sum() - 1) / 7
R["mean_abs_rho"] = off.round(3).to_dict()
fig, ax = plt.subplots(figsize=(7.5, 6.5))
im = ax.imshow(ro.values, cmap="RdBu_r", vmin=-1, vmax=1)
ax.set_xticks(range(8)); ax.set_xticklabels(ro.columns, rotation=45, ha="right"); ax.set_yticks(range(8)); ax.set_yticklabels(ro.columns)
for i in range(8):
    for j in range(8):
        v = ro.values[i, j]; ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=8, color="white" if abs(v) > .6 else "black")
ax.spines[:].set_visible(False); fig.colorbar(im, label="Spearman rank correlation", shrink=.8)
ax.set_title("Figure 2a. Rank correlations among eight indicators (n = 137)", loc="left", fontweight="bold")
fig.tight_layout(); fig.savefig(FIG + "fig2a_heatmap.svg"); plt.close(fig)

# Figure 2b small multiples
lab = ["GDP pc\n(log)", "Life\nexp.", "U5MR\n(rev.)", "Tertiary\nenrol.", "Internet", "Female\nLFP"]
fig, axs = plt.subplots(2, 3, figsize=(11, 6.5), sharey=True)
med = S.median()
for ax, c in zip(axs.flat, GROUP):
    ax.bar(range(6), S.loc[c], color=COL[c]); ax.plot(range(6), med.values, "k_", ms=18, mew=2)
    ax.set_title(NAMES[c] + (" (focus)" if c == FOCUS else ""), fontsize=10, fontweight="bold", color=COL[c])
    ax.set_xticks(range(6)); ax.set_xticklabels(lab, fontsize=7); ax.set_ylim(0, 1)
    for k, v in enumerate(S.loc[c]): ax.text(k, 0.02, f"{v:.2f}", ha="center", va="bottom", fontsize=7, color="white", fontweight="bold")
axs[0, 0].set_ylabel("Goalpost score (0-1)"); axs[1, 0].set_ylabel("Goalpost score (0-1)")
fig.suptitle("Figure 2b. Profiles on six goalpost scores (black tick = world median of the 137)", x=0.01, ha="left", fontweight="bold")
fig.tight_layout(); fig.savefig(FIG + "fig2b_profiles.svg"); plt.close(fig)

# ---------------- panel ----------------
p = mpd[(mpd.year >= 1950) & (mpd.year <= 2022)].dropna(subset=["gdppc"])
cnt = p.groupby("countrycode").year.nunique()
keep = [c for c in cnt[cnt == 73].index if c not in ("RUS", "SUN", "CSK", "YUG")]
assert len(keep) == 141, len(keep)
P = p[p.countrycode.isin(keep)].pivot(index="year", columns="countrycode", values="gdppc")
R["n_panel"] = len(keep)

# ---------------- Q3 ----------------
BASEYEAR = 1950
y = P[FOCUS]; ly = np.log(y)
def hp(v, lam=100):
    n = len(v); D = sp.diags([1.0, -2.0, 1.0], [0, 1, 2], shape=(n - 2, n), dtype=float).tocsc()
    return spl.spsolve((sp.eye(n) + lam * D.T @ D).tocsc(), v)
trend = pd.Series(hp(ly.values), index=ly.index)
ma = ly.rolling(5, center=True).mean()
growth = 100 * (ly[2022] - ly[1950]) / 72
R["q3"] = {"base_year": BASEYEAR, "growth": round(float(growth), 2), "y1950": float(y[1950]), "y2022": float(y[2022]),
           "ma_2018_2022": ma.loc[2018:2022].round(4).to_dict(), "hp_2018_2022": trend.loc[2018:2022].round(4).to_dict(),
           "lny_2018_2022": ly.loc[2018:2022].round(4).to_dict(),
           "hp_growth_2018_2022": round(float(100 * (trend[2022] - trend[2018]) / 4), 2)}
fig, axs = plt.subplots(2, 2, figsize=(11, 7.5)); c0 = COL[FOCUS]
axs[0, 0].plot(y.index, y, color=c0, lw=2); axs[0, 0].set_title("(a) Level, linear axis"); axs[0, 0].set_ylabel("GDP pc (2011 USD)")
axs[0, 1].plot(y.index, y, color=c0, lw=2); axs[0, 1].set_yscale("log"); axs[0, 1].set_title("(b) Level, log axis")
axs[0, 1].set_yticks([7000, 10000, 14000, 20000]); axs[0, 1].set_yticklabels(["7,000", "10,000", "14,000", "20,000"]); axs[0, 1].minorticks_off()
idx = 100 * y / y[BASEYEAR]
axs[1, 0].plot(idx.index, idx, color=c0, lw=2); axs[1, 0].axhline(100, color="grey", lw=.8, ls=":")
axs[1, 0].set_title(f"(c) Index, {BASEYEAR} = 100")
axs[1, 1].plot(ly.index, ly, color="#bbbbbb", lw=1.2, label="log GDP pc"); axs[1, 1].plot(ma.index, ma, color="#1f78b4", lw=2, label="centered 5-yr MA")
axs[1, 1].plot(trend.index, trend, color="#d95f02", lw=2, ls="--", label="HP trend (λ = 100)")
axs[1, 1].legend(frameon=False, fontsize=8); axs[1, 1].set_title("(d) Log GDP pc, moving average and HP trend")
for a in axs.flat: a.set_xlabel("Year")
fig.suptitle("Figure 3. Uruguay, GDP per capita 1950-2022: four views", x=0.01, ha="left", fontweight="bold")
fig.tight_layout(); fig.savefig(FIG + "fig3_uruguay_four_views.svg"); plt.close(fig)

# ---------------- Q4 ----------------
LP = np.log(P)
fig, ax = plt.subplots(figsize=(10, 6.5))
for c in P.columns:
    if c not in GROUP: ax.plot(P.index, P[c], color="#cccccc", lw=.6)
for c in GROUP: ax.plot(P.index, P[c], color=COL[c], lw=3 if c == FOCUS else 2)
lv = np.log([P.loc[2022, c] for c in GROUP]); adj = np.exp(spread(lv, 0.17))
for c, a in zip(GROUP, adj): ax.text(2023, a, NAMES[c], color=COL[c], va="center", fontsize=9, fontweight="bold" if c == FOCUS else "normal")
ax.set_yscale("log"); ax.set_xlim(1950, 2046); ax.set_xticks(range(1950, 2023, 10)); ax.minorticks_off()
ax.set_yticks([500, 1000, 2000, 5000, 10000, 20000, 50000, 100000]); ax.set_yticklabels(["500", "1,000", "2,000", "5,000", "10,000", "20,000", "50,000", "100,000"])
ax.set_ylabel("GDP per capita (2011 USD, log axis)"); ax.set_title("Figure 4a. 141 countries (grey) and the six highlighted, 1950-2022", loc="left", fontweight="bold")
fig.tight_layout(); fig.savefig(FIG + "fig4a_trajectories.svg"); plt.close(fig)

dbl = {}
for c in GROUP:
    s = P[c]; dbl[c] = int(s[s >= 2 * s[1950]].index[0])
R["doubling"] = dbl
fig, ax = plt.subplots(figsize=(10, 6.5)); endv = {}
for c in GROUP:
    t = np.arange(-10, 26); yrs = dbl[c] + t; m = (yrs >= 1950) & (yrs <= 2022)
    ev = 100 * P[c].reindex(yrs[m]).values / P.loc[dbl[c], c]
    ax.plot(t[m], ev, color=COL[c], lw=3 if c == FOCUS else 2); endv[c] = (t[m][-1], ev[-1])
    ax.plot(t[m][0], ev[0], "o", color=COL[c], ms=4)
R["event_window"] = {c: [int(max(1950, dbl[c] - 10)), int(min(2022, dbl[c] + 25))] for c in GROUP}
ax.axvline(0, color="grey", lw=.8, ls=":"); ax.axhline(100, color="grey", lw=.8, ls=":")
adj = spread([endv[c][1] for c in GROUP], 6)
for c, a in zip(GROUP, adj): ax.text(endv[c][0] + .5, a, f"{NAMES[c]} ({dbl[c]})", color=COL[c], va="center", fontsize=9, fontweight="bold" if c == FOCUS else "normal")
ax.set_xlim(-11, 33); ax.set_xlabel("Years from doubling year (t = 0 is first year GDP pc >= 2 x its 1950 value)")
ax.set_ylabel("GDP per capita index (t = 0 -> 100)"); ax.set_title("Figure 4b. Event time around each country's doubling year", loc="left", fontweight="bold")
fig.tight_layout(); fig.savefig(FIG + "fig4b_event_time.svg"); plt.close(fig)

sd6 = LP[GROUP].std(axis=1, ddof=1); sdw = LP.std(axis=1, ddof=1)
R["sigma"] = {"six_1950": round(float(sd6[1950]), 2), "six_2022": round(float(sd6[2022]), 2),
              "world_1950": round(float(sdw[1950]), 2), "world_2022": round(float(sdw[2022]), 2),
              "six_1950_popsd": round(float(LP[GROUP].std(axis=1, ddof=0)[1950]), 2),
              "six_2022_popsd": round(float(LP[GROUP].std(axis=1, ddof=0)[2022]), 2),
              "six_min": [int(sd6.idxmin()), round(float(sd6.min()), 2)], "six_max": [int(sd6.idxmax()), round(float(sd6.max()), 2)],
              "six_at": {int(k): round(float(sd6[k]), 2) for k in (1950, 1970, 1990, 2010, 2022)},
              "world_at": {int(k): round(float(sdw[k]), 2) for k in (1950, 1970, 1990, 2010, 2022)}}
R["gdp"] = {c: {"1950": round(float(P.loc[1950, c])), "2022": round(float(P.loc[2022, c])),
                "g": round(float(100 * (LP.loc[2022, c] - LP.loc[1950, c]) / 72), 2)} for c in GROUP}
fig, ax = plt.subplots(figsize=(9, 5.5))
ax.plot(sd6.index, sd6, color=COL[FOCUS], lw=2.5); ax.plot(sdw.index, sdw, color="#555555", lw=2.5, ls="--")
ax.text(2022.5, sd6[2022], "Six countries", color=COL[FOCUS], va="center", fontweight="bold"); ax.text(2022.5, sdw[2022], "All 141", color="#555555", va="center", fontweight="bold")
ax.set_xlim(1950, 2038); ax.set_xticks(range(1950, 2023, 10)); ax.set_ylim(0, 1.5); ax.set_ylabel("Std. deviation of log GDP per capita"); ax.set_xlabel("Year")
ax.set_title("Figure 4c. Sigma convergence, 1950-2022", loc="left", fontweight="bold")
fig.tight_layout(); fig.savefig(FIG + "fig4c_sigma.svg"); plt.close(fig)

# ---------------- readable summary ----------------
line = "=" * 74
def head(t): print("\n" + line + "\n" + t + "\n" + line)
head("DATA CHECK")
print(f"Cross-section countries (Q1-Q2): {R['n_cross']}   (required 137)")
print(f"Panel countries (Q3-Q4):         {R['n_panel']}   (required 141)")
print(f"Ties in I1/I2/I3 ranks:          {R['ties']['I1']}/{R['ties']['I2']}/{R['ties']['I3']}")

head("QUESTION 1 - WORLD RANKS (out of 137, 1 = highest)")
print(f"{'Country':<22}{'I1':>6}{'I2':>6}{'I3':>6}   {'I1 value':>9}{'I2 value':>9}{'I3 value':>9}")
for c in GROUP:
    r, v = R["ranks"][c], R["index"][c]
    tag = " <- focus" if c == FOCUS else ""
    print(f"{NAMES[c]:<22}{r['I1']:>6}{r['I2']:>6}{r['I3']:>6}   {v['I1']:>9.3f}{v['I2']:>9.3f}{v['I3']:>9.3f}{tag}")
print(f"\nFOCUS (Uruguay) ranks: I1 = {R['ranks'][FOCUS]['I1']}, I2 = {R['ranks'][FOCUS]['I2']}, I3 = {R['ranks'][FOCUS]['I3']}")
m = R["mean_abs_rank_change"]
print(f"Average rank move of the six countries: I1->I2 = {m['I1_to_I2']:.1f} places, I1->I3 = {m['I1_to_I3']:.1f} places")

head("QUESTION 2 - RANK CORRELATIONS (Spearman)")
print("Order of indicators in the heatmap:", ", ".join(R["order"]))
print("\nAverage absolute correlation of each indicator with the other seven:")
for k, v in sorted(R["mean_abs_rho"].items(), key=lambda kv: kv[1]):
    print(f"  {k:<14}{v:>6.3f}" + ("   <- least correlated" if v == min(R["mean_abs_rho"].values()) else ""))

head("QUESTION 3 - URUGUAY, 1950-2022")
q = R["q3"]
print(f"GDP per capita 1950: {q['y1950']:,.0f}    2022: {q['y2022']:,.0f}")
print(f"Base year chosen:                      {q['base_year']}")
print(f"Average annual growth, 1950-2022:      {q['growth']:.2f} % per year")
print(f"HP-trend growth, 2018-2022:            {q['hp_growth_2018_2022']:.2f} % per year")
print("Centered 5-yr moving average is undefined for 2021 and 2022.")

head("QUESTION 4 - DOUBLING YEARS AND SIGMA CONVERGENCE")
print(f"{'Country':<22}{'Doubling year':>14}{'GDPpc 1950':>13}{'GDPpc 2022':>13}{'Growth %/yr':>13}")
for c in GROUP:
    g = R["gdp"][c]
    tag = " <- focus" if c == FOCUS else ""
    print(f"{NAMES[c]:<22}{R['doubling'][c]:>14}{g['1950']:>13,}{g['2022']:>13,}{g['g']:>13.2f}{tag}")
sg = R["sigma"]
print(f"\nFOCUS (Uruguay) doubling year: {R['doubling'][FOCUS]}")
print("\nStd. deviation of log GDP per capita:")
print(f"  {'':<18}{'1950':>8}{'2022':>8}")
print(f"  {'Six countries':<18}{sg['six_1950']:>8.2f}{sg['six_2022']:>8.2f}   <- report these")
print(f"  {'All 141 countries':<18}{sg['world_1950']:>8.2f}{sg['world_2022']:>8.2f}")
print(f"  (population-SD version for six countries: {sg['six_1950_popsd']:.2f} and {sg['six_2022_popsd']:.2f})")

head("FIGURES SAVED TO: " + os.path.abspath(FIG))
for f in sorted(os.listdir(FIG)):
    if f.endswith(".svg"): print("  " + f)
print()