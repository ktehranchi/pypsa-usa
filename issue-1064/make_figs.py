"""Figures for PyPSA/pypsa-usa issue 1064: shipped ReEDS transmission expansion costs against ReEDS 2026.11.22.

Usage: python make_figs.py <ReEDS checkout> <pypsa-usa checkout> <out dir>
"""
import sys
from pathlib import Path

import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.lines import Line2D
from shapely.geometry import LineString

REEDS, PUSA, OUT = (Path(p) for p in sys.argv[1:4])
T = PUSA / "workflow/repo_data/ReEDS_Constraints/transmission"
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
BLUE, ORANGE = "#257de0", "#f47230"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "text.color": INK, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.edgecolor": AXIS, "axes.titlesize": 10,
                     "axes.titleweight": "bold", "axes.titlelocation": "left", "figure.dpi": 150, "savefig.dpi": 170})
num = lambda s: s.str[1:].astype(int)


def order(df):
    sw = num(df.r) > num(df.rr)
    df.loc[sw, ["r", "rr"]] = df.loc[sw, ["rr", "r"]].values
    return df


# ---- ReEDS 2026.11.22, as reeds/input_processing/transmission.py get_interface_params does ----
zh = pd.read_csv(REEDS / "inputs/zones/z134/zonehash.csv").set_index("md5")
cd = pd.read_csv(REEDS / "inputs/transmission/transmission_cost_distance.csv")
cd = cd[(cd.polarity == "ac") & cd.start.isin(zh.index) & cd.end.isin(zh.index)].copy()
for a, b in [("start", "r"), ("end", "rr")]:
    cd[b] = cd[a].map(zh.r)
    cd[b + "_lat"], cd[b + "_lon"] = cd[a].map(zh.node_lat), cd[a].map(zh.node_lon)
geom = [LineString([(a, b), (c, d)]) for a, b, c, d in zip(cd.r_lon, cd.r_lat, cd.rr_lon, cd.rr_lat)]
cd = gpd.GeoDataFrame(cd, geometry=geom, crs="EPSG:4326").to_crs("EPSG:5070")
cd["straight_miles"] = cd.length / 1609.344
cd["squiggliness"] = cd.length_miles / cd.straight_miles
mult = (1.3 / cd.squiggliness).clip(lower=1)
cd["cost_MUSD"] *= mult
cd["length_miles"] *= mult
cd = order(cd).sort_values("length_miles").drop_duplicates(["r", "rr"], keep="last")
for cond in ["acsr", "acss"]:
    c = pd.read_csv(REEDS / f"inputs/transmission/conductor_ac_{cond}.csv").set_index("voltage_kv")
    mw = c.index.to_series() * c.amp * np.sqrt(3) / 1e3 * 0.95
    cd[f"MW_{cond}"] = cd.voltage.map(mw)
    cd[f"new_{cond}"] = cd.cost_MUSD * 1e6 / cd[f"MW_{cond}"]  # 2024 USD/MW

# ---- shipped tables, as cluster_network.py reads them ----
old = order(pd.read_csv(T / "transmission_distance_cost_500kVac_ba.csv")).drop_duplicates(["r", "rr"])
old["old"] = old.USD2004perMW * 314.54 / 188.9  # 2023 USD/MW
itl = order(pd.read_csv(T / "transmission_capacity_init_AC_ba_NARIS2024.csv"))
m = cd.merge(old[["r", "rr", "length_miles", "old"]], on=["r", "rr"], suffixes=("", "_old"))
m = m.merge(itl[["r", "rr", "MW_f0", "MW_r0"]], on=["r", "rr"])
m["itl_mw"] = (m.MW_f0 + m.MW_r0) / 2
m["ratio"] = m.new_acsr / m.old
m["ratio_acss"] = m.new_acss / m.old
m["old_permile"] = m.old / m.length_miles_old
m["new_permile"] = m.new_acsr / m.length_miles
hier = pd.read_csv(REEDS / "inputs/zones/z134/hierarchy.csv").set_index("r")
m["reg_r"], m["reg_rr"] = m.r.map(hier.transreg), m.rr.map(hier.transreg)
m["region"] = np.where(m.reg_r == m.reg_rr, m.reg_r, "between regions")
cols = ["r", "rr", "region", "reg_r", "reg_rr", "voltage", "itl_mw", "length_miles_old", "length_miles", "old",
        "new_acsr", "new_acss", "ratio", "ratio_acss", "old_permile", "new_permile"]
m[cols].round(3).to_csv(OUT / "interfaces_z134.csv", index=False)
print(len(m), "interfaces;", m.region.value_counts().to_dict())
print(m[["old_permile", "new_permile", "ratio"]].describe(percentiles=[.1, .25, .5, .75, .9]).round(2))

# ---- by region ----
wavg = lambda g, c: np.average(g[c], weights=g.itl_mw)
reg = m.groupby("region").apply(lambda g: pd.Series({
    "interfaces": len(g), "itl_gw": g.itl_mw.sum() / 1e3, "old_usd_per_kw": wavg(g, "old") / 1e3,
    "new_acsr_usd_per_kw": wavg(g, "new_acsr") / 1e3, "new_acss_usd_per_kw": wavg(g, "new_acss") / 1e3,
    "median_ratio_acsr": g.ratio.median(), "median_ratio_acss": g.ratio_acss.median(),
    "share_345kv_or_less": (g.voltage <= 345).mean(), "median_voltage": g.voltage.median()}), include_groups=False)
reg["change_acsr"] = reg.new_acsr_usd_per_kw / reg.old_usd_per_kw - 1
reg = reg.sort_values("change_acsr")
reg.round(3).to_csv(OUT / "by_region.csv")
print(reg.round(2).to_string())

# ---- geometry ----
zones = gpd.read_file(PUSA / "workflow/repo_data/geospatial/Reeds_Shapes/rb_and_ba_areas.shp").to_crs("EPSG:5070")
zones["transreg"] = zones.rb.map(hier.transreg)
regions = zones.dissolve("transreg")
mg = gpd.GeoDataFrame(m, geometry="geometry", crs="EPSG:5070")


def basemap(ax, labels=False):
    zones.plot(ax=ax, color="#f4f4f4", edgecolor="#ffffff", linewidth=0.4)
    regions.boundary.plot(ax=ax, color="#9a9a9a", linewidth=0.9)
    if labels:
        for name, row in regions.iterrows():
            p = row.geometry.representative_point()
            ax.annotate(name, (p.x, p.y), ha="center", va="center", fontsize=7, color=INK2,
                        bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.75))
    ax.set_axis_off()


def classed(ax, col, edges, colors, labels, title, widths=None, legend_title=""):
    basemap(ax)
    k = np.digitize(mg[col], edges)
    for i, colr in enumerate(colors):
        sel = mg[k == i]
        if len(sel):
            sel.plot(ax=ax, color=colr, linewidth=(widths[i] if widths else 2.2), capstyle="round", zorder=3 + i * 0.01)
    h = [Line2D([0], [0], color=c, lw=(widths[i] if widths else 2.6), label=f"{l}  ({(k == i).sum()})")
         for i, (c, l) in enumerate(zip(colors, labels))]
    ax.legend(handles=h, title=legend_title, loc="lower left", frameon=False, fontsize=7.5, title_fontsize=7.5,
              handlelength=1.6, borderaxespad=0.2, alignment="left")
    ax.set_title(title)


# Fig 1: voltage and cost ratio
fig, axes = plt.subplots(1, 2, figsize=(13, 4.9))
vcols = ["#84b9f3", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
classed(axes[0], "voltage", [150, 200, 300, 400, 600], vcols, ["138 kV", "161 kV", "230 kV", "345 kV", "500 kV", "765 kV"],
        "Voltage ReEDS now assumes for new AC capacity on each interface", widths=[1.1, 1.4, 1.8, 2.3, 2.9, 3.6],
        legend_title="highest existing voltage (interfaces)")
dcols = ["#0f4a96", "#257de0", "#84b9f3", "#bdbdbd", "#f4a3a3", "#ec4647", "#a81e22"]
classed(axes[1], "ratio", [0.25, 0.5, 0.8, 1.25, 2, 4], dcols,
        ["under 0.25", "0.25 to 0.5", "0.5 to 0.8", "0.8 to 1.25 (about equal)", "1.25 to 2", "2 to 4", "over 4"],
        "Expansion cost per MW: ReEDS 2026.11.22 divided by the shipped table",
        legend_title="new / shipped (interfaces)")
for name, row in regions.iterrows():
    p = row.geometry.representative_point()
    axes[0].annotate(name, (p.x, p.y), ha="center", va="center", fontsize=6.5, color=INK2, zorder=10,
                     bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.7))
fig.text(0.01, 0.01, "291 interfaces between the 134 ReEDS zones, drawn between the zone nodes; grey outlines are the ReEDS planning regions (transreg). "
         "New cost: ACSR conductor (ReEDS default), 2024 USD. Shipped cost: 500 kV on every interface, 2023 USD.", fontsize=7.5, color=INK2)
fig.tight_layout(rect=(0, 0.035, 1, 1))
fig.savefig(OUT / "fig1_map_voltage_and_ratio.png", facecolor="white")
plt.close(fig)

# Fig 2: USD per MW-mile, shipped and new, one scale
edges = [1500, 2500, 3500, 5000, 7500]
scols = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#1b64be", "#0e3d7e"]
slabels = ["under 1,500", "1,500 to 2,500", "2,500 to 3,500", "3,500 to 5,000", "5,000 to 7,500", "over 7,500"]
fig, axes = plt.subplots(1, 2, figsize=(13, 4.9))
classed(axes[0], "old_permile", edges, scols, slabels, "Shipped table: cost per MW-mile (500 kV everywhere)", legend_title="USD per MW-mile (interfaces)")
classed(axes[1], "new_permile", edges, scols, slabels, "ReEDS 2026.11.22: cost per MW-mile (voltage by interface, ACSR)", legend_title="USD per MW-mile (interfaces)")
fig.text(0.01, 0.01, "Same colour classes in both maps. Shipped: 2023 USD; new: 2024 USD. A low-voltage line carries few MW, so its cost per MW-mile is several times that of a 500 kV line.",
         fontsize=7.5, color=INK2)
fig.tight_layout(rect=(0, 0.035, 1, 1))
fig.savefig(OUT / "fig2_map_cost_per_mw_mile.png", facecolor="white")
plt.close(fig)

# Fig 3: by region
fig, axes = plt.subplots(1, 3, figsize=(13, 5.4), sharey=True, gridspec_kw={"width_ratios": [1.15, 1.25, 0.9]})
y = np.arange(len(reg))
ax = axes[0]
ax.hlines(y, reg.old_usd_per_kw, reg.new_acsr_usd_per_kw, color=AXIS, lw=2, zorder=1)
ax.scatter(reg.old_usd_per_kw, y, s=46, color=ORANGE, edgecolor="white", linewidth=1.2, zorder=3, label="shipped table (500 kV)")
ax.scatter(reg.new_acsr_usd_per_kw, y, s=46, color=BLUE, edgecolor="white", linewidth=1.2, zorder=3, label="ReEDS 2026.11.22 (ACSR)")
for yi, (o, n_, ch) in enumerate(zip(reg.old_usd_per_kw, reg.new_acsr_usd_per_kw, reg.change_acsr)):
    ax.annotate(f"{ch:+.0%}", (max(o, n_), yi), xytext=(7, 0), textcoords="offset points", va="center", fontsize=8, color=INK)
ax.set_yticks(y, [f"{r}  ({int(n_)})" for r, n_ in zip(reg.index, reg.interfaces)])
ax.set_xlabel("USD per kW of new capacity\n(mean weighted by existing transfer limit)")
ax.set_title("Mean expansion cost by region")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=1, frameon=False, fontsize=7.5)
ax.set_xlim(0, max(reg.old_usd_per_kw.max(), reg.new_acsr_usd_per_kw.max()) * 1.22)
ax = axes[1]
rng = np.random.default_rng(0)
for yi, r in enumerate(reg.index):
    g = m[m.region == r]
    ax.scatter(g.ratio, yi + rng.uniform(-0.22, 0.22, len(g)), s=14, color=BLUE, alpha=0.55, edgecolor="none", zorder=2)
    ax.vlines(g.ratio.median(), yi - 0.34, yi + 0.34, color=INK, lw=2, zorder=3)
ax.axvline(1, color=AXIS, lw=1, zorder=1)
ax.set_xscale("log")
ax.set_xticks([0.1, 0.25, 0.5, 1, 2, 4, 8, 16], ["0.1", "0.25", "0.5", "1", "2", "4", "8", "16"])
ax.minorticks_off()
ax.set_xlabel("new / shipped cost per MW (log scale)\none dot per interface, black bar = median")
ax.set_title("Spread within each region")
ax = axes[2]
left = np.zeros(len(reg))
vclass = [(138, 161, "138 to 161 kV", "#84b9f3"), (230, 230, "230 kV", "#338ced"), (345, 345, "345 kV", "#2370cd"), (500, 765, "500 to 765 kV", "#0e3d7e")]
for lo, hi, lab, colr in vclass:
    share = np.array([((m[m.region == r].voltage >= lo) & (m[m.region == r].voltage <= hi)).mean() for r in reg.index])
    ax.barh(y, share, left=left, color=colr, edgecolor="white", linewidth=1.2, height=0.62, label=lab)
    left += share
ax.set_xlim(0, 1)
ax.set_xticks([0, 0.5, 1], ["0%", "50%", "100%"])
ax.set_xlabel("share of interfaces")
ax.set_title("Interface voltage")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, frameon=False, fontsize=7.5)
for ax in axes:
    ax.grid(axis="x", color=GRID, lw=0.6, zorder=0)
    ax.set_axisbelow(True)
    for s in ["top", "right", "left"]:
        ax.spines[s].set_visible(False)
    ax.tick_params(length=0)
fig.text(0.01, 0.005, "Regions are the ReEDS planning regions (transreg); an interface whose two zones lie in different regions is counted under 'between regions'. Interface count in brackets.",
         fontsize=7.5, color=INK2)
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig(OUT / "fig3_by_region.png", facecolor="white")
plt.close(fig)

# Fig 4: shipped against new, one panel per voltage
volts = [138, 161, 230, 345, 500, 765]
fig, axes = plt.subplots(1, 6, figsize=(13, 3.4), sharex=True, sharey=True)
lim = (50, 5000)
for ax, v in zip(axes, volts):
    g = m[m.voltage == v]
    ax.plot(lim, lim, color=AXIS, lw=1, zorder=1)
    ax.scatter(g.old / 1e3, g.new_acsr / 1e3, s=16, color=BLUE, alpha=0.65, edgecolor="white", linewidth=0.4, zorder=2)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_title(f"{v} kV", fontsize=9, pad=36)
    ax.text(0, 1.03, f"{len(g)} interfaces\nmedian ratio {g.ratio.median():.2f}\n{g.MW_acsr.iloc[0]:,.0f} MW per circuit",
            transform=ax.transAxes, va="bottom", fontsize=7.2, color=INK2)
    ax.set_xticks([100, 1000], ["100", "1,000"]); ax.set_yticks([100, 1000], ["100", "1,000"]); ax.minorticks_off()
    ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)
axes[0].set_ylabel("ReEDS 2026.11.22, USD per kW")
fig.supxlabel("shipped table, USD per kW (points above the diagonal cost more now)", fontsize=9, color=INK2)
fig.suptitle("Expansion cost per interface, by the voltage ReEDS now assumes", x=0.01, y=0.99, ha="left", fontsize=10, fontweight="bold")
fig.tight_layout()
fig.savefig(OUT / "fig4_scatter_by_voltage.png", facecolor="white")
plt.close(fig)

w = m.itl_mw
print("ALL: weighted old", np.average(m.old, weights=w) / 1e3, "new acsr", np.average(m.new_acsr, weights=w) / 1e3, "new acss", np.average(m.new_acss, weights=w) / 1e3)
print(m.groupby("voltage").apply(lambda g: pd.Series({"n": len(g), "itl_gw": g.itl_mw.sum() / 1e3, "median_ratio": g.ratio.median()}), include_groups=False).round(2))
