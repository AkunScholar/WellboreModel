"""
Run the steady-state wellbore model on the example well from the project brief.

Input data (all SI / metric units)
-----------------------------------
Well geometry row::

    2122  3  1661 0.315 0 0.000046  1130.4 0.315 0 0.000046  635 0.222 0 0

    cellar elevation        = 2122 m
    number of segments      = 3
    seg 1: 2122 -> 1661 m, ID 0.315 m, vertical, roughness 4.6e-5 m
    seg 2: 1661 -> 1130.4 m, ID 0.315 m, vertical, roughness 4.6e-5 m
    seg 3: 1130.4 -> 635 m, ID 0.222 m, vertical, roughness 0 (smooth)

Feedzone row::

    1  635  22

    number of feedzones = 1
    feedzone elevation  = 635 m
    reservoir pressure  = 22 bara

The example row provides neither the productivity index (PI) nor a target
wellhead pressure (WHP), so both are supplied here as clearly-labelled
assumptions.  Change ``PI_ASSUMED`` and ``WHP_TARGET`` to match real data.
"""

import csv

from wellbore_model import (
    BAR, WellGeometry, FeedzoneSet, WellboreModel,
)

# --- assumptions (not present in the example input) -------------------------
PI_ASSUMED = 0.5      # productivity index [(kg/s)/bar]
WHP_TARGET = 12.0     # target wellhead pressure [bara]

# --- parse the example input rows -------------------------------------------
geom_row = [2122, 3,
            1661, 0.315, 0, 0.000046,
            1130.4, 0.315, 0, 0.000046,
            635, 0.222, 0, 0.0]
fz_row = [1, 635, 22]

geom = WellGeometry.from_row("Well-2122", geom_row)
fzs = FeedzoneSet.from_row("Well-2122", fz_row, PI_default=PI_ASSUMED)

model = WellboreModel(geom, fzs, dz_target=3.0)

print("=" * 70)
print("STEADY-STATE WELLBORE MODEL  -  well", geom.name)
print("=" * 70)
print(f"Cellar elevation        : {geom.cellar_elev:.1f} m")
print(f"Deepest feedzone elev.  : {model.fz_deep.elevation:.1f} m")
print(f"Reservoir pressure      : {model.fz_deep.pressure / BAR:.3f} bara")
print(f"Feedzone enthalpy (h_g) : {model.fz_deep.enthalpy / 1e3:.1f} kJ/kg "
      f"(saturated steam at Pres)")
print(f"Productivity index (PI) : {PI_ASSUMED:.3f} (kg/s)/bar   [assumed]")
print(f"Target WHP              : {WHP_TARGET:.3f} bara          [assumed]")
print(f"Well discretised into   : {len(model.subsegs)} sub-segments "
      f"(~3 m each)")
print("-" * 70)

# --- solve: iterate Pwf until the integrated WHP matches the target ---------
result = model.solve_for_WHP(WHP_TARGET * BAR)

print("RESULTS")
print(f"  Converged             : {result.converged}")
print(f"  Flowing BHP (Pwf)     : {result.Pwf / BAR:.4f} bara")
print(f"  Drawdown (Pres-Pwf)   : "
      f"{(model.fz_deep.pressure - result.Pwf) / BAR:.4f} bar")
print(f"  Produced mass rate    : {result.mdot:.4f} kg/s")
print(f"  Wellhead pressure     : {result.WHP / BAR:.4f} bara "
      f"(target {WHP_TARGET:.3f})")
print(f"  Wellhead temperature  : {result.WHT - 273.15:.2f} degC")
print("-" * 70)

# --- print a condensed profile ----------------------------------------------
print(f"{'MD[m]':>8} {'Elev[m]':>9} {'P[bara]':>9} {'T[degC]':>9} "
      f"{'h[kJ/kg]':>9} {'x[-]':>7} {'rho':>8} {'v[m/s]':>8}")
prof = result.profile
step = max(1, len(prof) // 25)
for i, p in enumerate(prof):
    if i % step == 0 or i == len(prof) - 1:
        print(f"{p.md:8.1f} {p.elevation:9.1f} {p.P / BAR:9.3f} "
              f"{p.T - 273.15:9.2f} {p.h / 1e3:9.1f} {p.x:7.4f} "
              f"{p.rho:8.3f} {p.v:8.2f}")

# --- write full profile to CSV ----------------------------------------------
with open("wellbore_profile.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["MD_m", "elevation_m", "P_bara", "T_degC", "h_kJ_kg",
                "quality", "rho_kg_m3", "v_m_s", "mdot_kg_s"])
    for p in prof:
        w.writerow([f"{p.md:.3f}", f"{p.elevation:.3f}", f"{p.P / BAR:.5f}",
                    f"{p.T - 273.15:.4f}", f"{p.h / 1e3:.4f}", f"{p.x:.5f}",
                    f"{p.rho:.5f}", f"{p.v:.5f}", f"{p.mdot:.5f}"])
print("-" * 70)
print("Full profile written to wellbore_profile.csv")

# --- plot P and T versus elevation ------------------------------------------
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    elev = [p.elevation for p in prof]
    P_bar = [p.P / BAR for p in prof]
    T_c = [p.T - 273.15 for p in prof]

    fig, ax1 = plt.subplots(figsize=(7, 8))
    ax1.plot(P_bar, elev, "b-", label="Pressure")
    ax1.set_xlabel("Pressure [bara]", color="b")
    ax1.set_ylabel("Elevation [m]")
    ax1.tick_params(axis="x", labelcolor="b")
    ax1.grid(True, alpha=0.3)

    ax2 = ax1.twiny()
    ax2.plot(T_c, elev, "r-", label="Temperature")
    ax2.set_xlabel("Temperature [degC]", color="r")
    ax2.tick_params(axis="x", labelcolor="r")

    ax1.axhline(model.fz_deep.elevation, color="g", ls="--", lw=1)
    ax1.text(min(P_bar), model.fz_deep.elevation, " feedzone", color="g",
             va="bottom")
    plt.title(f"Wellbore profile - {geom.name}\n"
              f"mdot = {result.mdot:.2f} kg/s, "
              f"WHP = {result.WHP / BAR:.2f} bara")
    fig.tight_layout()
    fig.savefig("wellbore_profile.png", dpi=120)
    print("Profile plot written to wellbore_profile.png")
except Exception as exc:   # pragma: no cover
    print("Plot skipped:", exc)
