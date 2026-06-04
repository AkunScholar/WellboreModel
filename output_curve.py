"""
Deliverability (output) curve for the example well.

Sweeps a range of flowing bottomhole pressures (Pwf), and for each one
integrates the wellbore to obtain the produced mass rate and the resulting
wellhead pressure.  The mass-rate vs WHP relationship is the classic
geothermal "output curve" used to size surface equipment.
"""

import csv

from wellbore_model import BAR, WellGeometry, FeedzoneSet, WellboreModel

PI_ASSUMED = 0.5      # (kg/s)/bar  [assumed - not in the example input]

geom = WellGeometry.from_row(
    "Well-2122",
    [2122, 3, 1661, 0.315, 0, 0.000046, 1130.4, 0.315, 0, 0.000046,
     635, 0.222, 0, 0.0])
fzs = FeedzoneSet.from_row("Well-2122", [1, 635, 22], PI_default=PI_ASSUMED)
model = WellboreModel(geom, fzs, dz_target=3.0)

Pres = model.fz_deep.pressure
rows = []
print(f"{'Pwf[bara]':>10} {'drawdown[bar]':>14} {'mdot[kg/s]':>11} "
      f"{'WHP[bara]':>10} {'WHT[degC]':>10} {'died':>6}")
for i in range(1, 40):
    Pwf = Pres * (1.0 - i * 0.025)      # 2.5 % steps of drawdown
    if Pwf <= 0.05 * Pres:
        break
    r = model.integrate(Pwf)
    drawdown = (Pres - Pwf) / BAR
    rows.append((Pwf / BAR, drawdown, r.mdot, r.WHP / BAR,
                 r.WHT - 273.15, r.died))
    print(f"{Pwf / BAR:10.3f} {drawdown:14.3f} {r.mdot:11.3f} "
          f"{r.WHP / BAR:10.3f} {r.WHT - 273.15:10.2f} {str(r.died):>6}")

with open("output_curve.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["Pwf_bara", "drawdown_bar", "mdot_kg_s", "WHP_bara",
                "WHT_degC", "died"])
    w.writerows([(f"{a:.4f}", f"{b:.4f}", f"{c:.4f}", f"{d:.4f}",
                  f"{e:.3f}", f) for a, b, c, d, e, f in rows])

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    live = [r for r in rows if not r[5]]
    mdot = [r[2] for r in live]
    whp = [r[3] for r in live]
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(mdot, whp, "o-", color="purple")
    ax.set_xlabel("Produced mass rate [kg/s]")
    ax.set_ylabel("Wellhead pressure [bara]")
    ax.set_title("Output (deliverability) curve - Well-2122\n"
                 f"PI = {PI_ASSUMED} (kg/s)/bar, Pres = {Pres / BAR:.0f} bara")
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig("output_curve.png", dpi=120)
    print("\nOutput curve written to output_curve.png / output_curve.csv")
except Exception as exc:   # pragma: no cover
    print("Plot skipped:", exc)
