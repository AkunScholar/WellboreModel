"""
Run the steady-state wellbore model on the target well.

Well Geometry row::

    1884.04004  2
    742.4691477  0.31530036  15.5461048  0.0000254
    497.576837   0.22049994  29.7039582  0.0

Feedzone data (6 feedzones)::

    Elevation  Pres[bara]   Enthalpy[kJ/kg]  DDType  PI[(kg/s)/bar]
    712        21.9725338   2800.2           1       1.93197155
    666        22.0180674   2800.2           1       1.77455250
    631        22.0519796   2800.2           1       0.63848187
    608        22.0749161   2800.3           1       1.33276617
    508        22.1653309   2800.3           1       0.56299771
    498        22.1789077   2800.3           1       0.00432665
"""

import csv
import sys
import time
from datetime import datetime

from wellbore_model import (
    WellGeometry, FeedzoneSet, WellboreModel, Feedzone,
)


# ---------------------------------------------------------------------------
# Progress-bar helper
# ---------------------------------------------------------------------------
def _progress(n: int, total: int, t0: float, width: int = 38) -> None:
    """Print an in-place progress bar with elapsed time and ETA."""
    frac    = n / total if total else 0
    filled  = int(width * frac)
    bar     = "#" * filled + "-" * (width - filled)
    elapsed = time.time() - t0
    eta     = (elapsed / n * (total - n)) if n > 0 else 0.0
    line    = (f"\r  [{bar}] {n:3d}/{total}"
               f"  {frac * 100:5.1f}%"
               f"  elapsed {elapsed:5.1f}s"
               f"  ETA {eta:5.1f}s")
    sys.stdout.write(line)
    sys.stdout.flush()
    if n >= total:
        print()   # newline when done


def _ts() -> str:
    """Current timestamp string for log lines."""
    return datetime.now().strftime("%H:%M:%S.%f")[:-3]

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
WELL_NAME        = "Well-Target"
WHP_TARGET       = 16  # target wellhead pressure [bara]
FRICTION_MODEL   = "colebrook"   # "colebrook" or "blasius"
RUN_OUTPUT_CURVE = False # set False to skip the deliverability curve sweep

# --- PI input option --------------------------------------------------------
# How the 5th column of each fz_data row is interpreted:
#   "PI"        -> linear productivity index, directly in (kg/s)/bar
#   "PI_prime"  -> intrinsic PI" (converted to a linear PI at the flowing
#                  pressure via pi_converter; effective PI then varies w/ drawdown)
PI_INPUT_MODE = "PI_prime"            # "PI" or "PI_prime"
PI_PRIME_UNIT = "m3"       # only for "PI_prime": "english" (kph.cuft.cp)/(lb.psia)
                                #                      or "m3"  (= english * 1.14084e-9)

T_RUN_START = time.time()
print(f"[{_ts()}]  Run started")

# ---------------------------------------------------------------------------
# Well geometry
# ---------------------------------------------------------------------------
geom_row = [
    1884, 2,
    1200, 0.22, 15, 0.0,
    400,  0.22, 30,  0.0,
]
geom = WellGeometry.from_row(WELL_NAME, geom_row)

# ---------------------------------------------------------------------------
# Feedzones  (elevation, pressure[bara], enthalpy[kJ/kg], DDType, PI_or_PIprime)
# DDType=1 -> linear PI model (standard)
# The 5th column is read as PI or PI" per PI_INPUT_MODE above.
# ---------------------------------------------------------------------------
fz_data = [
    (750, 22, 2820, 1, 4.8901E-11),
]


def _make_feedzone(elev, pres, h, value):
    """Build a Feedzone honouring the PI_INPUT_MODE switch."""
    if PI_INPUT_MODE == "PI_prime":
        return Feedzone(elevation=elev, pressure=pres, enthalpy=h,
                        PI_prime=value, PI_prime_unit=PI_PRIME_UNIT)
    return Feedzone(elevation=elev, pressure=pres, enthalpy=h, PI=value)


fzset = FeedzoneSet(
    name=WELL_NAME,
    feedzones=[_make_feedzone(elev, pres, h, val)
               for elev, pres, h, _ddtype, val in fz_data],
)

# ---------------------------------------------------------------------------
# Build model
# ---------------------------------------------------------------------------
print(f"[{_ts()}]  Building wellbore model ...", end=" ", flush=True)
_t = time.time()
model    = WellboreModel(geom, fzset, dz_target=3.0, friction_model=FRICTION_MODEL)
print(f"done  ({time.time() - _t:.3f}s)")
Pres     = model.fz_deep.pressure
# effective_PI(Pres) returns the linear PI directly in "PI" mode, or the
# PI"-derived effective linear PI (at reservoir pressure) in "PI_prime" mode.
total_PI = sum(fz.effective_PI(Pres) for fz in fzset.feedzones)

# ---------------------------------------------------------------------------
# Print well summary
# ---------------------------------------------------------------------------
print("=" * 70)
print(f"STEADY-STATE WELLBORE MODEL  --  {WELL_NAME}")
print("=" * 70)
print(f"Cellar elevation          : {geom.cellar_elev:.3f} m")
print(f"Number of segments        : {len(geom.segments)}")
for i, seg in enumerate(geom.segments, 1):
    print(f"  Seg {i}: {seg.top_elev:.3f} -> {seg.bot_elev:.3f} m, "
          f"ID={seg.diameter:.5f} m, angle={seg.angle_deg:.4f} deg, "
          f"rough={seg.roughness:.7f} m")
print(f"Number of feedzones       : {len(fzset.feedzones)}")
print(f"Deepest feedzone elev.    : {model.fz_deep.elevation:.3f} m")
print(f"Reservoir pressure (deep) : {Pres:.4f} bara")
print(f"Deepest FZ enthalpy       : {model.fz_deep.enthalpy:.1f} kJ/kg")
print(f"PI input mode             : {PI_INPUT_MODE}"
      + (f" (PI\" unit: {PI_PRIME_UNIT})" if PI_INPUT_MODE == "PI_prime" else ""))
print(f"Total PI (all feedzones)  : {total_PI:.5f} (kg/s)/bar"
      + (" [effective @ Pres]" if PI_INPUT_MODE == "PI_prime" else ""))
print(f"Target WHP                : {WHP_TARGET:.3f} bara")
print(f"Friction model            : {FRICTION_MODEL}")
print(f"Well discretised into     : {len(model.subsegs)} sub-segments (~3 m each)")
print("-" * 70)

# Feedzone table
print(f"{'Elev[m]':>9} {'Pres[bara]':>11} {'h[kJ/kg]':>10} {'PI[kg/s/bar]':>13}")
for fz in sorted(fzset.feedzones, key=lambda f: -f.elevation):
    print(f"{fz.elevation:9.1f} {fz.pressure:11.7f} {fz.enthalpy:10.1f} "
          f"{fz.effective_PI(Pres):13.8f}")
print("-" * 70)

# ---------------------------------------------------------------------------
# Solve for target WHP
# ---------------------------------------------------------------------------
print(f"[{_ts()}]  Solving for WHP = {WHP_TARGET} bara ...", end=" ", flush=True)
_t = time.time()
result = model.solve_for_WHP(WHP_TARGET)
print(f"done  ({time.time() - _t:.3f}s)")

print("SOLUTION (target WHP)")
print(f"  Converged             : {result.converged}")
print(f"  Flowing BHP (Pwf)     : {result.Pwf:.4f} bara")
print(f"  Drawdown (Pres-Pwf)   : {Pres - result.Pwf:.4f} bar")
print(f"  Produced mass rate    : {result.mdot:.4f} kg/s")
print(f"  Wellhead pressure     : {result.WHP:.4f} bara  (target {WHP_TARGET:.3f})")
print(f"  Wellhead temperature  : {result.WHT:.2f} degC")
print("-" * 70)

# Pressure-temperature profile (condensed)
print(f"{'MD[m]':>8} {'Elev[m]':>9} {'P[bara]':>9} {'T[degC]':>9} "
      f"{'h[kJ/kg]':>10} {'x[-]':>7} {'rho[kg/m3]':>11} {'v[m/s]':>8} {'mdot[kg/s]':>11}")
prof = result.profile
step = max(1, len(prof) // 30)
for i, p in enumerate(prof):
    if i % step == 0 or i == len(prof) - 1:
        print(f"{p.md:8.1f} {p.elevation:9.1f} {p.P:9.3f} "
              f"{p.T:9.2f} {p.h:10.1f} {p.x:7.4f} "
              f"{p.rho:11.4f} {p.v:8.3f} {p.mdot:11.4f}")
print("-" * 70)

# ---------------------------------------------------------------------------
# Output (deliverability) curve  --  optional
# ---------------------------------------------------------------------------
oc_rows = []
if RUN_OUTPUT_CURVE:
    # Pre-compute the Pwf steps so we know the total count for the progress bar.
    oc_pwfs = [Pres * (1.0 - i * 0.02)
               for i in range(1, 50)
               if Pres * (1.0 - i * 0.02) > 0.05 * Pres]
    n_oc = len(oc_pwfs)

    print(f"\n[{_ts()}]  Output curve  ({n_oc} Pwf steps) ...")
    _t_oc = time.time()

    for k, Pwf in enumerate(oc_pwfs, start=1):
        r  = model.integrate(Pwf)
        dd = Pres - Pwf
        oc_rows.append((Pwf, dd, r.mdot, r.WHP, r.WHT, r.died))
        _progress(k, n_oc, _t_oc)

    print(f"[{_ts()}]  Output curve done  ({time.time() - _t_oc:.3f}s)\n")

    print(f"{'Pwf[bara]':>10} {'Drawdown[bar]':>14} {'mdot[kg/s]':>11} "
          f"{'WHP[bara]':>10} {'WHT[degC]':>10} {'died':>6}")
    for Pwf, dd, mdot, whp, wht, died in oc_rows:
        print(f"{Pwf:10.4f} {dd:14.4f} {mdot:11.4f} "
              f"{whp:10.4f} {wht:10.2f} {str(died):>6}")
else:
    print(f"[{_ts()}]  Output curve skipped  (RUN_OUTPUT_CURVE = False)")

# ---------------------------------------------------------------------------
# Write CSV files
# ---------------------------------------------------------------------------
with open("well_profile.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["MD_m", "elevation_m", "P_bara", "T_degC", "h_kJ_kg",
                "quality", "rho_kg_m3", "v_m_s", "mdot_kg_s"])
    for p in prof:
        w.writerow([f"{p.md:.3f}", f"{p.elevation:.3f}", f"{p.P:.5f}",
                    f"{p.T:.4f}", f"{p.h:.4f}", f"{p.x:.5f}",
                    f"{p.rho:.5f}", f"{p.v:.5f}", f"{p.mdot:.5f}"])

print("-" * 70)
print("Profile written to    : well_profile.csv")

if oc_rows:
    with open("well_output_curve.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Pwf_bara", "drawdown_bar", "mdot_kg_s",
                    "WHP_bara", "WHT_degC", "died"])
        w.writerows([(f"{a:.4f}", f"{b:.4f}", f"{c:.4f}", f"{d:.4f}",
                      f"{e:.3f}", f) for a, b, c, d, e, f in oc_rows])
    print("Output curve written  : well_output_curve.csv")

# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # --- P & T profile ---
    elev  = [p.elevation   for p in prof]
    P_bar = [p.P           for p in prof]
    T_c   = [p.T           for p in prof]

    fig, ax1 = plt.subplots(figsize=(7, 9))
    ax1.plot(P_bar, elev, "b-", label="Pressure")
    ax1.set_xlabel("Pressure [bara]", color="b")
    ax1.set_ylabel("Elevation [m]")
    ax1.tick_params(axis="x", labelcolor="b")
    ax1.grid(True, alpha=0.3)

    ax2 = ax1.twiny()
    ax2.plot(T_c, elev, "r-", label="Temperature")
    ax2.set_xlabel("Temperature [degC]", color="r")
    ax2.tick_params(axis="x", labelcolor="r")

    for fz in fzset.feedzones:
        ax1.axhline(fz.elevation, color="green", ls=":", lw=0.8)
    ax1.axhline(model.fz_deep.elevation, color="green", ls="--", lw=1.2)
    ax1.text(min(P_bar) * 1.01, model.fz_deep.elevation,
             " deepest FZ", color="green", va="bottom", fontsize=8)

    plt.title(f"Wellbore profile --{WELL_NAME}\n"
              f"mdot={result.mdot:.2f} kg/s,  WHP={result.WHP:.2f} bara")
    fig.tight_layout()
    fig.savefig("well_profile.png", dpi=120)
    print("Profile plot written  : well_profile.png")

    # --- Well schematic ---
    fig_s, (ax_s, ax_p, ax_t, ax_h) = plt.subplots(
        1, 4, figsize=(20, 12), sharey=True,
        gridspec_kw={"width_ratios": [2, 1, 1, 1]},
    )
    fig_s.subplots_adjust(wspace=0.05)

    e_bot_sch = model.fz_deep.elevation - 80
    e_top_sch = geom.cellar_elev + 120

    # Build per-segment display info
    max_id = max(seg.diameter for seg in geom.segments)
    HALF   = 0.30       # max half-width of pipe in schematic x-units
    SEG_COLORS = ["#4472C4", "#ED7D31"]

    seg_disp = []
    for k, seg in enumerate(geom.segments):
        hw = HALF * seg.diameter / max_id
        seg_disp.append({
            "e_top": min(seg.top_elev, geom.cellar_elev),
            "e_bot": seg.bot_elev,
            "hw": hw, "seg": seg,
            "color": SEG_COLORS[k % len(SEG_COLORS)],
        })

    # Draw pipe sections
    for sd in seg_disp:
        ax_s.fill_betweenx(
            [sd["e_bot"], sd["e_top"]],
            [-sd["hw"], -sd["hw"]],
            [ sd["hw"],  sd["hw"]],
            color=sd["color"], alpha=0.35, zorder=2,
        )
        for sign in (-1, 1):
            ax_s.plot(
                [sign * sd["hw"], sign * sd["hw"]],
                [sd["e_bot"], sd["e_top"]],
                color="#1F3864", lw=2, zorder=3,
            )
        mid_e = (sd["e_top"] + sd["e_bot"]) / 2
        ax_s.text(
            sd["hw"] + 0.07, mid_e,
            f'ID = {sd["seg"].diameter * 1000:.1f} mm\n'
            f'Dev = {sd["seg"].angle_deg:.1f}°\n'
            f'L ≈ {(sd["e_top"] - sd["e_bot"]):.0f} m (vert)',
            fontsize=7.5, ha="left", va="center", color="#1F3864",
        )

    # Segment-change shoes (liner hanger / size change)
    for k in range(len(seg_disp) - 1):
        e_ch      = seg_disp[k]["e_bot"]
        hw_upper  = seg_disp[k]["hw"]
        hw_lower  = seg_disp[k + 1]["hw"]
        ax_s.plot([-hw_upper, -hw_lower], [e_ch, e_ch], "k-", lw=3, zorder=6)
        ax_s.plot([ hw_lower,  hw_upper], [e_ch, e_ch], "k-", lw=3, zorder=6)
        ax_s.text(-HALF - 0.06, e_ch, f"{e_ch:.1f} m",
                  fontsize=7.5, ha="right", va="center")

    # Wellhead symbol
    hw0 = seg_disp[0]["hw"]
    ax_s.plot([-hw0 * 1.4, hw0 * 1.4],
              [geom.cellar_elev, geom.cellar_elev],
              "k-", lw=5, zorder=8, solid_capstyle="butt")
    ax_s.text(0, geom.cellar_elev + 40,
              f"Wellhead\n{geom.cellar_elev:.1f} m",
              ha="center", fontsize=9, fontweight="bold")

    # Bottom cap
    hwN = seg_disp[-1]["hw"]
    ax_s.plot([-hwN, hwN],
              [model.fz_deep.elevation, model.fz_deep.elevation],
              "k-", lw=3, zorder=8)

    # Feedzones — markers + staggered labels on left
    fz_by_depth = sorted(fzset.feedzones, key=lambda f: f.elevation, reverse=True)
    lbl_ys = [fz.elevation for fz in fz_by_depth]
    for j in range(1, len(lbl_ys)):           # push labels apart if < 45 m gap
        if lbl_ys[j - 1] - lbl_ys[j] < 45:
            lbl_ys[j] = lbl_ys[j - 1] - 45

    for j, fz in enumerate(fz_by_depth):
        fz_e = fz.elevation
        hw_fz = next(
            (sd["hw"] for sd in seg_disp if sd["e_bot"] <= fz_e <= sd["e_top"]),
            HALF,
        )
        ax_s.plot([-hw_fz, hw_fz], [fz_e, fz_e],
                  color="firebrick", lw=1.8, zorder=7)
        ax_s.plot([-hw_fz, hw_fz], [fz_e, fz_e],
                  "rs", ms=5, zorder=8)
        ax_s.annotate(
            f"FZ  {fz_e:.0f} m\n"
            f"{fz.pressure:.3f} bara\n"
            f"PI = {fz.effective_PI(Pres):.3f}",
            xy=(-hw_fz, fz_e),
            xytext=(-HALF - 0.60, lbl_ys[j]),
            fontsize=6.5, ha="right", va="center", color="darkred",
            arrowprops=dict(arrowstyle="->", color="firebrick", lw=0.8),
            bbox=dict(boxstyle="round,pad=0.25",
                      fc="#fff0f0", ec="firebrick", lw=0.8),
        )

    ax_s.set_xlim(-1.8, 0.9)
    ax_s.set_ylim(e_bot_sch, e_top_sch)
    ax_s.set_ylabel("Elevation [m]", fontsize=11)
    ax_s.set_title("Well Schematic", fontsize=11, fontweight="bold")
    ax_s.set_xticks([])
    ax_s.yaxis.grid(True, alpha=0.25, ls=":")
    ax_s.spines[["top", "right", "bottom"]].set_visible(False)

    # Pressure panel
    ax_p.plot(P_bar, elev, "b-", lw=2)
    for fz in fzset.feedzones:
        ax_p.axhline(fz.elevation, color="firebrick", ls=":", lw=0.7, alpha=0.5)
    ax_p.set_xlabel("Pressure [bara]", fontsize=10)
    ax_p.set_title("Pressure", fontsize=11, fontweight="bold")
    ax_p.grid(True, alpha=0.3)
    ax_p.tick_params(labelleft=False)
    ax_p.set_ylim(e_bot_sch, e_top_sch)

    # Temperature panel
    ax_t.plot(T_c, elev, "r-", lw=2)
    for fz in fzset.feedzones:
        ax_t.axhline(fz.elevation, color="firebrick", ls=":", lw=0.7, alpha=0.5)
    ax_t.set_xlabel("Temperature [°C]", fontsize=10)
    ax_t.set_title("Temperature", fontsize=11, fontweight="bold")
    ax_t.grid(True, alpha=0.3)
    ax_t.tick_params(labelleft=False)
    ax_t.set_ylim(e_bot_sch, e_top_sch)

    # Enthalpy panel
    h_prof = [p.h for p in prof]
    ax_h.plot(h_prof, elev, color="darkgreen", lw=2)
    for fz in fzset.feedzones:
        ax_h.axhline(fz.elevation, color="firebrick", ls=":", lw=0.7, alpha=0.5)
    ax_h.set_xlabel("Enthalpy [kJ/kg]", fontsize=10)
    ax_h.set_title("Enthalpy", fontsize=11, fontweight="bold")
    ax_h.grid(True, alpha=0.3)
    ax_h.tick_params(labelleft=False)
    ax_h.set_ylim(e_bot_sch, e_top_sch)

    fig_s.suptitle(
        f"{WELL_NAME}  —  Well Schematic & Production Profile\n"
        f"mdot = {result.mdot:.2f} kg/s  |  WHP = {result.WHP:.2f} bara  |  "
        f"WHT = {result.WHT:.1f} °C  |  Pwf = {result.Pwf:.2f} bara",
        fontsize=11, fontweight="bold", y=0.995,
    )
    fig_s.tight_layout(rect=(0, 0, 1, 0.98))
    fig_s.savefig("well_schematic.png", dpi=150, bbox_inches="tight")
    print("Well schematic written  : well_schematic.png")

    # --- Output curve ---
    live = [r for r in oc_rows if not r[5]]
    if live:
        fig2, ax = plt.subplots(figsize=(7, 5))
        ax.plot([r[2] for r in live], [r[3] for r in live],
                "o-", color="purple", ms=4)
        ax.axvline(result.mdot, color="gray", ls="--", lw=1,
                   label=f"Solution: {result.mdot:.2f} kg/s @ {result.WHP:.2f} bara")
        ax.set_xlabel("Produced mass rate [kg/s]")
        ax.set_ylabel("Wellhead pressure [bara]")
        ax.set_title(f"Output curve --{WELL_NAME}\n"
                     f"Total PI={total_PI:.3f} (kg/s)/bar,  "
                     f"Pres={Pres:.2f} bara")
        ax.legend(fontsize=8)
        ax.grid(True, alpha=0.3)
        fig2.tight_layout()
        fig2.savefig("well_output_curve.png", dpi=120)
        print("Output curve plot     : well_output_curve.png")

except Exception as exc:
    print("Plot skipped:", exc)

total_elapsed = time.time() - T_RUN_START
print(f"\n[{_ts()}]  Run complete  --  total elapsed {total_elapsed:.2f}s")
