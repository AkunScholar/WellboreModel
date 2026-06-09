"""
Steam property tables from CoolProp IF97 over the wellbore pressure range.

Produces:
  steam_properties.csv   — tabulated values for comparison with Geoflow
  steam_properties.png   — 4-panel plot: T_sat, density, enthalpy, viscosity vs P
"""

import csv

import CoolProp.CoolProp as CP
from CoolProp.CoolProp import AbstractState

# Pressure range covering the well (16 bara WHP to ~25 bara reservoir + margin)
P_MIN_BAR  = 1.0
P_MAX_BAR  = 25.0
N_STEPS    = 241          # 0.1 bara resolution

# IF97   — fast, used by the main model for P, T, rho, h, cp
# HEOS   — full Helmholtz EOS; required for transport props (mu, k)
#          because CoolProp's IF97 backend does not compute viscosity
#          or thermal conductivity and returns a constant fallback.
_AS_thermo    = AbstractState("IF97",  "Water")
_AS_transport = AbstractState("HEOS",  "Water")

def sat_props(P_bara: float) -> dict:
    """Saturated steam properties at pressure P [bara]."""
    P_Pa = P_bara * 1.0e5

    # -- Thermodynamic properties (IF97) ------------------------------------
    _AS_thermo.update(CP.PQ_INPUTS, P_Pa, 1.0)
    T_sat = _AS_thermo.T() - 273.15
    rho_g = _AS_thermo.rhomass()
    h_g   = _AS_thermo.hmass()          # J/kg
    cp_g  = _AS_thermo.cpmass()         # J/(kg·K)

    # -- Transport properties (HEOS) ----------------------------------------
    _AS_transport.update(CP.PQ_INPUTS, P_Pa, 1.0)
    mu_g = _AS_transport.viscosity()    # Pa·s
    k_g  = _AS_transport.conductivity() # W/(m·K)

    return {
        "P_bara":     P_bara,
        "T_sat_degC": T_sat,
        "rho_g":      rho_g,
        "h_g_kJkg":   h_g  / 1.0e3,
        "mu_g_uPas":  mu_g * 1.0e6,    # µPa·s
        "cp_g_kJkgK": cp_g / 1.0e3,
        "k_g_mWmK":   k_g  * 1.0e3,    # mW/(m·K)
    }

rows = [sat_props(P_MIN_BAR + i * (P_MAX_BAR - P_MIN_BAR) / (N_STEPS - 1))
        for i in range(N_STEPS)]

# --------------------------------------------------------------------------
# Write CSV
# --------------------------------------------------------------------------
with open("steam_properties.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=rows[0].keys())
    w.writeheader()
    for r in rows:
        w.writerow({k: f"{v:.6g}" for k, v in r.items()})

print("Steam properties written to steam_properties.csv")

# --------------------------------------------------------------------------
# Plot
# --------------------------------------------------------------------------
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    P    = [r["P_bara"]     for r in rows]
    T    = [r["T_sat_degC"] for r in rows]
    rho  = [r["rho_g"]      for r in rows]
    h    = [r["h_g_kJkg"]   for r in rows]
    mu   = [r["mu_g_uPas"]  for r in rows]
    cp   = [r["cp_g_kJkgK"] for r in rows]
    k    = [r["k_g_mWmK"]   for r in rows]

    # Highlight the wellbore operating range
    P_WHP, P_RES = 16.0, 22.5

    fig, axes = plt.subplots(2, 3, figsize=(16, 10))
    fig.suptitle("Saturated Steam Properties  —  CoolProp IF97\n"
                 "(shaded band = wellbore operating range)",
                 fontsize=12, fontweight="bold")

    panels = [
        (axes[0, 0], T,   "Saturation temperature [°C]",  "tab:red"),
        (axes[0, 1], rho, "Density [kg/m³]",               "tab:blue"),
        (axes[0, 2], h,   "Specific enthalpy [kJ/kg]",     "tab:green"),
        (axes[1, 0], mu,  "Dynamic viscosity [µPa·s]",     "tab:purple"),
        (axes[1, 1], cp,  "Specific heat cp [kJ/(kg·K)]",  "tab:orange"),
        (axes[1, 2], k,   "Thermal conductivity [mW/(m·K)]","tab:brown"),
    ]

    for ax, y, ylabel, color in panels:
        ax.plot(P, y, color=color, lw=2)
        ax.axvspan(P_WHP, P_RES, color="lightyellow", zorder=0, label="Well range")
        ax.axvline(P_WHP, color="gray", ls="--", lw=0.8)
        ax.axvline(P_RES, color="gray", ls="--", lw=0.8)
        ax.set_xlabel("Pressure [bara]", fontsize=10)
        ax.set_ylabel(ylabel, fontsize=10)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig("steam_properties.png", dpi=150, bbox_inches="tight")
    print("Plot written to steam_properties.png")

except Exception as exc:
    print("Plot skipped:", exc)
