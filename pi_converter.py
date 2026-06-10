"""
PI <-> PI" converter  (steam / thermal-reservoir productivity index)
====================================================================
Port of the Excel "PI to PI Prime.xlsm" calculation (Sheet1 logic).

    PI"  =  PI / (MOB/ECF at flowing wellbore conditions)
    PI   =  PI" * (MOB/ECF at flowing wellbore conditions)

PI" is the "intrinsic" productivity index: it strips out the mobility / energy
correction factor (MOB/ECF) evaluated at the *flowing wellbore* conditions, so
it is (nearly) independent of how much the well is drawn down.  The ordinary
linear PI used by the wellbore model (mdot = PI * (Pres - Pwf)) is recovered by
multiplying PI" back by MOB/ECF at the current flowing pressure -- which means
the effective PI varies with Pwf.

The original workbook used a steam-table add-in (StmPHT, StmPQV, ...).  Those
are reimplemented here on top of **CoolProp** (IAPWS-IF97 for thermodynamics,
HEOS for viscosity, which IF97 does not expose), with English-unit wrappers so
the formulas read the same as in Excel.  CoolProp is already the backend used
by ``wellbore_model.py`` -- no extra dependency.

Units used throughout (same as the spreadsheet):
    Pressure     P    : psia
    Enthalpy     H    : Btu/lb
    Temperature  T    : deg F
    Spec. volume v    : ft^3/lb
    Viscosity    mu   : cp
    PI                : kph/psi               (kph = 1000 lb/hr)
    PI"               : (kph-cuft-cp)/(lb-psia)

SI bridge for the wellbore model
--------------------------------
``effective_pi_si(Pres_bara, h_kJkg, Pwf_bara, PI_prime)`` takes the model's
native units (bara, kJ/kg) plus a workbook PI" value and returns the effective
linear PI in **(kg/s)/bar**, ready to drop into mdot = PI * (Pres - Pwf).
"""

from functools import lru_cache

import CoolProp.CoolProp as CP

# ----------------------------------------------------------------------
# Unit conversion constants  (English  <->  SI that CoolProp expects)
# ----------------------------------------------------------------------
PSIA_TO_MPA   = 0.00689475729     # 1 psia      -> MPa
PSIA_TO_PA    = PSIA_TO_MPA * 1.0e6
BTULB_TO_KJKG = 2.326             # 1 Btu/lb    -> kJ/kg
BTULB_TO_JKG  = BTULB_TO_KJKG * 1.0e3
M3KG_TO_FT3LB = 16.018463         # 1 m^3/kg    -> ft^3/lb
PAS_TO_LBFTHR = 2419.088311       # 1 Pa.s      -> lb/(ft.hr)

# viscosity correction factor used in the sheet:  lb/(ft.hr) -> cp
#   (= 1000 cp-per-Pa.s / 2419.088 lbfthr-per-Pa.s = 0.4133788732...)
K_VISC = 0.413378873213765        # Sheet1!K29

# SI <-> English helpers for the bridge
BAR_TO_PSIA   = 1.0 / (PSIA_TO_MPA * 10.0)    # 1 bara -> psia  (= 14.50377...)
KJKG_TO_BTULB = 1.0 / BTULB_TO_KJKG           # 1 kJ/kg -> Btu/lb
# PI:  kph/psi -> (kg/s)/bar
KPH_TO_KGS    = 1000.0 * 0.45359237 / 3600.0  # 1000 lb/hr -> kg/s
PSI_TO_BAR    = PSIA_TO_MPA * 10.0
PI_KPHPSI_TO_KGSBAR = KPH_TO_KGS / PSI_TO_BAR  # ~1.82744

# PI" unit scale: English (kph.cuft.cp)/(lb.psia) -> metric "m3" field unit
# (kg/s.m3.Pa.s)/(kg.Pa).  Pure unit conversion, no thermodynamics:
#   kph->kg/s (0.1259979) . cuft->m3 (0.02831685) . cp->Pa.s (1e-3)
#   / lb->kg (0.4535924)  / psia->Pa (6894.757)   ~= 1.14084e-9
PIPP_ENGLISH_TO_M3 = 1.14084e-9
PIPP_M3_TO_ENGLISH = 1.0 / PIPP_ENGLISH_TO_M3

# Thermodynamics from IF97 (matches the original add-in); viscosity from HEOS,
# the only Water backend in CoolProp that exposes transport properties.
_FLUID_THERMO = "IF97::Water"
_FLUID_VISC   = "Water"           # HEOS


def _F_to_K(t_F):  return (t_F - 32.0) * 5.0 / 9.0 + 273.15
def _K_to_F(t_K):  return (t_K - 273.15) * 9.0 / 5.0 + 32.0


# ----------------------------------------------------------------------
# Steam-table wrappers  (English-unit equivalents of the add-in funcs)
# ----------------------------------------------------------------------
def StmPHT(P, H):
    """Temperature (F) from Pressure (psia) & Enthalpy (Btu/lb)."""
    T = CP.PropsSI("T", "P", P * PSIA_TO_PA, "H", H * BTULB_TO_JKG, _FLUID_THERMO)
    return _K_to_F(T)


def StmPHQ(P, H):
    """Steam quality (0..1) from Pressure (psia) & Enthalpy (Btu/lb).

    Computed from the saturated-enthalpy bracket so subcooled liquid clamps to
    0 and superheated steam clamps to 1 (matching the add-in's behaviour).
    """
    P_Pa = P * PSIA_TO_PA
    hf = CP.PropsSI("H", "P", P_Pa, "Q", 0.0, _FLUID_THERMO)
    hg = CP.PropsSI("H", "P", P_Pa, "Q", 1.0, _FLUID_THERMO)
    x = (H * BTULB_TO_JKG - hf) / (hg - hf)
    return min(max(x, 0.0), 1.0)


def StmTQV(T, Q):
    """Specific volume (ft^3/lb) from Temperature (F) & quality."""
    rho = CP.PropsSI("D", "T", _F_to_K(T), "Q", Q, _FLUID_THERMO)
    return M3KG_TO_FT3LB / rho


def StmPQV(P, Q):
    """Specific volume (ft^3/lb) from Pressure (psia) & quality."""
    rho = CP.PropsSI("D", "P", P * PSIA_TO_PA, "Q", Q, _FLUID_THERMO)
    return M3KG_TO_FT3LB / rho


def StmPQH(P, Q):
    """Enthalpy (Btu/lb) from Pressure (psia) & quality."""
    h = CP.PropsSI("H", "P", P * PSIA_TO_PA, "Q", Q, _FLUID_THERMO)
    return h / BTULB_TO_JKG


def StmPHV(P, H):
    """Specific volume (ft^3/lb) from Pressure (psia) & Enthalpy (Btu/lb)."""
    rho = CP.PropsSI("D", "P", P * PSIA_TO_PA, "H", H * BTULB_TO_JKG, _FLUID_THERMO)
    return M3KG_TO_FT3LB / rho


def StmTQM(T, Q):
    """Dynamic viscosity in lb/(ft.hr) from Temperature (F) & quality.
       (Matches the add-in: multiply by K_VISC to get cp.)"""
    mu = CP.PropsSI("V", "T", _F_to_K(T), "Q", Q, _FLUID_VISC)
    return mu * PAS_TO_LBFTHR


# ----------------------------------------------------------------------
# Mobility / energy-correction factor at flowing wellbore conditions
# ----------------------------------------------------------------------
def mob_ecf_wf(P, H, Pwf, verbose=False):
    """MOB/ECF blend at the flowing wellbore (Sheet1 O21).

    Parameters in English units: P, Pwf [psia], H [Btu/lb].
    Returns the dimensionless-ish blend that links PI and PI":
        PI = PI" * mob_ecf_wf ;   PI" = PI / mob_ecf_wf .
    """
    T = StmPHT(P, H)                                   # Sheet1 F10

    # ---- reservoir STEAM mobility/ECF (Sheet1 F17..F21) ----
    F17 = 1.0 / StmPQV(P, 1)                            # steam density, lb/cuft
    F18 = StmTQM(T, 1) * K_VISC                         # steam viscosity, cp
    F19 = StmPQH(P, 0.99)                               # enthalpy @ ~sat steam
    # F20: energy correction factor (numerical d(rho)/dH at const P)
    F20 = (1.0 + 1.0 / StmPHV(P, F19) * 0.001 / F19
           / (1.0 / StmPHV(P, F19 + 0.001) - 1.0 / StmPHV(P, F19)))
    F21 = F17 / F18 / F20                               # steam MOB/ECF

    # ---- reservoir LIQUID mobility/ECF (Sheet1 F23..F27) ----
    F23 = 1.0 / StmTQV(T, 0)                            # liquid density
    F24 = StmTQM(T, 0) * K_VISC                         # liquid viscosity, cp
    F26 = 1.0                                           # liquid ECF
    F27 = F23 / F24 / F26                               # liquid MOB/ECF

    # ---- flowing wellbore blend (Sheet1 O19, O21) ----
    q   = StmPHQ(Pwf, H)                                # quality at wf
    vS  = StmPQV(Pwf, 1)
    vL  = StmPQV(Pwf, 0)
    O19 = q * vS / (q * vS + (1.0 - q) * vL)            # vol. steam fraction wf
    O21 = O19 * F21 + (1.0 - O19) * F27                 # MOB/ECF at wf

    if verbose:
        print(f"T={T:.3f}F  steamMOB/ECF={F21:.4f}  liqMOB/ECF={F27:.4f}")
        print(f"q_wf={q:.4f}  steamFrac_wf={O19:.4f}  MOB/ECF_wf={O21:.4f}")
    return O21


# ----------------------------------------------------------------------
# Core conversions  (mirror Sheet1 cell-by-cell)
# ----------------------------------------------------------------------
def convert_pi_to_piprime(P, H, Pwf, PI, verbose=False):
    """Convert productivity index  PI -> PI"  (all English units).

    P   : reservoir pressure, psia        (Sheet3 col A)
    H   : enthalpy, Btu/lb                (Sheet3 col B)
    Pwf : flowing wellbore pressure, psia (Sheet3 col C)
    PI  : productivity index, kph/psi     (Sheet3 col D)

    Returns PI" : (kph-cuft-cp)/(lb-psia)  (Sheet3 col G).
    """
    return PI / mob_ecf_wf(P, H, Pwf, verbose=verbose)


def convert_piprime_to_pi(P, H, Pwf, PI_prime, verbose=False):
    """Inverse: convert  PI" -> PI  (all English units).

    Returns the linear PI in kph/psi at the given flowing conditions.
    """
    return PI_prime * mob_ecf_wf(P, H, Pwf, verbose=verbose)


# ----------------------------------------------------------------------
# SI bridge for the wellbore model  (bara / kJ/kg  ->  (kg/s)/bar)
# ----------------------------------------------------------------------
@lru_cache(maxsize=4096)
def _effective_pi_si_cached(Pres_bara, h_kJkg, Pwf_bara, PI_prime):
    P_psia   = Pres_bara * BAR_TO_PSIA
    Pwf_psia = Pwf_bara * BAR_TO_PSIA
    H_Btu    = h_kJkg * KJKG_TO_BTULB
    pi_eng   = convert_piprime_to_pi(P_psia, H_Btu, Pwf_psia, PI_prime)  # kph/psi
    return pi_eng * PI_KPHPSI_TO_KGSBAR                                   # (kg/s)/bar


def piprime_english_to_m3(pi_prime_eng):
    """PI"  English (kph.cuft.cp)/(lb.psia)  ->  metric "m3" field unit."""
    return pi_prime_eng * PIPP_ENGLISH_TO_M3


def piprime_m3_to_english(pi_prime_m3):
    """PI"  metric "m3" field unit  ->  English (kph.cuft.cp)/(lb.psia)."""
    return pi_prime_m3 * PIPP_M3_TO_ENGLISH


def effective_pi_si(Pres_bara, h_kJkg, Pwf_bara, PI_prime, unit="english"):
    """Effective linear PI in (kg/s)/bar from a PI" value.

    Pres_bara : reservoir pressure at the feedzone        [bara]
    h_kJkg    : produced-fluid enthalpy                    [kJ/kg]
    Pwf_bara  : flowing pressure at the feedzone           [bara]
    PI_prime  : intrinsic productivity index               [see ``unit``]
    unit      : units of ``PI_prime`` --
                "english" (default) -> (kph-cuft-cp)/(lb-psia), or
                "m3"                -> metric field unit, = English * 1.14084e-9.

    The result depends on Pwf (through the flowing-wellbore mobility blend), so
    it must be re-evaluated as the flowing pressure changes during a solve.
    Rounded keys feed a small LRU cache to avoid repeated CoolProp calls.
    """
    if unit == "m3":
        PI_prime = piprime_m3_to_english(PI_prime)
    elif unit != "english":
        raise ValueError(f"unit must be 'english' or 'm3', got {unit!r}")
    return _effective_pi_si_cached(round(Pres_bara, 5), round(h_kJkg, 4),
                                   round(Pwf_bara, 5), PI_prime)


# ----------------------------------------------------------------------
# Batch helper (process a whole table, e.g. Sheet3 cols A-D)
# ----------------------------------------------------------------------
def convert_table(rows):
    """rows: iterable of (P, H, Pwf, PI). Returns list of PI" values."""
    out = []
    for P, H, Pwf, PI in rows:
        try:
            out.append(convert_pi_to_piprime(P, H, Pwf, PI))
        except Exception as e:
            out.append(float("nan"))
            print(f"row {(P, H, Pwf, PI)} failed: {e}")
    return out


# ----------------------------------------------------------------------
# Validation against the workbook's known row 10
# ----------------------------------------------------------------------
if __name__ == "__main__":
    P, H, Pwf, PI = 343.502595927057, 1219, 309.223814027778, 0.000291725652019455
    expected = 0.00000219831857427179            # Sheet3!G10

    result = convert_pi_to_piprime(P, H, Pwf, PI, verbose=True)
    print(f"\nPI\" = {result:.6e}")
    print(f"Excel = {expected:.6e}")
    print(f"diff  = {(result - expected) / expected * 100:+.4f} %")

    # round-trip check and the SI bridge
    pi_back = convert_piprime_to_pi(P, H, Pwf, result)
    print(f"\nround-trip PI = {pi_back:.6e}  (input {PI:.6e})")

    Pres_bara = P * PSIA_TO_MPA * 10.0
    Pwf_bara  = Pwf * PSIA_TO_MPA * 10.0
    h_kJkg    = H * BTULB_TO_KJKG
    pi_si = effective_pi_si(Pres_bara, h_kJkg, Pwf_bara, result)
    print(f"effective_pi_si({Pres_bara:.3f} bara, {h_kJkg:.1f} kJ/kg, "
          f"{Pwf_bara:.3f} bara, PI\"={result:.3e}) = {pi_si:.6e} (kg/s)/bar")
