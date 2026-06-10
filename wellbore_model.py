"""
Steady-state geothermal wellbore model.

The model solves the steady-state conservation of mass and energy for a
geothermal well producing from one or more feedzones, and returns the
pressure / temperature profile from the reservoir (deepest feedzone) up to
the wellhead, together with the produced mass rate and the wellhead pressure
(WHP).

Physics
-------
Momentum (pressure gradient):

    dP/dz = rho_m * (g/gc) * cos(theta)  +  rho_m * f * v_m^2 / (2 * gc * D)
          + d(rho_m * v_m^2) / dz          (acceleration / convective term)

    z      : depth, positive downwards   [m]
    rho_m  : homogeneous mixture density [kg/m3]
    theta  : inclination from vertical    [rad]   (0 = vertical)
    f      : Darcy friction factor (Colebrook)
    v_m    : mixture velocity             [m/s]
    D      : inner diameter               [m]
    g/gc   : = g = 9.80665 in SI units (gc = 1)

Energy (per unit mass), neglecting heat loss q and work w:

    h2 = h1 - g*(Z2 - Z1) - (V2^2 - V1^2)/2     (Z = elevation, positive upwards)

    KE term computed by predictor: V = mdot / (rho * A), using predicted rho at
    the upper node.

Mass inflow from reservoir to wellbore at a feedzone (linear / PI model):

    Q = PI * (Pres - Pwf)

Water / steam properties come from the IAPWS-IF97 formulation (``iapws``),
with CoolProp available as an optional cross-check.

All quantities are SI (metric) except where noted: pressure in bara,
temperature in degC, enthalpy in kJ/kg, length in m,
mass rate in kg/s, productivity index in (kg/s)/bar.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from functools import lru_cache
from typing import List, Optional, Tuple

import CoolProp.CoolProp as CP
from CoolProp.CoolProp import AbstractState

import pi_converter

# ----------------------------------------------------------------------------
# Physical constants (SI)
# ----------------------------------------------------------------------------
G = 9.8         # gravitational acceleration [m/s2]
GC = 1.0             # unit-conversion constant (1 in SI)
J = 1.0              # mechanical equivalent of heat (1 in SI)
BAR = 1.0e5          # 1 bar in Pa
P_FLOOR = 0.1        # lowest pressure the integrator will report [bara]

# Module-level AbstractState objects (single-threaded only — not shared across threads).
# _AS       : IF97 — thermodynamic state (T, rho, h, x) from (P, h).  Fast.
# _AS_sat   : IF97 — saturation queries (h_g, PQ inputs).
# _AS_visc  : HEOS  — viscosity from (P, h).  IF97 does not expose transport
#             properties; HEOS (IAPWS-95 + IAPWS-2008 viscosity) returns the
#             correct μ(P, h) consistently with the density lookup.
_AS      = AbstractState("IF97",  "Water")
_AS_sat  = AbstractState("IF97",  "Water")
_AS_visc = AbstractState("HEOS",  "Water")


@lru_cache(maxsize=512)
def _sat_visc(P_Pa_r: int) -> Tuple[float, float]:
    """Cached saturated liquid/vapour dynamic viscosity (mu_f, mu_g) at P [Pa].
    P_Pa_r is pressure rounded to the nearest Pa as an int for a stable cache key.
    """
    _AS_sat.update(CP.PQ_INPUTS, float(P_Pa_r), 0.0)
    mu_f = _AS_sat.viscosity()
    _AS_sat.update(CP.PQ_INPUTS, float(P_Pa_r), 1.0)
    mu_g = _AS_sat.viscosity()
    return mu_f, mu_g


# ----------------------------------------------------------------------------
# Input data structures
# ----------------------------------------------------------------------------
@dataclass
class Segment:
    """A constant-geometry section of the well (casing/liner interval)."""
    top_elev: float      # elevation at top of section   [m]
    bot_elev: float      # elevation at bottom of section [m]
    diameter: float      # inner diameter                 [m]
    angle_deg: float     # inclination from vertical      [deg]
    roughness: float     # absolute wall roughness        [m]

    @property
    def length(self) -> float:
        """Measured length along the pipe [m]."""
        vertical = self.top_elev - self.bot_elev
        return vertical / math.cos(math.radians(self.angle_deg))


@dataclass
class WellGeometry:
    name: str
    cellar_elev: float          # elevation of the cellar / reference [m]
    segments: List[Segment]

    @classmethod
    def from_row(cls, name: str, values: List[float]) -> "WellGeometry":
        """Parse the flat input row described in the project brief.

        Layout::

            cellar_elev  n_seg  [bot_elev  ID  angle  roughness] * n_seg

        The top of the first section is the cellar; the top of every
        following section is the bottom of the previous one.
        """
        cellar = float(values[0])
        n_seg = int(values[1])
        segments: List[Segment] = []
        top = cellar
        idx = 2
        for _ in range(n_seg):
            bot = float(values[idx])
            dia = float(values[idx + 1])
            ang = float(values[idx + 2])
            rough = float(values[idx + 3])
            segments.append(Segment(top, bot, dia, ang, rough))
            top = bot
            idx += 4
        return cls(name=name, cellar_elev=cellar, segments=segments)


@dataclass
class Feedzone:
    elevation: float     # feedzone elevation       [m]
    pressure: float      # reservoir pressure        [bara]
    PI: Optional[float] = None         # linear productivity index [(kg/s)/bar]
    enthalpy: Optional[float] = None   # produced fluid enthalpy [kJ/kg]
    PI_prime: Optional[float] = None   # intrinsic PI" (see PI_prime_unit)
    PI_prime_unit: str = "english"     # "english" (kph.cuft.cp)/(lb.psia) or "m3"

    def __post_init__(self):
        if self.PI is None and self.PI_prime is None:
            raise ValueError(
                "Feedzone needs either PI [(kg/s)/bar] or PI_prime (PI\").")

    def effective_PI(self, P_flowing: float) -> float:
        """Linear PI [(kg/s)/bar] at the current flowing pressure [bara].

        A directly-supplied ``PI`` is returned unchanged.  A ``PI_prime`` (the
        Excel "PI\"") is converted to a linear PI at the flowing wellbore
        conditions via :mod:`pi_converter`; because the mobility blend depends
        on the flowing pressure, the effective PI then varies with drawdown.
        """
        if self.PI is not None:
            return self.PI
        h = (self.enthalpy if self.enthalpy is not None
             else saturated_steam_enthalpy(self.pressure))
        return pi_converter.effective_pi_si(self.pressure, h, P_flowing,
                                            self.PI_prime, self.PI_prime_unit)


@dataclass
class FeedzoneSet:
    name: str
    feedzones: List[Feedzone]

    @classmethod
    def from_row(cls, name: str, values: List[float],
                 PI_default: float) -> "FeedzoneSet":
        """Parse the feedzone input row.

        Layout::

            n_fz  [elevation  pressure_bara  (PI_kg_s_bar)] * n_fz

        ``PI`` is optional in the row; when missing ``PI_default``
        (in (kg/s)/bar) is used.
        """
        n_fz = int(values[0])
        fzs: List[Feedzone] = []
        idx = 1
        # Detect whether a PI column is present per feedzone.
        remaining = len(values) - 1
        per_fz = remaining // n_fz if n_fz else 0
        has_PI = per_fz >= 3
        for _ in range(n_fz):
            elev = float(values[idx])
            p_bara = float(values[idx + 1])
            if has_PI:
                pi_bar = float(values[idx + 2])
                idx += 3
            else:
                pi_bar = PI_default
                idx += 2
            fzs.append(Feedzone(elevation=elev,
                                 pressure=p_bara,
                                 PI=pi_bar))
        return cls(name=name, feedzones=fzs)


# ----------------------------------------------------------------------------
# Fluid properties (IAPWS-IF97)
# ----------------------------------------------------------------------------
@dataclass
class FluidState:
    P: float        # pressure       [bara]
    h: float        # enthalpy       [kJ/kg]
    T: float        # temperature    [degC]
    rho: float      # density        [kg/m3]
    x: float        # steam quality  [-]
    mu: float       # dyn. viscosity [Pa.s]


class FluidStateOutOfRange(ValueError):
    """Raised when (P, h) falls outside the IF97 formulation's valid envelope.

    This is not a normal operating state — it only arises in the unphysical,
    near-choked transients the solver probes at extreme drawdown (very high PI
    / large mdot through a small bore, where the kinetic-energy term drives the
    enthalpy beyond the steam-table limits).  ``integrate`` catches it and
    flags the well as 'died' rather than letting the run crash.
    """


def fluid_state(P: float, h: float) -> FluidState:
    """Thermodynamic + transport state from pressure [bara] and enthalpy [kJ/kg].

    Uses the CoolProp IF97 backend (C++ implementation of IAPWS-IF97) for speed.
    Viscosity is undefined inside the two-phase dome, so it is reconstructed from
    saturated-phase values using the McAdams mass-weighted correlation.
    Saturated-phase viscosities are looked up via _sat_visc(), which is LRU-cached.

    Raises ``FluidStateOutOfRange`` (a ValueError) if the state lies outside the
    IF97 envelope, so callers can treat it as a flow that cannot be represented.
    """
    P_Pa  = max(P, P_FLOOR) * 1.0e5   # bara → Pa
    h_Jkg = h * 1.0e3                  # kJ/kg → J/kg

    try:
        _AS.update(CP.HmassP_INPUTS, h_Jkg, P_Pa)
        T     = _AS.T() - 273.15
        rho   = _AS.rhomass()
        phase = _AS.phase()

        if phase == CP.iphase_twophase:
            x_val  = float(_AS.Q())
            P_Pa_r = int(round(P_Pa))  # stable int cache key (~1 Pa resolution)
            mu_f, mu_g = _sat_visc(P_Pa_r)
            mu = 1.0 / (x_val / mu_g + (1.0 - x_val) / mu_f)
        elif phase in (CP.iphase_gas, CP.iphase_supercritical_gas):
            x_val = 1.0
            mu    = _AS.viscosity()
        else:                          # liquid, supercritical liquid, supercritical
            x_val = 0.0
            mu    = _AS.viscosity()
    except ValueError as exc:
        raise FluidStateOutOfRange(
            f"IF97 state undefined at P={P:.4g} bara, h={h:.4g} kJ/kg"
        ) from exc

    return FluidState(P=P, h=h, T=T, rho=rho, x=x_val, mu=mu)


def saturated_steam_enthalpy(P: float) -> float:
    """Saturated dry-steam enthalpy h_g at pressure P [bara], returned in kJ/kg."""
    _AS_sat.update(CP.PQ_INPUTS, P * 1.0e5, 1.0)
    return _AS_sat.hmass() / 1.0e3


# ----------------------------------------------------------------------------
# Friction factor correlations
# ----------------------------------------------------------------------------
def colebrook_friction(Re: float, rel_rough: float) -> float:
    """Darcy friction factor from the implicit Colebrook-White equation.

        1/sqrt(f) = -2 log10( (eps/D)/3.7 + 2.51 / (Re sqrt(f)) )

    Solved by fixed-point iteration, seeded with the explicit Haaland
    approximation.  Falls back to the laminar law for low Reynolds numbers.
    """
    if Re < 1.0:
        return 0.0
    if Re < 2300.0:
        return 64.0 / Re

    # Haaland explicit initial guess
    inv_sqrt_f = -1.8 * math.log10((rel_rough / 3.7) ** 1.11 + 6.9 / Re)
    f = 1.0 / inv_sqrt_f ** 2

    for _ in range(50):
        rhs = -2.0 * math.log10(rel_rough / 3.7 + 2.51 / (Re * math.sqrt(f)))
        f_new = 1.0 / rhs ** 2
        if abs(f_new - f) < 1.0e-10:
            f = f_new
            break
        f = f_new
    return f


def blasius_friction(Re: float, rel_rough: float) -> float:  # noqa: ARG001
    """Darcy friction factor from the Blasius correlation.

        f = 64 / Re              (Re < 2300, laminar)
        f = 0.316 / Re^0.25     (Re >= 2300, turbulent — Blasius smooth-pipe)

    Roughness is ignored; Blasius is a smooth-pipe approximation only.
    Used by some geothermal simulators (e.g. Geoflow) as an alternative
    to Colebrook-White.
    """
    if Re < 1.0:
        return 0.0
    if Re < 2300.0:
        return 64.0 / Re
    return 0.316 / Re ** 0.25


# Map name → function for use in WellboreModel
_FRICTION_MODELS = {
    "colebrook": colebrook_friction,
    "blasius":   blasius_friction,
}


# ----------------------------------------------------------------------------
# Profile container
# ----------------------------------------------------------------------------
@dataclass
class ProfilePoint:
    md: float          # measured depth from cellar [m]
    elevation: float   # elevation                   [m]
    P: float           # pressure                    [bara]
    T: float           # temperature                 [degC]
    h: float           # enthalpy                    [kJ/kg]
    x: float           # steam quality               [-]
    rho: float         # mixture density             [kg/m3]
    v: float           # mixture velocity            [m/s]
    mdot: float        # mass rate at this depth     [kg/s]


@dataclass
class WellboreResult:
    profile: List[ProfilePoint] = field(default_factory=list)
    mdot: float = 0.0
    Pwf: float = 0.0
    WHP: float = 0.0
    WHT: float = 0.0
    converged: bool = False
    died: bool = False


# ----------------------------------------------------------------------------
# Core wellbore model
# ----------------------------------------------------------------------------
class WellboreModel:
    def __init__(self, geometry: WellGeometry, feedzones: FeedzoneSet,
                 dz_target: float = 3.0,
                 friction_model: str = "colebrook"):
        """
        friction_model : "colebrook" (default) or "blasius"
            Selects the Darcy friction factor correlation used throughout the
            pressure-gradient calculation.
        """
        self.geom = geometry
        self.fzset = feedzones
        self.dz_target = dz_target
        self.friction_model = friction_model

        if friction_model not in _FRICTION_MODELS:
            raise ValueError(
                f"Unknown friction_model {friction_model!r}. "
                f"Choose from: {list(_FRICTION_MODELS)}"
            )
        self._friction_fn = _FRICTION_MODELS[friction_model]

        # Deepest feedzone drives the bottomhole boundary condition.
        self.fz_deep = min(self.fzset.feedzones, key=lambda f: f.elevation)
        if self.fz_deep.enthalpy is None:
            # Deepest feedzone produces saturated steam at reservoir pressure.
            self.fz_deep.enthalpy = saturated_steam_enthalpy(self.fz_deep.pressure)

        self._build_nodes()

    # -- discretisation ------------------------------------------------------
    def _build_nodes(self) -> None:
        """Discretise the well into ~dz_target measured-length sub-segments.

        Feedzone elevations (except the deepest) are forced to coincide with
        sub-segment tops.  That way each feedzone mixing event lands exactly on
        a node boundary — no sub-segment ever straddles a feedzone, so the
        pre-mix and post-mix mass rates are each used over their correct spans.

        Nodes are ordered from the bottom (deepest feedzone) up to the cellar.
        """
        nodes: List[dict] = []
        bottom_elev = self.fz_deep.elevation

        # Shallow feedzone elevations — each must be the top of a sub-segment.
        fz_splits = sorted(
            {fz.elevation for fz in self.fzset.feedzones if fz is not self.fz_deep},
            reverse=True,
        )

        for seg in self.geom.segments:
            top = min(seg.top_elev, self.geom.cellar_elev)
            bot = max(seg.bot_elev, bottom_elev)
            if bot >= top:
                continue
            cos_t = math.cos(math.radians(seg.angle_deg))

            # Feedzone elevations strictly inside this segment, descending.
            # They become interval boundaries so each feedzone is at e_top of
            # the first sub-segment built for that interval.
            inner = [e for e in fz_splits if bot < e < top]
            boundaries = [top] + inner + [bot]

            for k in range(len(boundaries) - 1):
                i_top = boundaries[k]
                i_bot = boundaries[k + 1]
                vspan = i_top - i_bot           # vertical span of interval [m]
                if vspan <= 0:
                    continue
                # Discretise along the borehole (measured depth): split into
                # n_sub steps of ~dz_target MEASURED length.  Each step's
                # vertical drop is dvert = md_step * cos(theta), which is what
                # the gravity gradient rho*g*cos(theta) integrates over.
                md_span = vspan / cos_t         # measured length of interval [m]
                n_sub   = max(1, int(math.ceil(md_span / self.dz_target)))
                dvert   = vspan / n_sub         # vertical height of each MD step
                for i in range(n_sub):
                    e_top = i_top - i * dvert
                    e_bot = i_top - (i + 1) * dvert
                    nodes.append(dict(e_top=e_top, e_bot=e_bot,
                                      dia=seg.diameter, ang=seg.angle_deg,
                                      rough=seg.roughness, cos_t=cos_t))

            if bot <= bottom_elev:
                break

        # Order sub-segments from bottom up.
        nodes.sort(key=lambda n: n["e_bot"])
        self.subsegs = nodes

    # -- single-step pressure gradient --------------------------------------
    def _gradient(self, state: FluidState, mdot: float, dia: float,
                  angle_deg: float, roughness: float) -> Tuple[float, float, float]:
        """Pressure gradient dP/dL [bara/m] along the pipe (positive downwards).

        Returns (dPdL, velocity, friction_factor).
        Uses the friction correlation selected at construction time.
        """
        area = math.pi * dia ** 2 / 4.0
        v = mdot / (state.rho * area)
        Re = state.rho * v * dia / state.mu
        f = self._friction_fn(Re, roughness / dia)
        cos_t = math.cos(math.radians(angle_deg))

        # Gradients are per unit MEASURED length (dP/dL_MD).  The cos(theta)
        # on gravity makes it act over the vertical drop only; friction has no
        # cos and so acts over the full measured length.
        grad_grav = state.rho * (G / GC) * cos_t
        grad_fric = f * state.rho * v ** 2 / (2.0 * GC * dia)
        return (grad_grav + grad_fric) / BAR, v, f  # Pa/m -> bara/m

    # -- integrate one mass rate up the well --------------------------------
    def integrate(self, Pwf: float, _build_profile: bool = True) -> WellboreResult:
        """March the conservation equations from the deepest feedzone up to
        the cellar for a given flowing bottomhole pressure ``Pwf``.

        Mass entering from each feedzone is added (and its enthalpy mixed in)
        as that feedzone depth is crossed.

        _build_profile=False skips ProfilePoint allocation; used internally
        by solve_for_WHP() to speed up iteration calls.
        """
        res = WellboreResult(Pwf=Pwf)

        # Mass produced by the deepest feedzone.
        mdot = max(self.fz_deep.effective_PI(Pwf)
                   * (self.fz_deep.pressure - Pwf), 0.0)
        h = self.fz_deep.enthalpy

        # Shallower feedzones, keyed by elevation for inflow mixing.
        shallow = sorted((f for f in self.fzset.feedzones
                          if f is not self.fz_deep),
                         key=lambda f: f.elevation)

        P = Pwf
        # MD at bottom: measured depth along the pipe from cellar (cellar=0 MD)
        md = sum((sub["e_top"] - sub["e_bot"]) / sub["cos_t"] for sub in self.subsegs)

        # Compute state once at the bottom; carry it forward to avoid a
        # redundant fluid_state() call at the start of every sub-segment.
        st_lo = fluid_state(P, h)

        if _build_profile:
            area0 = math.pi * self.subsegs[0]["dia"] ** 2 / 4.0
            res.profile.append(ProfilePoint(
                md=md, elevation=self.fz_deep.elevation, P=P,
                T=st_lo.T, h=h, x=st_lo.x, rho=st_lo.rho,
                v=mdot / (st_lo.rho * area0), mdot=mdot))

        n_segs = len(self.subsegs)
        # Pre-bound so the FluidStateOutOfRange handler always has a valid
        # node to report, even if the first sub-segment is the one that fails.
        elev = self.fz_deep.elevation
        area = math.pi * self.subsegs[0]["dia"] ** 2 / 4.0
        try:
            for k, sub in enumerate(self.subsegs):
                dvert = sub["e_top"] - sub["e_bot"]
                dL    = dvert / sub["cos_t"]
                area  = math.pi * sub["dia"] ** 2 / 4.0
                mass_flux = mdot / area   # G = ρv = mdot/A  [kg/(m²·s)], constant between feedzones

                # Predictor step — captures v_lo for KE correction.
                grad_lo, v_lo, _ = self._gradient(st_lo, mdot, sub["dia"],
                                                  sub["ang"], sub["rough"])
                P_pred = P - grad_lo * dL

                # Energy equation: gravity term, then KE correction using predicted
                # upper-node density.  Full form: h_up = h_lo - g·Δz - (v_up²-v_lo²)/2
                h_up  = h - G * dvert / (J * 1.0e3)          # gravity term [kJ/kg]
                st_up = fluid_state(max(P_pred, P_FLOOR), h_up)
                v_up  = mdot / (st_up.rho * area)
                # KE correction skipped when P_pred hits the floor: density is
                # floor-limited there and v_up becomes unrealistically large.
                if P_pred > P_FLOOR:
                    h_up -= (v_up ** 2 - v_lo ** 2) / (2.0 * 1.0e3)  # KE [kJ/kg]
                    st_up = fluid_state(P_pred, h_up)   # recompute with corrected h

                # Corrector gradient.
                grad_up, _, _ = self._gradient(st_up, mdot, sub["dia"],
                                               sub["ang"], sub["rough"])
                grad = 0.5 * (grad_lo + grad_up)

                # Acceleration pressure drop: G²·Δ(1/ρ) [Pa → bara]
                # Derived from ∫d(ρv²) = G²·(1/ρ_up − 1/ρ_lo); positive = pressure loss.
                acc = mass_flux ** 2 * (1.0 / st_up.rho - 1.0 / st_lo.rho) / BAR

                P   = P - grad * dL - acc
                h   = h_up
                md -= dL                 # MD decreases going up
                elev = sub["e_top"]

                # The well "dies" if friction + gravity exhaust the pressure.
                if P <= P_FLOOR:
                    P = P_FLOOR
                    res.died = True
                    st_lo = fluid_state(P, h)
                    if _build_profile:
                        res.profile.append(ProfilePoint(
                            md=md, elevation=elev, P=P, T=st_lo.T, h=h,
                            x=st_lo.x, rho=st_lo.rho,
                            v=mdot / (st_lo.rho * area), mdot=mdot))
                    break

                # Mix in any feedzone located at (or just crossed at) this node.
                for fz in shallow:
                    if (sub["e_bot"] <= fz.elevation <= sub["e_top"]
                            and not getattr(fz, "_mixed", False)):
                        q = max(fz.effective_PI(P) * (fz.pressure - P), 0.0)
                        h_fz = (fz.enthalpy if fz.enthalpy is not None
                                else saturated_steam_enthalpy(fz.pressure))
                        if mdot + q > 0:
                            h = (mdot * h + q * h_fz) / (mdot + q)
                        mdot += q
                        fz._mixed = True

                # Carry st_lo forward — avoids recomputing at the start of the
                # next sub-segment (same P and h, so the result would be identical).
                st_lo = fluid_state(max(P, P_FLOOR), h)

                # Diameter-change enthalpy correction: when the next sub-segment
                # has a different pipe ID, KE converts to/from enthalpy at the
                # area change.  Full energy balance: h + v²/2 = const.
                # Expansion (going up into wider pipe): v decreases → h increases.
                # Contraction: v increases → h decreases.
                if k + 1 < n_segs and self.subsegs[k + 1]["dia"] != sub["dia"]:
                    area_next = math.pi * self.subsegs[k + 1]["dia"] ** 2 / 4.0
                    v_cur  = mdot / (st_lo.rho * area)
                    v_next = mdot / (st_lo.rho * area_next)
                    h     += (v_cur ** 2 - v_next ** 2) / (2.0 * 1.0e3)  # [kJ/kg]
                    st_lo  = fluid_state(max(P, P_FLOOR), h)

                if _build_profile:
                    res.profile.append(ProfilePoint(
                        md=md, elevation=elev, P=P, T=st_lo.T, h=h,
                        x=st_lo.x, rho=st_lo.rho,
                        v=mdot / (st_lo.rho * area), mdot=mdot))
        except FluidStateOutOfRange:
            # The flow entered a regime the steam tables can't represent
            # (near-choked: enormous velocity at very high mdot).  Such a well
            # cannot physically deliver this rate, so treat it as dead at the
            # last valid node — this hands the solver a finite, low WHP and it
            # keeps bracketing instead of crashing.  st_lo holds the last good
            # state; P/h/mdot are from the last completed sub-segment.
            res.died = True
            P = P_FLOOR
            if _build_profile:
                res.profile.append(ProfilePoint(
                    md=md, elevation=elev, P=P, T=st_lo.T, h=h,
                    x=st_lo.x, rho=st_lo.rho,
                    v=mdot / (st_lo.rho * area), mdot=mdot))

        # Reset mixing flags so the model can be re-run.
        for fz in shallow:
            if hasattr(fz, "_mixed"):
                del fz._mixed

        res.mdot = mdot
        res.WHP  = P
        res.WHT  = st_lo.T
        return res

    # -- outer loop: match a target wellhead pressure -----------------------
    def solve_for_WHP(self, WHP_target: float, tol: float = 0.005,
                      max_iter: int = 100) -> WellboreResult:
        """Iterate on the downhole pressure ``Pwf`` until the integrated
        wellhead pressure matches ``WHP_target`` [bara] to within ``tol``
        (default 0.005 bara), using a bisection/secant hybrid.

        WHP increases monotonically with Pwf, so the root is well behaved.

        Speed strategy
        --------------
        * Bracket found with just 2 integrate() calls (near-static and
          near-maximum-drawdown) instead of a 12-point linear scan.
        * All iteration calls use an internal coarse model (dz_target=15 m,
          ~5× fewer sub-segments) to reduce IAPWS97 evaluations per call.
        * Only the final profile integration uses the fine model (self).
        """
        Pres = self.fz_deep.pressure

        # Coarser discretisation for fast iteration.
        _coarse = WellboreModel(self.geom, self.fzset, dz_target=15.0,
                                friction_model=self.friction_model)

        def whp_error(Pwf: float) -> float:
            return _coarse.integrate(Pwf, _build_profile=False).WHP - WHP_target

        # --- Two-call bracket -------------------------------------------
        hi_Pwf = 0.9999 * Pres
        f_hi   = whp_error(hi_Pwf)
        if f_hi < 0:
            # Even at the smallest drawdown the well cannot reach the target.
            r = _coarse.integrate(hi_Pwf)
            r.converged = False
            return r

        lo_Pwf = max(P_FLOOR * 2.0, 0.01 * Pres)
        f_lo   = whp_error(lo_Pwf)
        if f_lo >= 0:
            # WHP never drops to target even at maximum drawdown.
            r = _coarse.integrate(lo_Pwf)
            r.converged = False
            return r

        a, fa = lo_Pwf, f_lo   # fa < 0
        b, fb = hi_Pwf, f_hi   # fb > 0

        # --- Phase 1: coarse bisection/secant to loose tolerance -----------
        coarse_tol = max(tol * 10.0, 0.01)
        Pwf_c = b
        for _ in range(max_iter):
            c = b - fb * (b - a) / (fb - fa)   # secant step
            if not (a < c < b):
                c = 0.5 * (a + b)              # fallback to bisection
            fc = whp_error(c)
            Pwf_c = c
            if abs(fc) < coarse_tol:
                break
            if fc < 0:
                a, fa = c, fc
            else:
                b, fb = c, fc

        # --- Phase 2: fine-model secant refinement for accuracy ----------
        def fine_err(Pwf: float) -> float:
            return self.integrate(Pwf, _build_profile=False).WHP - WHP_target

        p0 = Pwf_c
        f0 = fine_err(p0)
        converged = abs(f0) <= tol
        Pwf_f = p0

        if not converged:
            # Perturb in the correcting direction to seed the secant method.
            p1 = Pwf_c + (0.1 if f0 < 0 else -0.1)
            p1 = max(P_FLOOR * 2.0, min(0.9999 * Pres, p1))
            f1 = fine_err(p1)
            Pwf_f = p1
            for _ in range(max_iter):
                if abs(f1 - f0) < 1.0e-12:
                    break
                p_new = p1 - f1 * (p1 - p0) / (f1 - f0)
                p_new = max(P_FLOOR * 2.0, min(0.9999 * Pres, p_new))
                f_new = fine_err(p_new)
                p0, f0 = p1, f1
                p1, f1 = p_new, f_new
                Pwf_f  = p_new
                if abs(f_new) <= tol:
                    converged = True
                    break

        # --- Final integration with full profile -------------------------
        result = self.integrate(Pwf_f)
        result.converged = converged
        return result
