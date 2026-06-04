"""
Steady-state geothermal wellbore model.

The model solves the steady-state conservation of mass and energy for a
geothermal well producing from one or more feedzones, and returns the
pressure / temperature profile from the reservoir (deepest feedzone) up to
the wellhead, together with the produced mass rate and the wellhead pressure
(WHP).

Physics
-------
Momentum (pressure gradient), with the acceleration term neglected:

    dP/dz = rho_m * (g/gc) * cos(theta)  +  rho_m * f * v_m^2 / (2 * gc * D)

    z      : depth, positive downwards   [m]
    rho_m  : homogeneous mixture density [kg/m3]
    theta  : inclination from vertical    [rad]   (0 = vertical)
    f      : Darcy friction factor (Colebrook)
    v_m    : mixture velocity             [m/s]
    D      : inner diameter               [m]
    g/gc   : = g = 9.80665 in SI units (gc = 1)

Energy (per unit mass), neglecting kinetic energy, heat loss q and work w:

    h2 = h1 - (Z2 - Z1) * g / J - (V2^2 - V1^2)/(2 g J) - q + w/J

    In SI units J = 1, so with KE, q, w neglected:

    h2 = h1 - g * (Z2 - Z1)            (Z = elevation, positive upwards)

Mass inflow from reservoir to wellbore at a feedzone (linear / PI model):

    Q = PI * (Pres - Pwf)

Water / steam properties come from the IAPWS-IF97 formulation (``iapws``),
with CoolProp available as an optional cross-check.

All quantities are SI (metric): pressure in Pa (reported in bar a),
temperature in K (reported in degC), enthalpy in J/kg, length in m,
mass rate in kg/s.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import List, Optional, Tuple

from iapws import IAPWS97

# ----------------------------------------------------------------------------
# Physical constants (SI)
# ----------------------------------------------------------------------------
G = 9.80665          # gravitational acceleration [m/s2]
GC = 1.0             # unit-conversion constant (1 in SI)
J = 1.0              # mechanical equivalent of heat (1 in SI)
BAR = 1.0e5          # 1 bar in Pa
P_FLOOR = 1.0e4      # lowest pressure the integrator will report [Pa] (0.1 bar)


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
    pressure: float      # reservoir pressure        [Pa]
    PI: float            # productivity index        [(kg/s)/Pa]
    enthalpy: Optional[float] = None   # produced fluid enthalpy [J/kg]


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
                                 pressure=p_bara * BAR,
                                 PI=pi_bar / BAR))   # (kg/s)/bar -> (kg/s)/Pa
        return cls(name=name, feedzones=fzs)


# ----------------------------------------------------------------------------
# Fluid properties (IAPWS-IF97)
# ----------------------------------------------------------------------------
@dataclass
class FluidState:
    P: float        # pressure       [Pa]
    h: float        # enthalpy       [J/kg]
    T: float        # temperature    [K]
    rho: float      # density        [kg/m3]
    x: float        # steam quality  [-]
    mu: float       # dyn. viscosity [Pa.s]


def fluid_state(P: float, h: float) -> FluidState:
    """Thermodynamic + transport state from pressure [Pa] and enthalpy [J/kg].

    The homogeneous (no-slip) mixture density returned by IAPWS-IF97 for a
    two-phase (P, h) point is ``rho = 1 / (x*vg + (1-x)*vf)`` which is exactly
    what the homogeneous flow model needs.  Viscosity is undefined inside the
    two-phase dome, so it is reconstructed from the saturated-phase values
    using the McAdams mass-weighted correlation.
    """
    P_MPa = max(P, P_FLOOR) / 1.0e6
    h_kJ = h / 1.0e3
    st = IAPWS97(P=P_MPa, h=h_kJ)
    x = st.x
    rho = st.rho

    if x <= 0.0:                       # compressed / saturated liquid
        mu = st.mu if st.mu else IAPWS97(P=P_MPa, x=0).mu
    elif x >= 1.0:                     # saturated / superheated vapour
        mu = st.mu if st.mu else IAPWS97(P=P_MPa, x=1).mu
    else:                              # two-phase: combine by quality
        mu_f = IAPWS97(P=P_MPa, x=0).mu
        mu_g = IAPWS97(P=P_MPa, x=1).mu
        # McAdams (mass-weighted reciprocal) homogeneous viscosity
        mu = 1.0 / (x / mu_g + (1.0 - x) / mu_f)

    return FluidState(P=P, h=h, T=st.T, rho=rho, x=x, mu=mu)


def saturated_steam_enthalpy(P: float) -> float:
    """Saturated dry-steam enthalpy h_g at pressure P [Pa], returned in J/kg."""
    return IAPWS97(P=P / 1.0e6, x=1).h * 1.0e3


# ----------------------------------------------------------------------------
# Friction factor (Colebrook-White)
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


# ----------------------------------------------------------------------------
# Profile container
# ----------------------------------------------------------------------------
@dataclass
class ProfilePoint:
    md: float          # measured depth from cellar [m]
    elevation: float   # elevation                   [m]
    P: float           # pressure                    [Pa]
    T: float           # temperature                 [K]
    h: float           # enthalpy                    [J/kg]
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
                 dz_target: float = 3.0):
        self.geom = geometry
        self.fzset = feedzones
        self.dz_target = dz_target

        # Deepest feedzone drives the bottomhole boundary condition.
        self.fz_deep = min(self.fzset.feedzones, key=lambda f: f.elevation)
        if self.fz_deep.enthalpy is None:
            # Deepest feedzone produces saturated steam at reservoir pressure.
            self.fz_deep.enthalpy = saturated_steam_enthalpy(self.fz_deep.pressure)

        self._build_nodes()

    # -- discretisation ------------------------------------------------------
    def _build_nodes(self) -> None:
        """Discretise the well into ~dz_target measured-length sub-segments.

        Nodes are ordered from the bottom (deepest feedzone) up to the cellar.
        Each node carries its measured depth, elevation, diameter, angle and
        roughness.
        """
        nodes: List[dict] = []
        bottom_elev = self.fz_deep.elevation

        # Build downward list of (elevation, geometry) breakpoints, then keep
        # only the part at or below the cellar and above the deepest feedzone.
        for seg in self.geom.segments:
            top = min(seg.top_elev, self.geom.cellar_elev)
            bot = max(seg.bot_elev, bottom_elev)
            if bot >= top:
                continue
            cos_t = math.cos(math.radians(seg.angle_deg))
            vspan = top - bot
            n_sub = max(1, int(math.ceil(vspan / (self.dz_target * cos_t))))
            dvert = vspan / n_sub
            for i in range(n_sub):
                e_top = top - i * dvert
                e_bot = top - (i + 1) * dvert
                nodes.append(dict(e_top=e_top, e_bot=e_bot,
                                  dia=seg.diameter, ang=seg.angle_deg,
                                  rough=seg.roughness, cos_t=cos_t))
            if bot <= bottom_elev:
                break

        # Order sub-segments from bottom up.
        nodes.sort(key=lambda n: n["e_bot"])
        self.subsegs = nodes

    # -- single-step pressure gradient --------------------------------------
    @staticmethod
    def _gradient(state: FluidState, mdot: float, dia: float,
                  angle_deg: float, roughness: float) -> Tuple[float, float, float]:
        """Pressure gradient dP/dL [Pa/m] along the pipe (positive downwards).

        Returns (dPdL, velocity, friction_factor).
        """
        area = math.pi * dia ** 2 / 4.0
        v = mdot / (state.rho * area)
        Re = state.rho * v * dia / state.mu
        f = colebrook_friction(Re, roughness / dia)
        cos_t = math.cos(math.radians(angle_deg))

        grad_grav = state.rho * (G / GC) * cos_t
        grad_fric = f * state.rho * v ** 2 / (2.0 * GC * dia)
        return grad_grav + grad_fric, v, f

    # -- integrate one mass rate up the well --------------------------------
    def integrate(self, Pwf: float) -> WellboreResult:
        """March the conservation equations from the deepest feedzone up to
        the cellar for a given flowing bottomhole pressure ``Pwf``.

        Mass entering from each feedzone is added (and its enthalpy mixed in)
        as that feedzone depth is crossed.
        """
        res = WellboreResult(Pwf=Pwf)

        # Mass produced by the deepest feedzone.
        mdot = max(self.fz_deep.PI * (self.fz_deep.pressure - Pwf), 0.0)
        h = self.fz_deep.enthalpy

        # Shallower feedzones, keyed by elevation for inflow mixing.
        shallow = sorted((f for f in self.fzset.feedzones
                          if f is not self.fz_deep),
                         key=lambda f: f.elevation)

        P = Pwf
        md = self.geom.cellar_elev - self.fz_deep.elevation  # MD at bottom

        st = fluid_state(P, h)
        area0 = math.pi * self.subsegs[0]["dia"] ** 2 / 4.0
        res.profile.append(ProfilePoint(
            md=md, elevation=self.fz_deep.elevation, P=P, T=st.T, h=h,
            x=st.x, rho=st.rho, v=mdot / (st.rho * area0), mdot=mdot))

        for sub in self.subsegs:
            dvert = sub["e_top"] - sub["e_bot"]
            dL = dvert / sub["cos_t"]

            # State at the lower node.
            st_lo = fluid_state(P, h)

            # Energy equation: enthalpy at the upper node (gain in potential
            # energy is taken from enthalpy).  KE, heat loss, work neglected.
            h_up = h - G * dvert / J

            # Predictor-corrector for pressure (average the gradient between
            # the lower node and the predicted upper node).
            grad_lo, _, _ = self._gradient(st_lo, mdot, sub["dia"],
                                           sub["ang"], sub["rough"])
            P_pred = P - grad_lo * dL
            st_up = fluid_state(max(P_pred, 1.0e4), h_up)
            grad_up, v_up, f_up = self._gradient(st_up, mdot, sub["dia"],
                                                 sub["ang"], sub["rough"])
            grad = 0.5 * (grad_lo + grad_up)

            P = P - grad * dL
            h = h_up
            md -= dvert / sub["cos_t"]  # MD decreases going up

            elev = sub["e_top"]

            # The well "dies" if friction + gravity exhaust the pressure.
            # Stop the march and flag it so the outer solver sees a low WHP.
            if P <= P_FLOOR:
                P = P_FLOOR
                res.died = True
                st = fluid_state(P, h)
                area = math.pi * sub["dia"] ** 2 / 4.0
                res.profile.append(ProfilePoint(
                    md=md, elevation=elev, P=P, T=st.T, h=h, x=st.x,
                    rho=st.rho, v=mdot / (st.rho * area), mdot=mdot))
                break

            # Mix in any feedzone located at (or just crossed at) this node.
            for fz in shallow:
                if (sub["e_bot"] <= fz.elevation <= sub["e_top"]
                        and not getattr(fz, "_mixed", False)):
                    q = max(fz.PI * (fz.pressure - P), 0.0)
                    h_fz = (fz.enthalpy if fz.enthalpy is not None
                            else saturated_steam_enthalpy(fz.pressure))
                    if mdot + q > 0:
                        h = (mdot * h + q * h_fz) / (mdot + q)
                    mdot += q
                    fz._mixed = True

            st = fluid_state(max(P, 1.0e4), h)
            area = math.pi * sub["dia"] ** 2 / 4.0
            res.profile.append(ProfilePoint(
                md=md, elevation=elev, P=P, T=st.T, h=h, x=st.x,
                rho=st.rho, v=mdot / (st.rho * area), mdot=mdot))

        # reset mixing flags so the model can be re-run
        for fz in shallow:
            if hasattr(fz, "_mixed"):
                del fz._mixed

        top = res.profile[-1]
        res.mdot = top.mdot
        res.WHP = top.P
        res.WHT = top.T
        return res

    # -- outer loop: match a target wellhead pressure -----------------------
    def solve_for_WHP(self, WHP_target: float, tol: float = 0.001 * BAR,
                      max_iter: int = 100) -> WellboreResult:
        """Iterate on the downhole pressure ``Pwf`` until the integrated
        wellhead pressure matches ``WHP_target`` to within ``tol`` (default
        0.001 bar), using the secant method.

        WHP increases monotonically with Pwf (a higher Pwf means a smaller
        drawdown, a lower mass rate and therefore less friction), so the root
        is well behaved.
        """
        Pres = self.fz_deep.pressure
        self._last_result: Optional[WellboreResult] = None

        def whp_error(Pwf: float) -> float:
            r = self.integrate(Pwf)
            self._last_result = r
            return r.WHP - WHP_target

        # 1) Scan Pwf downward to bracket the sign change of (WHP - target).
        #    WHP rises monotonically with Pwf, so we look for the interval
        #    where the integrated WHP crosses the target.
        hi = 0.9999 * Pres
        f_hi = whp_error(hi)
        if f_hi < 0:
            # Even at the smallest drawdown the well cannot reach the target.
            r = self._last_result
            r.converged = False
            return r

        lo = hi
        f_lo = f_hi
        bracket = None
        for frac in [0.95, 0.9, 0.85, 0.8, 0.7, 0.6, 0.5,
                     0.4, 0.3, 0.2, 0.1, 0.05]:
            cand = frac * Pres
            f_cand = whp_error(cand)
            if f_cand < 0:
                bracket = (cand, lo, f_cand, f_lo)
                break
            lo, f_lo = cand, f_cand
        if bracket is None:
            # Target below the deepest scan point: well flows freely.
            r = self._last_result
            r.converged = False
            return r

        a, b, fa, fb = bracket   # fa < 0 < fb, a < b

        # 2) Bisection / secant refinement to the requested tolerance.
        result = self._last_result
        for _ in range(max_iter):
            # secant step, safeguarded to stay inside the bracket
            c = b - fb * (b - a) / (fb - fa)
            if not (a < c < b):
                c = 0.5 * (a + b)
            fc = whp_error(c)
            result = self._last_result
            if abs(fc) < tol:
                result.converged = True
                break
            if fc < 0:
                a, fa = c, fc
            else:
                b, fb = c, fc

        return result
