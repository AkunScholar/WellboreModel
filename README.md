# WellboreModel

Steady-state geothermal **wellbore model** in Python.

It solves the steady-state conservation of **mass** and **energy** for a well
producing from one or more feedzones, and returns the **pressure** and
**temperature** profile from the reservoir (deepest feedzone) up to the
**wellhead**, together with the produced **mass rate** and the **wellhead
pressure (WHP)**.

Public quantities are in practical metric units: pressure in **bara**,
temperature in **°C**, enthalpy in **kJ/kg**, length in **m**, mass rate in
**kg/s**, productivity index in **(kg/s)/bar**.

---

## Physics

### 1. Momentum — pressure gradient

```
dP/dz = rho_m*g*cos(theta)  +  f*rho_m*v_m^2/(2*D)  +  d(rho_m*v_m^2)/dz
        \________________/     \____________________/   \_______________/
         gravity (hydrostatic)    friction (Darcy)        acceleration
```

* `z` — depth, positive downwards [m]
* `rho_m` — homogeneous (no-slip) mixture density [kg/m³]
* `theta` — inclination **from vertical** [rad] (0 = vertical → `cos θ = 1`)
* `f` — Darcy friction factor (**Colebrook–White** by default, **Blasius**
  optional)
* `v_m` — mixture velocity `= mdot / (rho_m * A)` [m/s]
* `D` — inner diameter [m]

The **acceleration term** is integrated as `G²·Δ(1/ρ)` over each sub-segment,
where `G = rho_m*v_m = mdot/A` is the (locally constant) mass flux. It matters
where the steam accelerates — e.g. across a pipe-diameter change.

### 2. Energy — enthalpy update

```
h2 = h1 - g*(Z2 - Z1) - (V2^2 - V1^2)/2          (Z = elevation, positive up)
```

Enthalpy is traded for both **potential** and **kinetic** energy as the fluid
rises. The kinetic-energy term is evaluated by the predictor using the
predicted density at the upper node. At a pipe **diameter change** the
velocity head is converted to/from enthalpy (`h + v²/2 = const`): the bore
widening on the way up slows the steam and recovers enthalpy.

### 3. Mass inflow from the reservoir (PI / linear deliverability)

```
Q = PI * (Pres - Pwf)
```

By default the **deepest** feedzone produces **saturated dry steam** at the
reservoir pressure, so its enthalpy is `h_g(Pres)` (you can also supply an
explicit feedzone enthalpy). Any shallower feedzones add their mass and mix
their enthalpy in as their depth is crossed; the discretiser forces each
feedzone onto a sub-segment boundary so no node straddles a mixing point.

A feedzone can be defined either by a **linear `PI`** [(kg/s)/bar] *or* by an
**intrinsic `PI″` (PI-prime)** — the mobility/energy-correction-stripped index
used in some reservoir workbooks. `PI″` is converted to an effective linear
`PI` at the *flowing* wellbore conditions (`pi_converter.py`, a CoolProp port
of the "PI to PI Prime" steam-table calc), so the effective `PI` then varies
with drawdown. `PI″` is accepted in **English** units
`(kph·ft³·cp)/(lb·psia)` or a metric **`m3`** unit (= English × `1.14084e-9`).

```python
Feedzone(elevation=750, pressure=22, enthalpy=2820, PI=1.0)              # linear PI
Feedzone(elevation=750, pressure=22, enthalpy=2820,
         PI_prime=2.0e-3, PI_prime_unit="english")                      # intrinsic PI″
```

### Robustness

If an aggressive input (e.g. a very high `PI` forcing a near-choked, supersonic
flow through a small bore) drives the state outside the IF97 steam-table
envelope, the integrator flags that branch as a **dead well** (it cannot deliver
that rate) instead of crashing, and the WHP solver keeps bracketing normally.

### 4. Fluid properties

Water / steam properties come from the **IAPWS-IF97** formulation, evaluated
through the fast **CoolProp** `IF97` backend. For a two-phase `(P, h)` point
IF97 returns the homogeneous mixture density `rho = 1/(x*vg + (1-x)*vf)`
directly. Viscosity is undefined inside the two-phase dome, so it is rebuilt
from the saturated-phase values (looked up via CoolProp's `HEOS` backend and
LRU-cached) with the McAdams mass-weighted correlation.

---

## Algorithm

1. **Discretise** the well into ~3 m measured-length sub-segments
   (`dz_target`), snapping feedzone elevations onto node boundaries.
2. At the deepest feedzone set `h = h_g(Pres)` and guess the flowing
   bottomhole pressure **Pwf**.
3. **Mass rate** from `mdot = PI*(Pres - Pwf)`.
4. **March up** segment by segment, updating `P` (momentum, predictor–corrector
   averaging of the gradient plus the acceleration term) and `h` (energy, with
   the kinetic-energy correction) at every step, recomputing the steam
   properties and friction factor each time.
5. Compare the integrated **WHP** with the target WHP and adjust `Pwf`,
   repeating until `|WHP - WHP_target| < 0.005 bar` (safeguarded
   secant / bisection on the monotonic `WHP(Pwf)` relationship). The solver
   iterates on a coarse model (`dz = 15 m`) for speed, then refines on the
   fine model and does the final profile pass at full resolution.

---

## Input format

**Well geometry** (one flat row):

```
cellar_elev  n_seg  [bot_elev  ID  angle_deg  roughness] * n_seg
2122         3      1661 0.315 0 0.000046   1130.4 0.315 0 0.000046   635 0.222 0 0
```

The top of section 1 is the cellar; the top of each later section is the
bottom of the previous one.

**Feedzone properties** (one flat row):

```
n_fz  [elevation  pressure_bara  (PI_kg_s_bar)] * n_fz
1     635 22
```

`PI` is optional in the row. The supplied example provides **neither the
productivity index nor a target WHP**, so both are passed in the run scripts as
clearly-labelled assumptions (`PI_ASSUMED`, `WHP_TARGET`) — edit them to match
real data. In `run_well.py` a `PI_INPUT_MODE` switch (`"PI"` or `"PI_prime"`,
with `PI_PRIME_UNIT` = `"english"`/`"m3"`) selects how each feedzone's
deliverability value is interpreted.

---

## Usage

```bash
pip install CoolProp matplotlib

python run_example.py     # solve Pwf for a target WHP; profile + plot + CSV
python output_curve.py    # deliverability curve: mass rate vs WHP
python run_well.py        # target well: solution + 4-panel schematic plot
python steam_properties.py  # IF97 saturated-steam property tables vs pressure
```

`run_example.py` writes `wellbore_profile.csv` / `wellbore_profile.png`;
`output_curve.py` writes `output_curve.csv` / `output_curve.png`;
`run_well.py` writes `well_profile.csv` / `well_profile.png` /
`well_schematic.png`.

Programmatic use (everything in bara / kJ/kg / °C):

```python
from wellbore_model import WellGeometry, FeedzoneSet, WellboreModel

geom = WellGeometry.from_row("W1",
    [2122, 3, 1661, 0.315, 0, 0.000046, 1130.4, 0.315, 0, 0.000046, 635, 0.222, 0, 0])
fzs  = FeedzoneSet.from_row("W1", [1, 635, 22], PI_default=0.5)   # (kg/s)/bar

model  = WellboreModel(geom, fzs, dz_target=3.0, friction_model="colebrook")
result = model.solve_for_WHP(12.0)           # target WHP = 12 bara

print(result.mdot, result.Pwf, result.WHP, result.WHT)   # kg/s, bara, bara, °C
```

---

## Example result

For the example well (Pres = 22 bara at the 635 m feedzone, saturated steam
`h_g ≈ 2800 kJ/kg`), assuming `PI = 0.5 (kg/s)/bar` and a target `WHP = 12 bara`:

| Quantity            | Value          |
|---------------------|----------------|
| Flowing BHP (Pwf)   | 13.27 bara     |
| Drawdown            | 8.73 bar       |
| Produced mass rate  | 4.36 kg/s      |
| Wellhead pressure   | 12.00 bara     |
| Wellhead temperature| 188.7 °C       |

The fluid stays dry (slightly superheated, `x = 1`) all the way up; the pressure
curve kinks at 1130 m where the bore widens from 0.222 m to 0.315 m and the
steam velocity drops.

---

## Files

| File                   | Purpose                                              |
|------------------------|------------------------------------------------------|
| `wellbore_model.py`    | Core library (geometry, properties, integrator)      |
| `run_example.py`       | Solve Pwf for a target WHP; profile + plot + CSV     |
| `output_curve.py`      | Deliverability curve (mass rate vs WHP)              |
| `run_well.py`          | Target-well driver; solution + 4-panel schematic     |
| `steam_properties.py`  | IF97 saturated-steam property tables / plot vs P     |

## Assumptions & limitations

* **Homogeneous** (no-slip) two-phase flow — no slip / drift-flux model.
* Energy balance is **adiabatic** — heat loss to the formation and shaft work
  are neglected (kinetic and potential energy *are* included).
* Default produced phase carried from the deepest feedzone is saturated steam
  at `Pres`; the example happens to stay dry steam throughout.
* `PI` and target `WHP` are not in the example input and are supplied as
  assumptions.
