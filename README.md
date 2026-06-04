# WellboreModel

Steady-state geothermal **wellbore model** in Python.

It solves the steady-state conservation of **mass** and **energy** for a well
producing from one or more feedzones, and returns the **pressure** and
**temperature** profile from the reservoir (deepest feedzone) up to the
**wellhead**, together with the produced **mass rate** and the **wellhead
pressure (WHP)**.

Everything is in **SI / metric** units.

---

## Physics

### 1. Momentum — pressure gradient

Derived from

```
dP/dz = rho_m*(g/gc)*cos(theta) + rho_m*f*v_m^2/(2*gc*D) + rho_m*(v_m/gc)*dv_m/dz
```

with the **acceleration term neglected** (`dv_m/dz = 0`) and `gc = 1` in SI:

```
dP/dz = rho_m * g * cos(theta)   +   f * rho_m * v_m^2 / (2*D)
        \__________________/         \_______________________/
            gravity (hydrostatic)          friction (Colebrook)
```

* `z` — depth, positive downwards [m]
* `rho_m` — homogeneous (no-slip) mixture density [kg/m³]
* `theta` — inclination **from vertical** [rad] (0 = vertical → `cos θ = 1`)
* `f` — Darcy friction factor from the **Colebrook–White** correlation
* `v_m` — mixture velocity `= mdot / (rho_m * A)` [m/s]
* `D` — inner diameter [m]

### 2. Energy — enthalpy update

Derived from

```
h2 = h1 - (Z2 - Z1)/J - (V2^2 - V1^2)/(2*g*J) - q + w/J
```

In SI `J = 1`; neglecting kinetic energy, heat loss `q` and work `w`:

```
h2 = h1 - g * (Z2 - Z1)          (Z = elevation, positive upwards)
```

i.e. enthalpy is traded for potential energy as the fluid rises.

### 3. Mass inflow from the reservoir (PI / linear deliverability)

```
Q = PI * (Pres - Pwf)
```

The **deepest** feedzone produces **saturated dry steam** at the reservoir
pressure, so its enthalpy is `h_g(Pres)`. Any shallower feedzones add their
mass and mix their enthalpy in as their depth is crossed.

### 4. Fluid properties

Water / steam properties come from the **IAPWS-IF97** formulation
([`iapws`](https://pypi.org/project/iapws/)); **CoolProp** is also installed as
an optional cross-check. For a two-phase `(P, h)` point IAPWS-IF97 returns the
homogeneous mixture density `rho = 1/(x*vg + (1-x)*vf)` directly. Viscosity is
undefined inside the two-phase dome, so it is rebuilt from the saturated-phase
values with the McAdams mass-weighted correlation.

---

## Algorithm

1. **Discretise** the well into ~3 m measured-length sub-segments.
2. At the deepest feedzone set `h = h_g(Pres)` and guess the flowing
   bottomhole pressure **Pwf**.
3. **Mass rate** from `mdot = PI*(Pres - Pwf)`.
4. **March up** segment by segment, updating `P` (momentum, predictor–corrector
   averaging of the gradient) and `h` (energy) at every step, recomputing the
   steam properties and Colebrook friction factor each time.
5. Compare the integrated **WHP** with the target WHP. If they differ, change
   the downhole `Pwf` and repeat until `|WHP - WHP_target| < 0.001 bar`
   (safeguarded secant / bisection on the monotonic `WHP(Pwf)` relationship).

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
real data.

---

## Usage

```bash
pip install iapws CoolProp numpy scipy matplotlib

python run_example.py     # solve Pwf for a target WHP; profile + plot + CSV
python output_curve.py    # deliverability curve: mass rate vs WHP
```

`run_example.py` writes `wellbore_profile.csv` / `wellbore_profile.png`;
`output_curve.py` writes `output_curve.csv` / `output_curve.png`.

Programmatic use:

```python
from wellbore_model import WellGeometry, FeedzoneSet, WellboreModel, BAR

geom = WellGeometry.from_row("W1",
    [2122, 3, 1661, 0.315, 0, 0.000046, 1130.4, 0.315, 0, 0.000046, 635, 0.222, 0, 0])
fzs  = FeedzoneSet.from_row("W1", [1, 635, 22], PI_default=0.5)   # (kg/s)/bar

model  = WellboreModel(geom, fzs, dz_target=3.0)
result = model.solve_for_WHP(12.0 * BAR)     # target WHP = 12 bara

print(result.mdot, result.Pwf / BAR, result.WHP / BAR, result.WHT - 273.15)
```

---

## Example result

For the example well (Pres = 22 bara at the 635 m feedzone, saturated steam
`h_g ≈ 2800 kJ/kg`), assuming `PI = 0.5 (kg/s)/bar` and a target `WHP = 12 bara`:

| Quantity            | Value          |
|---------------------|----------------|
| Flowing BHP (Pwf)   | 13.27 bara     |
| Drawdown            | 8.73 bar       |
| Produced mass rate  | 4.37 kg/s      |
| Wellhead pressure   | 12.00 bara     |
| Wellhead temperature| 188.6 °C       |

The fluid stays dry (slightly superheated, `x = 1`) all the way up; the pressure
curve kinks at 1130 m where the bore widens from 0.222 m to 0.315 m and the
steam velocity drops.

---

## Files

| File                | Purpose                                             |
|---------------------|-----------------------------------------------------|
| `wellbore_model.py` | Core library (geometry, properties, integrator)     |
| `run_example.py`    | Solve Pwf for a target WHP; profile + plot + CSV    |
| `output_curve.py`   | Deliverability curve (mass rate vs WHP)             |

## Assumptions & limitations

* Acceleration pressure drop neglected; KE, heat loss and work neglected in the
  energy balance (adiabatic).
* **Homogeneous** (no-slip) two-phase flow — no slip / drift-flux model.
* Single produced phase carried from the deepest feedzone is saturated steam at
  `Pres`; the example happens to stay dry steam throughout.
* `PI` and target `WHP` are not in the example input and are supplied as
  assumptions.
