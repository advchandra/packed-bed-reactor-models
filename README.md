# Packed-bed reactor models

These codes model a catalytic packed-bed reactor at two levels. I wrote them during my PhD at TU Eindhoven (2018–2020).

1. **Particle models** cover one spherical catalyst pellet. There are six codes:
   - an isothermal pellet with a fixed surface concentration (Thiele)
   - the same pellet with a mass-transfer film at the surface (Thiele with a Biot number)
   - a non-isothermal pellet with an Arrhenius rate and reaction heat, which can have three steady states (Weisz–Hicks)
   - the non-isothermal pellet with films for both mass and heat
   - a pellet with the Fischer–Tropsch rate of Yates and Satterfield, isothermal and non-isothermal
2. **`reactor_model.py`** covers the whole bed with a 1D heterogeneous model. The fluid is solved along the bed. Each axial cell holds its own pellet, solved with the non-isothermal particle model and coupled to the fluid through film transfer.

The models are described in:

> V. Chandra, *Direct numerical simulation of heat and mass transport in fixed bed reactors*, PhD thesis, Eindhoven University of Technology (2020). ISBN 978-90-386-5019-7. The 1D model is in Chapter 4, Appendix 4.7.
>
> V. Chandra, E.A.J.F. Peters, J.A.M. Kuipers, Direct numerical simulation of a non-isothermal non-adiabatic packed bed reactor, *Chem. Eng. J.* 385 (2020) 123641.
>
> V. Chandra, D. Vogels, E.A.J.F. Peters, J.A.M. Kuipers, A multi-scale model for the Fischer–Tropsch synthesis in a wall-cooled packed bed reactor, *Chem. Eng. J.* 410 (2021) 128245.

## How each code is checked

Most codes check themselves at the end of the file. They print the result next to an exact solution, a published value, or a balance that must hold exactly at steady state. No digitised curves are used.

| Code | Checked against | What it prints at its defaults |
|---|---|---|
| `isothermal_particle.py` | Thiele (1939), exact | η error 2.96 % at φ = 100 on 200 cells; RMS profile error 1.7e-3 |
| `Biot_particle_isothermal.py` | Thiele with a Biot number, exact | η error 0.12 % at φ = 2, Bi = 10; RMS profile error 1.5e-3 |
| `nonisothermal_particle.py` | Weisz & Hicks values printed in Chandra et al. (2020), Fig. 4 | η = 136.88 on the hot branch (paper: 138.05) |
| `Biot_particle_nonisothermal.py` | two exact steady-state balances, and the Hatfield–Aris bound | balances close to round-off; temperature rise 0.93 below the bound 1.0 |
| `FTS_isothermal.py` | Thiele, for both species, with the linear rate switched on | η error 0.35 % (CO) and 0.04 % (H₂); RMS profile error 4e-4 and 2e-4 |
| `FTS_nonisothermal.py` | mass and heat balances, checked separately | η = 0.888 |
| `reactor_model.py` | bed effectiveness factor at five Thiele moduli | see the reactor section below |

The sections below give the equations, the numerical method and the results of each code.

## The codes as written

The codes are as I wrote them, with these later changes:
- Python 2 prints changed to Python 3.
- An array copy that the convergence test needs (`nonisothermal_particle.py`).
- The surface extrapolation in `Biot_particle_isothermal.py`, from 1.333/0.333 to 1.5/0.5 (second order).
- `FTS_nonisothermal.py` brought in line with the reactor model of the 2021 paper. The changes are listed under `FTS_nonisothermal.py` below.
- The checks at the end of each file.

`reactor_model.py` is unchanged.

## Catalyst particle models

These codes solve diffusion and reaction in one spherical catalyst pellet. Each one marches the transient equations in time until the profile stops changing. The steady profile then gives the effectiveness factor η: the actual reaction rate in the pellet divided by the rate if the whole pellet were at the reference (surface or bulk) conditions.

| Code | Unknowns | Rate | Surface condition |
|---|---|---|---|
| `isothermal_particle.py` | c | first order | c = c_s |
| `Biot_particle_isothermal.py` | c | first order | mass film, K_m |
| `nonisothermal_particle.py` | c, T | first order, Arrhenius | c = c_s, T = T_s |
| `Biot_particle_nonisothermal.py` | c, T | first order, Arrhenius | mass film K_m and heat film h_f |
| `FTS_isothermal.py` | c_CO, c_H₂ | Yates–Satterfield (or first order, as a test) | c = c_s |
| `FTS_nonisothermal.py` | c_CO, c_H₂, T | Yates–Satterfield, a and b depend on T | mass and heat films |

### Equations

For a first-order reaction:

- ∂c/∂t = D (1/r²) ∂/∂r (r² ∂c/∂r) − k(T) c
- ∂T/∂t = T_D (1/r²) ∂/∂r (r² ∂T/∂r) + H k(T) c
- k(T) = k₀ exp[γ (1 − T_s/T)]

with zero gradient at the centre. γ is the Arrhenius number (`Arr_num`), H the heat of reaction and φ = R √(k₀/D) the Thiele modulus. When D = T_D and c_s = T_s = 1, H is also the Prater number β.

A film at the surface replaces the fixed value by

- −D ∂c/∂r = K_m (c − c_s) and −T_D ∂T/∂r = h_f (T − T_s),

where c_s and T_s are now the bulk values outside the film. The surface values c(R) and T(R) come out of the solution.

For Fischer–Tropsch synthesis the CO rate is the Langmuir–Hinshelwood form of Yates and Satterfield, with the H₂ rate (3 − α) times the CO rate. α is the chain growth probability of Vervloet et al. (2012), which depends on the local H₂/CO ratio and the temperature. These are the equations of Chandra et al. (2021).

### Numerical method

1. **Grid.** The pellet is split into N shells, with the unknowns at the cell centres. This is a finite-volume grid in spherical coordinates: each link carries the face area, as (r_face/r_i)².
2. **Time.** Implicit Euler, one linear solve per step. In the Fischer–Tropsch codes the CO rate, which is non-linear in CO, is handled by Newton–Raphson inside each step.
3. **Centre.** Zero flux by symmetry.
4. **Surface.**
   - Fixed value: the surface value sits half a cell outside the last cell centre.
   - Film: the surface value is extrapolated from the last two cells. `Biot_particle_isothermal.py` uses 1.5 and −0.5 (linear extrapolation). The non-isothermal Biot code and the Fischer–Tropsch codes use 1.333 and −0.333.
5. **η.** The rate is summed over the exact shell volumes, (4/3)π(r_e³ − r_w³), and divided by the pellet volume times the reference rate.

In spherical coordinates the outer shells are much larger than the inner ones (the volume grows as r²), and the reaction is usually strongest near the surface. So η depends most on the cells next to the surface and on the surface condition.

### The check at the end of each code

#### `isothermal_particle.py`
Compares η and the profile with Thiele's exact solution, c = c_s (R/r) sinh(φ r/R)/sinh φ, taken at the cell centres. At its defaults (φ = 100, 200 cells) it prints an η error of 2.96 % and an RMS profile error of 1.7e-3. At φ = 100 the reaction zone is only about two cells thick.

Changing `delta_r` shows second-order convergence. Relative error of η at φ = 10:

| Cells | 10 | 20 | 40 | 80 | 160 | 320 |
|---|---|---|---|---|---|---|
| error | 9.7e-2 | 2.7e-2 | 7.1e-3 | 1.8e-3 | 4.5e-4 | 1.1e-4 |

#### `Biot_particle_isothermal.py`
Compares η with the exact result for a pellet with a film,

η = (3/φ) (coth φ − 1/φ) / [1 + (φ/Bi)(coth φ − 1/φ)],

and the profile with c = c_s (R/r) sinh(φ r/R) / [sinh φ + (φ cosh φ − sinh φ)/Bi]. The film lowers the whole profile: at φ = 2 and Bi = 10 the surface value is 0.903, not 1. At its defaults (20 cells) it prints an η error of 0.12 % and an RMS profile error of 1.5e-3.

Relative error of η at φ = 2, Bi = 10:

| Cells | 10 | 20 | 40 | 80 | 160 | 320 |
|---|---|---|---|---|---|---|
| error | 4.7e-3 | 1.2e-3 | 3.2e-4 | 8.1e-5 | 2.0e-5 | 5.1e-6 |

With the original 1.333/0.333 surface extrapolation the order was 1.0. With 1.5/0.5 it is 2.0.

#### `nonisothermal_particle.py`
This is the Weisz–Hicks problem (γ = 20). The code prints two things:

1. **The Prater relation.** With D = T_D and a fixed surface, T + H c must be the same in every cell at steady state. The spread printed is 2.6e-6, set by how tightly the time loop is converged.
2. **η against the values printed in the caption of Fig. 4 of Chandra et al. (2020).** A cold start (`T_0 = 1`) lands on the lower steady state and a hot start (`T_0 = 2`) on the upper one. The middle state is unstable, so time marching cannot settle on it.

| β, φ | branch | this code (100 cells) | this code (400 cells) | paper, Fig. 4 caption |
|---|---|---|---|---|
| 0.8, 0.3 | lower | 1.1120 | 1.1120 | 1.12 |
| 0.8, 0.3 | upper | 136.877 | 136.871 | 138.05 |
| 0.6, 0.4 | lower | 1.1588 | 1.1588 | 1.16 |
| 0.6, 0.4 | upper | 44.549 | 44.547 | 44.94 |

The upper-branch values do not change with the grid. The caption values are about 0.9 % higher.

At φ = 0.4 and β = 2 the reaction sits in a thin shell near the surface, so 100 cells are not enough there:

| Cells | 25 | 50 | 100 | 200 | 400 |
|---|---|---|---|---|---|
| η | 924.7 | 1757.5 | 1163.6 | 1312.8 | 1316.91 |

#### `Biot_particle_nonisothermal.py`
With films there is no closed-form solution, and there can be several steady states. The code prints two balances that any correct steady state must satisfy:

1. **Inside the pellet:** T + Prater·c is the same in every cell, where Prater = H D/T_D. It holds to 4e-14.
2. **Across the films:** what reacts comes in through the mass film, and the heat leaves through the heat film. So h_f (T(R) − T_s) = H K_m (c_s − c(R)). Both sides print 0.928370.

It also prints the Hatfield–Aris bound on the temperature rise, β Bi_m/Bi_h = 1.0. The largest rise is 0.930, just below it.

At its defaults (φ = 5) the pellet is ignited: η = 25.07, T is about 1.93 and c is close to zero inside. The rate is then controlled by the mass film. Setting `c_0 = 0.0` gives the second steady state (η = 0.680, T about 1.04). The two states exist from about φ = 3.9 up to at least 6.

#### `FTS_isothermal.py`
With `fts = False` the rate is first order for each species. The code then compares η and the profiles of both species with Thiele. At its defaults (75 cells) the η error is 0.35 % for CO (φ = 28.1) and 0.04 % for H₂ (φ = 2.80). The RMS profile errors are 4.0e-4 and 1.7e-4. With `fts = True` the Yates–Satterfield rate and the chain growth probability are used instead.

The surface rows use 3.0, 0.333 and 2.666, the rounded form of 3, 1/3 and 8/3. These do not sum to zero, so the error stops falling at about 0.04 %. With the exact fractions it falls at second order.

#### `FTS_nonisothermal.py`
The pellet has films for mass and heat, and the rate constants a and b and the chain growth probability α all depend on the local temperature. At its defaults (R = 0.75 mm, T_s = 490 K) it gives η = 0.888, CO falls to 0.54 of its bulk value at the centre, and the pellet runs 0.09 K above the bulk.

The code prints η only. The steady state was checked separately against three balances, which close to about 1e-4:
- CO in through the film = CO reacted
- H₂ in through the film = (3 − α) × CO reacted
- heat out through the film = heat released

This code was brought in line with the reactor model of Chandra et al. (2021). The changes from the 2020 version are:
- the H₂ sink was missing the time step, which made it 1000 times too strong
- the heat release now comes from the Yates–Satterfield CO rate, instead of a separate first-order rate
- a, b and α are evaluated at the local temperature
- the activation energy in α is 120.4 kJ/mol (it was 120.4 J/mol)
- the temperature is in kelvin, with k_s = 1.7 W/(m K) and −ΔH = 152 kJ/mol
- the Henry constants (0.19615 and 0.26992 bar m³/mol) and the film coefficients (K_m = 0.02 m/s, h_f = 1334 W/(m² K)) are those of the reactor model
- the H₂ source is copied, so the old values are not changed
- the convergence test checks both species

The temperature equation has no ρ_s C_p,s, as in the reactor model, so only the steady state is meaningful.

### Notes on the particle codes

- `isothermal_particle.py`: the centre row uses 1 + 2·ae[0], the rule for a vertex-centred grid. On this cell-centred grid ae[0] alone is the consistent zero-flux row. It changes η by less than 1e-5.
- `isothermal_particle.py`, `Biot_particle_isothermal.py`: `c_grad` and `M_flux`, a one-sided surface flux, are computed but not used. η comes from the volume sum.
- `nonisothermal_particle.py`: the inner temperature loop runs once per step, because the residue is set below the tolerance. The heat release then lags one step. The steady η does not depend on Δt: 1163.6168 at Δt = 0.1, 0.01 and 0.001 on 100 cells (φ = 0.4, β = 2).
- `nonisothermal_particle.py`: the name `D` is reused for a matrix after the diffusivity has been used. The loop over `k` writes only one row and overwrites the rate array with an integer. Both are harmless.
- `Biot_particle_nonisothermal.py`: the source array is not copied, so the stop test never passes and the loop always runs all 500,000 steps. The result is still correct, because the run reaches steady state long before.

## 1D heterogeneous packed-bed reactor model

`reactor_model.py` (2018) models a whole packed bed. The fluid is solved along the bed. Each axial cell holds its own catalyst pellet with internal gradients of c and T. This is the model of Chapter 4, Appendix 4.7, of my thesis (eqs. 4.57–4.64).

### Model

**Fluid**, along the bed (x), per unit tube cross-section, with ρC_p = 1:

- ∂c/∂t + u ∂c/∂x = D_ax ∂²c/∂x² − a K_m (c − c_s|R)
- ∂T/∂t + u ∂T/∂x = D_ax ∂²T/∂x² + a h_f (T_s|R − T) − h_w (2/R_t)(T − T_w)

Here a = 3(1 − ε)/R is the pellet surface per unit bed volume. The axial heat conductivity equals D_ax (line 61).

**One pellet per axial cell.** These are the Weisz–Hicks equations of `Biot_particle_nonisothermal.py` (with films), with D_s and k_s. At r = R the pellet sees its fluid cell through a film:

- −D_s ∂c_s/∂r = K_m (c_s − c)
- −k_s ∂T_s/∂r = h_f (T_s − T)

**Correlations:**
- Gunn for Sh = Nu (line 50). Sc = Pr = 1, because D_f = k_f.
- Yagi–Wakao for the wall Nusselt number (lines 52–55).
- Edwards–Richardson for D_ax (line 56).

**Defaults** (printed by the code):

| Quantity | Value |
|---|---|
| bed length L, velocity u | 0.5 m, 0.333 m/s (residence time 1.5 s) |
| pellet radius R | 15 mm |
| Re, Sh = Nu | 100, 24.6 |
| K_m = h_f | 0.082 |
| D_ax | 0.00463 (bed Péclet uL/D_ax = 36) |
| Bi_mass, Bi_heat | 123, 2.46 |
| γ, Prater number | 20, 0.02 |
| Thiele modulus φ_o at T_in | 3 (line 39) |

### Numerical method

1. **Fluid.**
   - 50 finite volumes (Δx = 1 cm).
   - First-order upwind for advection, central differences for dispersion.
   - Implicit Euler. The wall cooling is implicit.
2. **Pellets.**
   - 50 shells each (Δr = 0.3 mm), as in the particle code.
   - The film condition uses the surface value extrapolated from the last two shells, 1.333 c_M − 0.333 c_{M−1} (lines 178–184).
3. **One time step** (lines 213–248):
   - The rate is computed from the old pellet temperatures.
   - For each axial cell, the pellet c is solved, then the pellet T. Both use the fluid values of the previous step in their film terms.
   - The exchange terms are formed from the new pellet surface values (lines 189–194).
   - The fluid c is solved with the exchange implicit, and the fluid T with the exchange explicit.
4. **Stop.** The loop stops when the fluid T changes by less than 1e-8 (line 244). The steady state is what matters; the marching is only a way to reach it.
5. **Bed effectiveness factor** (lines 263–281): the reaction rate is summed over every shell of every pellet. It is divided by the catalyst volume × k₀ c_in.

#### Inlet and outlet

- **Outlet:** zero dispersive flux (lines 167, 173).
- **Inlet, c** (lines 165, 238): c = c_in on the inlet face. The face is half a cell from the first centre, which gives the 3β on the diagonal.
- **Inlet, T:** the file holds two versions.
  - Lines 170 and 236, commented out: T = T_in on the inlet face, the same treatment as c. This is the thesis condition (eq. 4.62).
  - Lines 171 and 237, active: only the convective inflow u T_in enters. This is a Danckwerts condition.
  - To run the thesis version, switch the comments on these two pairs.

### Running

```
python reactor_model.py            # phi_o = 3, inlet T as saved; about 10 s
```

The Thiele modulus φ_o is set on line 39. The inlet condition for T is switched by swapping the comments on lines 170/171 and 236/237.

### Results

The code is the 1D model of Chapter 4 of the thesis. The two inlet conditions for T differ most at φ_o = 3, where most of the reaction happens near the inlet.

How the bed behaves with φ_o:
- At φ_o = 0.5 the bed stays close to the inlet state, and η is a little above 1.
- At φ_o = 1, η jumps to about 12. Most pellets sit on the ignited branch.
- At φ_o = 2, 3 and 5 the bed is limited by how much reactant the feed brings in. η is measured against k₀ c_in, and k₀ grows as φ_o², so η falls as 1/φ_o²: η φ_o² = 16.9, 16.9 and 17.0.

Bed effectiveness factor:

| φ_o | inlet T as saved (lines 171, 237) | inlet T as in the thesis (lines 170, 236) |
|---|---|---|
| 0.5 | 1.2495 | 1.2344 |
| 1 | 12.465 | 12.430 |
| 2 | 4.2319 | 4.1938 |
| 3 | 1.8835 | 1.8767 |
| 5 | 0.6785 | 0.6777 |

### Notes on the reactor code

These were found later. The code is left as it is; they are listed here so that a reader knows them.

1. **The inlet c is a Dirichlet condition.**
   - Because c is fixed on the inlet face, reactant also diffuses into the bed from the face, at a rate of 2D_ax(c_in − c₀)/Δx.
   - At φ_o = 3 this is 26% of what the bed consumes. η = 1.88 is then above the most the feed alone can supply: u c_in/((1 − ε) k₀ L) = 1.39.
   - A Danckwerts inlet for c (total flux u c_in) gives η = 1.389.
   - With the saved T inlet in both cases, the difference in η is 0.07% at φ_o = 0.5, 0.4% at 1 and 36% at 3.
2. **The exchange weights (lines 192–193).**
   - The fluid exchange terms extrapolate the pellet surface with 1.3333 and 0.333, which sum to 1.0003. The pellet rows (lines 178–184) use 1.333 and 0.333.
   - So the fluid loses slightly more reactant than the pellets take up. This matters only where little reacts: at φ_o = 0.5 the mismatch is 21% of the consumption.
   - With 1.333 in both places (thesis inlet), η at φ_o = 0.5 changes from 1.234 to 1.186, and the outlet T from 1.0177 to 1.0144.
   - At φ_o = 3 the change is 3e-5.
3. **The radial grid is not converged at φ_o = 3.**
   - The hottest pellets reach T_s ≈ 1.83. There the local Thiele modulus is about 280, so the reaction shell (about 54 µm) is thinner than one shell of the grid (300 µm).
   - With the thesis inlet, η = 1.877, 1.868, 1.852 and 1.836 at 50, 100, 200 and 400 shells.
4. **Axial grid.**
   - Upwinding adds a numerical diffusion of uΔx/2 = 0.0017, which is 36% of D_ax.
   - The cell Péclet number uΔx/D_ax = 0.72 is below 2, so central differences would also stay bounded on this grid.
   - With the thesis inlet at φ_o = 3, η = 1.877, 1.859, 1.841 and 1.829 at Δx = 1, 0.5, 0.25 and 0.125 cm.
5. **Time step and tolerance.** The steady η is the same, to six digits, at every Δt from 0.01 to 0.4 (730 down to 51 steps), and with a tolerance of 1e-12 instead of 1e-8.
6. **Names.**
   - `porosity` (line 19, 0.60) is the solids fraction 1 − ε; the void fraction is 0.40. Lines 50 and 77 use it that way.
   - `sup_area` (line 23) is 2/R_t.
   - `dia_tube` (line 18) and `eff_factor` (line 231) are not used.
7. **Small things.**
   - Lines 241 and 245 print a literal `%i`.
   - Lines 242–243 rewrite two profile files at every step.
   - In line 220, `cs_prod` is a view of `cs_prev`. This is harmless, because line 226 overwrites that column straight after.

## Requirements

Python 3 with NumPy and Matplotlib.

## Licence

MIT, see `LICENSE`.
