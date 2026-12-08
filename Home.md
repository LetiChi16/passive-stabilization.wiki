# Passive Aerodynamic and Magnetic Hysteresis Attitude Stabilization of Nanosatellites in Very Low and Low Earth Orbit

**Project:** Delfi-Twins / Smart Nanosatellite Attitude Propagator (SNAP)  
**Affiliation:** Delft University of Technology (TU Delft)  
**Repository Architecture:** Six-Degree-of-Freedom (6-DOF) Orbit-Attitude Propagator & Monte Carlo Free-Molecular Flow (FMF) Framework  

---

## Abstract

Passive attitude stabilization offers a mass-, volume-, and power-efficient alternative to active Attitude Determination and Control Systems (ADCS) for nanosatellites operating in Low Earth Orbit (LEO) and Very Low Earth Orbit (VLEO). By deploying flared aft panels behind the spacecraft center of mass (CoM), aerodynamic drag generates a weathercock restoring torque that aligns the longitudinal axis with the relative velocity vector, while soft-magnetic hysteresis rods dissipate rotational kinetic energy. However, passive capture is fundamentally bounded by the initial tip-off angular velocity imparted at deployment and by the exponential decay of atmospheric density with altitude. This Wiki documents the mathematical formulation, software architecture, verification benchmarks, and parametric trade-study methodology of the TU Delft 6-DOF passive stabilization framework developed for the Delfi-Twins mission. Simulation results for a 3U CubeSat equipped with $30^\circ$ flared tail panels and HyMu-80 hysteresis dampers demonstrate robust nose-first capture at $360\text{–}400\text{ km}$ ($k_{\text{aero}}/k_{gg} \approx 7.7\text{–}15.4$), a transitional regime at $450\text{ km}$ requiring reduced damper rod volume ($V \approx 1.5\text{–}3.0 \times 10^{-9}\text{ m}^3$), and a practical aerodynamic ceiling near $500\text{ km}$ under low solar activity ($\text{F}_{10.7} = 70$) where geomagnetic and gravity-gradient perturbations rival aerodynamic restoring stiffness.

---

## Table of Contents
1. [Introduction & Problem Statement](#1-introduction--problem-statement)
2. [Mathematical & Physical Formulation](#2-mathematical--physical-formulation)
3. [Software Architecture & Implementation](#3-software-architecture--implementation)
4. [Verification & Analytical Validation](#4-verification--analytical-validation)
5. [Experimental Methodology & Execution Workflow](#5-experimental-methodology--execution-workflow)
6. [Results, Design Boundaries & Discussion](#6-results-design-boundaries--discussion)
7. [References & Heritage](#7-references--heritage)

---

## 1. Introduction & Problem Statement

CubeSats and pocket-sized nanosatellites frequently lack the volume, power budget, or fault tolerance required for three-axis reaction wheels, star trackers, and propulsion systems. Passive aerodynamic stabilization exploits ambient atmospheric momentum transfer to achieve *nose-first* ($+X_b$) alignment along the local relative wind vector, similar to a badminton shuttlecock. Because aerodynamic pressure provides a conservative restoring potential rather than active damping, soft-magnetic hysteresis rods (typically HyMu-80) are incorporated along transverse body axes to bleed rotational kinetic energy via cyclic magnetization in Earth's geomagnetic field.

Designing a passively stabilized mission requires resolving three coupled engineering questions:
1. **Static Restoring Margin:** At a candidate orbital altitude and solar activity level, does aerodynamic pitch and yaw stiffness ($k_y, k_z$) exceed the destabilizing gravity-gradient stiffness ($k_{gg}$)?
2. **Initial Tip-Off Capture Envelope ("How Low Is Low Enough?"):** Given an arbitrary three-dimensional (3D) deployment orientation and spin axis, what is the critical initial angular rate $\|\boldsymbol{\omega}_0\|$ below which the spacecraft remains trapped inside the aerodynamic potential well ($\text{AoA} < 165^\circ$) and damps into a bounded libration cone ($\text{AoA} < 45^\circ$ or $\pm 5^\circ$)?
3. **Actuator–Environment Scaling:** How must aft panel flare angle, pinwheel cant angle, and hysteresis rod volume ($V_{\text{rod}}$) be sized across $350\text{–}500\text{ km}$ so damping occurs within several orbits without magnetic tracking torques overwhelming weak high-altitude drag?

To answer these questions rigorously, the legacy MATLAB/Simulink Smart Nanosatellite Attitude Propagator (SNAP) was re-engineered into a modular, parallelized Python 6-DOF framework coupling ray-traced Monte Carlo Free-Molecular Flow (FMF) aerodynamics, stateful Flatley–Henretty $B\text{–}H$ hysteresis loops, Solar Radiation Pressure (SRP) with cylindrical umbra shadowing, and multi-shell Monte Carlo capture sweeps.

---

## 2. Mathematical & Physical Formulation

### 2.1 Reference Frames & Six-Degree-of-Freedom Equations of Motion
The state vector $\mathbf{x} \in \mathbb{R}^{17}$ propagates translational and rotational dynamics simultaneously in the Earth-Centered Inertial (ECI) frame using a fourth-order Runge–Kutta (RK4) integrator:
* **Attitude Kinematics:** Parameterized via scalar-first unit quaternions $\mathbf{q} = [q_0, q_1, q_2, q_3]^T$ mapping body-frame vectors to ECI ($\mathbf{v}_{\text{ECI}} = \mathbf{R}_{b \to i}(\mathbf{q})\,\mathbf{v}_b$):
  $$\dot{\mathbf{q}} = \frac{1}{2}\,\boldsymbol{\Omega}(\boldsymbol{\omega}_{ib}^b)\,\mathbf{q}$$
* **Euler's Rotational Equations:** Integrated in the principal/body frame about the spacecraft center of mass:
  $$\mathbf{I}\,\dot{\boldsymbol{\omega}}_{ib}^b + \boldsymbol{\omega}_{ib}^b \times (\mathbf{I}\,\boldsymbol{\omega}_{ib}^b) = \boldsymbol{\tau}_{\text{aero}} + \boldsymbol{\tau}_{gg} + \boldsymbol{\tau}_{\text{hyst}} + \boldsymbol{\tau}_{\text{mag}} + \boldsymbol{\tau}_{\text{SRP}}$$
* **Orbital Mechanics:** Integrated under central-body gravitation plus $J_2$ oblateness perturbations and atmospheric drag. The air-relative velocity vector accounts for atmospheric co-rotation with Earth's angular velocity $\boldsymbol{\omega}_E$:
  $$\mathbf{v}_{\text{rel},i} = \mathbf{v}_i - \boldsymbol{\omega}_E \times \mathbf{r}_i, \qquad \mathbf{v}_{\text{rel},b} = \mathbf{R}_{b \to i}^T\,\mathbf{v}_{\text{rel},i}$$

### 2.2 Rarefied Free-Molecular Flow (FMF) Ray-Tracing
In LEO/VLEO ($350\text{–}550\text{ km}$), the Knudsen number $\text{Kn} \gg 10$, placing the spacecraft firmly in the collisionless Free-Molecular Flow regime. Analytic panel-summation models neglect self-shadowing between the main CubeSat bus and rear panels, overestimating broadside drag and restoring torque by $\sim 15\text{–}20\%$.

To capture self-shadowing, thermal velocity spread, and concave tail reflections, the aerodynamic solver fires $N$ stochastic test particles across an upstream bounding plane:
1. **Maxwellian Thermal Perturbation:** For a finite molecular speed ratio $S = V_{\text{rel}} / c_{\text{mp}}$ (typically $S \approx 6$), incoming particle velocities combine bulk flow with Gaussian thermal components ($\sigma_{\text{th}} = V_{\text{rel}} / (\sqrt{2}\,S)$).
2. **First-Hit Ray-Panel Intersection & Concave Secondary Bounces:** Rays are intersected against all triangulated body and tail panels; only the closest hit along each ray transfers momentum. Diffusely reflected molecules inside the concave flared tail are traced for a secondary bounce weighted by normal accommodation $\sigma_n$.
3. **Maxwellian Surface Accommodation:** Momentum transfer on each impacted panel with outward unit normal $\hat{\mathbf{n}}$ and tangential direction $\hat{\mathbf{t}}$ follows Schaaf–Chambre / Sentman diffuse-specular accommodation ($\sigma_n, \sigma_t \in [0, 1]$) with thermal re-emission speed $v_{\text{re}}$:
   $$\Delta \mathbf{p} = m_p \left[ (2 - \sigma_n)(\mathbf{v}_p \cdot \hat{\mathbf{n}})\hat{\mathbf{n}} + \sigma_t (\mathbf{v}_p \cdot \hat{\mathbf{t}})\hat{\mathbf{t}} - \sigma_n v_{\text{re}}\hat{\mathbf{n}} \right]$$

For rapid 6-DOF integration, normalized force and torque coefficients $\mathbf{C}_F(\alpha, \beta)$ and $\mathbf{C}_\tau(\alpha, \beta)$ are precomputed over an $89 \times 53$ grid in angle of attack ($\alpha \in [-180^\circ, 180^\circ]$) and sideslip ($\beta \in [-90^\circ, 90^\circ]$) using common random numbers, alongside linear aerodynamic rate-damping derivatives $\mathbf{C}_{\text{damp}}$.

### 2.3 Aerodynamic Potential Well & Analytical Capture Limit
Integrating the pitch restoring torque $\tau_y(\alpha)$ from nose-on equilibrium ($\alpha = 0$) yields the conservative aerodynamic potential energy barrier $U(\alpha)$:
$$U(\alpha) = -\int_0^\alpha \tau_y(\alpha')\,d\alpha'$$
Equating initial planar rotational kinetic energy $\frac{1}{2}I_{yy}\dot{\alpha}_0^2$ to the peak barrier height $U_{\max} = U(\pm 180^\circ)$ defines the theoretical planar separatrix escape rate:
$$\omega_{\text{sep}} = \sqrt{\frac{2\,U_{\max}}{I_{yy}}}$$
Small-angle restoring stiffnesses in pitch ($k_y$) and yaw ($k_z$) are extracted via odd-polynomial slope fits over $|\alpha|, |\beta| \le 10^\circ$ and compared against the gravity-gradient stiffness $k_{gg} = 3 n_{\text{orb}}^2 (I_{zz} - I_{xx})$.

### 2.4 Stateful Flatley–Henretty Magnetic Hysteresis Damper
Rather than approximating magnetic damping as linear viscous friction, each soft-magnetic rod $k$ (oriented along body unit axis $\hat{\mathbf{u}}_k$ with volume $V_k$, coercivity $H_c$, remanence $B_r$, and saturation induction $B_s$) is governed by the differential Flatley–Henretty $B\text{–}H$ hysteresis model:
$$\frac{dB_k}{dH_k} = \frac{2 B_s k_s}{\pi \left[1 + k_s^2 (H_k \mp H_c)^2\right]} \left(\frac{H_k - H_{\text{lim}}}{2 H_c}\right)^p, \qquad k_s = \frac{\tan\left(\frac{\pi B_r}{2 B_s}\right)}{H_c}$$
where $H_k = (\mathbf{B}_b \cdot \hat{\mathbf{u}}_k)/\mu_0$ is driven by the time-varying geomagnetic dipole field $\mathbf{B}_b(t)$ in the rotating body frame, generating a net magnetic control torque $\boldsymbol{\tau}_{\text{hyst}} = \left(\sum_k \frac{V_k B_k}{\mu_0}\hat{\mathbf{u}}_k\right) \times \mathbf{B}_b$.

### 2.5 Atmospheric Density & Solar Radiation Pressure
* **Atmospheric Density ($\rho$):** Evaluated via `AtmosphereModel` supporting NRLMSISE-00 (`pymsis` with automatic solar-scaled exponential and diurnal fallback when native binaries are restricted), exponential scale-height decay, or fixed reference density.
* **Solar Radiation Pressure (SRP):** Computed per sunlit panel using specular/diffuse reflectivity coefficients ($c_s, c_d$) and solar flux $P_\odot \approx 4.56 \times 10^{-6}\text{ N/m}^2$, gated by a cylindrical Earth-shadow umbra test.

---

## 3. Software Architecture & Implementation

The repository is structured into three decoupled layers: the core 6-DOF physics engine, the aerodynamic lookup/validation suite, and the execution/visualization frontends.

| Module / Directory | Functional Layer | Primary Responsibilities |
| :--- | :--- | :--- |
| `simulation.py` | Core Physics Engine | `PassiveStabilization` 6-DOF RK4 propagator, `HysteresisRodBank` stateful $B\text{–}H$ solver, gravity gradient, geomagnetic dipole, and SRP with eclipse detection. |
| `spacecraft_body.py` | Geometry & Ray-Tracer | `Panel` and `CubeSat` classes; constructs 3U bus and flared/canted aft panels; updates CoM and inertia tensor; executes FMF Monte Carlo ray-tracing and secondary bounces. |
| `atmosphere.py` | Environment Model | `AtmosphereModel` computing $\rho(\mathbf{r}, t, \text{F}_{10.7})$ along circular or decaying orbits. |
| `dynamics_helper_functions.py` & `transformation_functions.py` | Kinematics & Frames | Scalar-first quaternion algebra, Direction Cosine Matrices (CTMs), $J_2$ gravity, Julian date / GMST, and ECI $\leftrightarrow$ PEF $\leftrightarrow$ LLA / LVLH transformations. |
| `aero_table.py` | Aerodynamic Cache | Builds, interpolates, and caches $89 \times 53$ normalized $(\alpha, \beta)$ coefficient tables (`.npz` in `tables/`) with full YAML physics provenance checks. |
| `validate_sentman.py` & `test_validation.py` | Verification Suite | Compares MC ray-tracing against Sentman's (1961) closed-form FMF equations and tests angular momentum conservation and LVLH equilibria. |
| `inspect_table.py` | Table Diagnostics | Computes small-angle stiffness $k_y$, damping ratio $\zeta$, and $1/e$ decay time; plots 2D $C_{\tau,y}(\alpha, \beta)$ heatmaps. |
| `run_framework.py` | Monte Carlo Runner | Parallelized (`ProcessPoolExecutor`) multi-shell 3-DOF tumble sweep and nominal orbit pointing runner; outputs a 5-tab Excel workbook with embedded charts. |
| `tradestudy.py` | Parametric Sweeper | Automates multi-dimensional sweeps across altitudes, inclinations, solar levels, and panel geometries into a master comparison workbook. |
| `visualize_mission_3d.py` | Interactive 3D GUI | 4-panel Matplotlib visualizer rendering 3D wind-frame CubeSat, live FMF molecule collisions, Earth orbit/umbra cone, attitude traces, and live $B\text{–}H$ loops. |
| `SatelliteGeometries/*.yaml` | Spacecraft Inputs | Bus dimensions, mass, CoM, inertia tensor, rear panel flare angles, and pinwheel cant angles. |
| `SimulatorConfigs/*.yaml` | Mission Inputs | Initial Keplerian/Cartesian state, timestep, runtime, atmosphere/solar settings, FMF accommodation ($\sigma_n, \sigma_t, v_{\text{re}}, S$), SRP, and hysteresis rod specs. |

---

## 4. Verification & Analytical Validation

Before executing mission trade studies, the numerical implementation is verified against two independent benchmarks:

1. **Conservation & Equilibrium Regression (`test_validation.py`):**
   * **Quaternion & CTM Algebra:** Verifies $\mathbf{R}^T \mathbf{R} = \mathbf{I}$ and $\det(\mathbf{R}) = +1$ across arbitrary rotations.
   * **Torque-Free Rigid-Body Dynamics:** Confirms conservation of inertial angular momentum $\|\mathbf{L}_i\|$ and rotational kinetic energy $T_{\text{rot}}$ over multi-orbit RK4 propagation.
   * **LVLH Gravity-Gradient Equilibrium:** Verifies zero net torque and bounded libration periods when principal axes align with the Local Vertical Local Horizontal (LVLH) frame.
2. **Sentman (1961) Analytical Free-Molecular Flow (`validate_sentman.py`):**
   * **Single Flat Plate ($S \to \infty$ and $S = 6.0$):** Ray-traced drag ($C_D$) and lift ($C_L$) coefficients agree with Sentman's exact analytical integrals within **0.14%–1.7%** across incidence angles $\alpha \in [5^\circ, 90^\circ]$ ($N = 40{,}000$ particles).
   * **Full 3U CubeSat with $30^\circ$ Tail Panels:** Small-angle pitch stiffness $k_y$ matches unshadowed Sentman theory within **0.5%–5%**, while broadside drag and pitch torque peaks sit $\sim 15\text{–}20\%$ below the unshadowed analytical upper bound due to physical self-shadowing of leeward panels by the main CubeSat bus.

---

## 5. Experimental Methodology & Execution Workflow

### 5.1 Environment & Configuration Setup
All mission parameters are decoupled from source scripts and governed by `SatelliteGeometries/DefaultSat.yaml` and `SimulatorConfigs/DefaultSimulator.yaml`. For physically representative trade studies, `DefaultSimulator.yaml` should use `atmosphere: "nrlmsise00"` (rather than `"constant"`), `impact_type: "inelastic"` ($\sigma_n = \sigma_t = 0.9, v_{\text{re}} = 450\text{ m/s}, S = 6.0, \text{secondary\_bounce} = \text{true}$), `hysteresis_model: "flatley"`, and a simulation duration of at least **8 orbits** ($\sim 45{,}000\text{–}55{,}000\text{ s}$) so passive damping settles.

### 5.2 Execution Pipeline
```powershell
# 1. Run regression & Sentman analytical validation suites
python test_validation.py
python validate_sentman.py

# 2. Execute single-scenario 6-DOF Monte Carlo capture & pointing analysis
python run_framework.py --sat DefaultSat --alt 360 --inc 51.6 --solar low --orbits 8 --n-mc 60

# 3. Execute multi-altitude / multi-geometry batch trade study
python tradestudy.py

# 4. Launch interactive 3D wind-frame & B-H hysteresis visualizer
python visualize_mission_3d.py