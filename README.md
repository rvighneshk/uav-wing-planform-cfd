<div align="center">

# Fixed-Wing UAV Wing Planform Study: flow5 vs. ANSYS Fluent

**Comparing four 2.0 m wing planforms using a 3D panel method and steady RANS CFD at 18 m/s**

[![CFD](https://img.shields.io/badge/CFD-ANSYS%20Fluent%20RANS-FFB71B?style=flat-square&logo=ansys&logoColor=black)](#methodology) [![Panel Method](https://img.shields.io/badge/Panel%20Method-flow5-2B74B9?style=flat-square)](#methodology) [![Automation](https://img.shields.io/badge/Automation-PyFluent%20%7C%20Python-3776AB?style=flat-square&logo=python&logoColor=white)](#automation--repo-structure) [![Turbulence](https://img.shields.io/badge/Turbulence-k--%CF%89%20SST-5C5C5C?style=flat-square)](#methodology) [![Workflow](https://img.shields.io/badge/Workflow-AI%20Assisted-6366F1?style=flat-square)]() [![License: MIT](https://img.shields.io/badge/License-MIT-F59E0B?style=flat-square)](./LICENSE)

<br>

<img src="assets/screenshots/01_uav_planforms_cad.jpeg" alt="Four Fixed-Wing UAV Planforms" width="88%">

<br>

*Four 2.0 m wingspan, 4.0 kg fixed-wing UAV configurations sharing the same fuselage and tail.*

</div>

<br>

---

## Motivation

In aerodynamics courses, wing planform trade-offs like taper, elliptical loading, and washout are usually taught through lifting-line theory or quick panel-method sweeps. I wanted to see how well those fast predictions actually hold up once you put a full 3D UAV into RANS CFD—and figure out what kind of automated workflow is realistic on a normal student laptop (`8 GB` RAM, `4` cores, ANSYS Student license).

I built four wings on the same 2.0 m fuselage and tail—**Baseline Rect**, **Ref Elliptical**, **V1 Taper 0.45**, and **V2 Taper 0.45 + 3° Washout**—and tested them at $V_\infty = 18.0\text{ m/s}$ ($\mathrm{Re}_{\text{MAC}} \approx 2.46 \times 10^5$) in two stages:

1. **flow5 (3D Panel Method):** Fast polar sweeps ($\alpha = -4^\circ$ to $7^\circ\text{–}8^\circ$) to check attached-flow lift, drag, and static margin in seconds.
2. **ANSYS Fluent (RANS CFD via PyFluent):** An automated 12-case batch at `5°` (near cruise), `7°` (separation onset), and `10°` (high-AoA separated flow) to see whether 3D viscous effects change which wing comes out ahead.

> [!IMPORTANT]
> **Main Takeaway:** flow5 and Fluent picked different winners. In flow5's attached-flow sweep, untwisted **V1 Taper 0.45** had the highest $L/D$ (`16.02` at 5° and `15.97` at the 1g cruise point $C_L = 0.494$). Once 3D separation started showing up in Fluent at 7°–10°, **V2 Taper 0.45 + 3° Washout** pulled ahead in both drag and $L/D$—even after interpolating to matched lift—and converged much more cleanly at 7°. Actual stall angles and stall margin weren't established in this steady-RANS setup.

---

## Geometry

All four UAVs share the same wingspan ($b = 2.000\text{ m}$), wing area ($S = 0.400\text{ m}^2$), aspect ratio ($AR = 10.0$), mass ($m = 4.0\text{ kg}$, giving $C_{L,1g} = 0.494$ at `18 m/s`), **NACA 2412** main wing, **NACA 0009** tail surfaces, tail volume, and NURBS fuselage. All runs are untrimmed ($\delta_e = 0^\circ$).

<br>

<div align="center">

| Configuration | Span $b$ (m) | Area $S$ (m²) | Root Chord $c_r$ (m) | MAC (m) | Taper $\lambda$ | Tip Twist (°) | `CoG_x` (m) | $S_{\text{wet}}$ (m²) |
| --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Baseline Rect** | 2.000 | 0.400 | 0.200 | 0.200 | 1.000 | 0.0 | 0.475 | 1.471 |
| **Ref Elliptical** | 2.000 | 0.400 | 0.257 | 0.217 | 0.097 | 0.0 | 0.500 | 1.448 |
| **V1 Taper 0.45** | 2.000 | 0.400 | 0.276 | 0.210 | 0.449 | 0.0 | 0.510 | 1.448 |
| **V2 Taper 0.45 + 3° Washout** | 2.000 | 0.400 | 0.276 | 0.210 | 0.449 | -3.0 | 0.510 | 1.445 |

</div>

<br>

**Shared NURBS Fuselage:** $L = 1.638\text{ m}$, max width `0.1350 m`, max height `0.2249 m`, $A_{\max} = 0.012514\text{ m}^2$ ($D_{\text{eq}} = 0.1262\text{ m}$), wetted area $WA = 0.5202\text{ m}^2$ (`518` triangles and `266` quads in flow5).

---

## Methodology

<div align="center">

| Setting | flow5 (Panel Method) | ANSYS Fluent (RANS CFD) |
| --- | --- | --- |
| **Flow Conditions** | Type 1 Fixed Velocity: $18.0\text{ m/s}$, $\beta = 0^\circ$ | ISA Sea Level: $18.0\text{ m/s}$, $\rho = 1.225\text{ kg/m}^3$, $\mu = 1.7894 \times 10^{-5}\text{ Pa}\cdot\text{s}$ |
| **Solver / Physics** | Thin-surface triangular panels + XFOIL 2D polar interpolation | Steady 3D RANS, Coupled solver, $k\text{-}\omega$ SST (fully turbulent, automatic wall treatment) |
| **Turbulence / Transition** | Natural transition via XFOIL polars | $TI = 1.0\%$, viscosity ratio $\mu_t/\mu = 5.0$ |
| **Fuselage Treatment** | Karman–Schoenherr friction (`WA = 0.52 m²`, `FF = 1.3`); pressure forces off | Full 3D no-slip wall (`o---_stl_file_---`), pressure + viscous shear |
| **Mesh** | Thin wing/tail panels + NURBS fuselage | Fault-Tolerant Meshing (FTM), poly-hexcore, wake refinement box, 3 prism layers (`min ortho = 0.151–0.165`) |
| **Run Schedule** | $\alpha = -4.0^\circ$ to $7.0^\circ\text{–}8.0^\circ$ (`0.5°` steps) | Warm-start: `40` iters 1st-order at `5°` → 2nd-order (`150` cap at `5°`/`7°`, `180` cap at `10°`, `1e-4` target) |
| **Compute Time** | Seconds per polar | `12` cases in `2.84 hours` (`4` cores, double precision, `8 GB` RAM) |

</div>

<br>

**Why $k\text{-}\omega$ SST?** I chose $k\text{-}\omega$ SST because it handles adverse pressure gradients and separation better than $k\text{-}\varepsilon$ without the freestream sensitivity of standard $k\text{-}\omega$. Its automatic $y^+$ wall treatment also made it a realistic choice for a 3-layer prism mesh (`y+ ≈ 23–24`).

> [!NOTE]
> **Comparing flow5 and Fluent:** The two solvers don't model the same physics—flow5 interpolates 2D natural-transition XFOIL polars and leaves out fuselage pressure forces, while Fluent runs fully turbulent 3D RANS. The goal below is to compare trends and wing rankings rather than expect exact numerical matches.

<br>

<div align="center"> <table> <tr> <td align="center" width="50%"> <img src="assets/screenshots/02_flow5_setup_and_mesh.jpeg" alt="flow5 3D Panel Mesh" width="100%"><br><br> <sub><b>flow5 Model:</b> Triangular panel mesh and <i>C</i><sub>p</sub> contour on the wing, tail, and NURBS fuselage.</sub> </td> <td align="center" width="50%"> <img src="assets/screenshots/03_fluent_ftm_mesh_cutaway.jpeg" alt="Fluent FTM Hexcore Mesh Cutaway" width="100%"><br><br> <sub><b>Fluent FTM Mesh:</b> Poly-hexcore volume mesh, wake refinement box, and 3-layer prism inflation.</sub> </td> </tr> </table> </div>

<br>

---

## Results

### 1. flow5 Polars vs. Fluent RANS

<br>

<div align="center"> <img src="assets/plots/fig1_polars_flow5_vs_cfd.png" alt="flow5 Polars vs Fluent CFD" width="96%"> </div>

<br>

At `5°`, all four Fluent runs converged cleanly and landed within `-5.0%` to `+0.5%` of flow5's $C_L$. Once the angle of attack went up to `7°`, the two solvers parted ways: Fluent's $C_L$ dropped `3.4%–9.2%` below flow5's linear curve while pressure drag climbed fast. On pitching moment (Figure 1d, shifted to a common $x_{\text{ref}} = 0.500\text{ m}$, $c_{\text{ref}} = 0.200\text{ m}$), Fluent matched flow5 closely on `Baseline` at `5°`, while both tapered wings pitched slightly more nose-up in Fluent—consistent with fuselage pressure moments (left out in flow5) and root-junction loading.

<div align="center">

| Configuration | $\alpha$ Sweep (°) | $\alpha_0$ (°) | $C_{L\alpha}$ (/rad) | $C_{D0,\text{fit}}$ | $e_{\text{ind}}$ (fit) | $(L/D)_{\max}$ (@ $\alpha$, $C_L$) | 1g Flight ($C_L = 0.494$) | `XNP` @ 5° (m) | Static Margin (%) |
| --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Baseline Rect** | -4.0 to 8.0 | -1.51 | 4.656 | 0.0190 | 0.602 | 15.83 (5.0°, 0.530) | 4.55° (`L/D = 15.79`) | 0.5045 | 14.6 |
| **Ref Elliptical** | -4.0 to 7.0 | -1.45 | 4.989 | 0.0191 | 0.601 | 15.84 (4.5°, 0.519) | 4.22° (`L/D = 15.80`) | 0.5158 | 7.1 |
| **V1 Taper 0.45** | -4.0 to 7.5 | -1.49 | 4.777 | 0.0192 | 0.624 | **16.02** (5.0°, 0.542) | 4.43° (**`L/D = 15.97`**) | 0.5450 | 16.5 |
| **V2 Taper 0.45 + 3° Washout** | -4.0 to 7.5 | -0.59 | 4.793 | 0.0195 | 0.602 | 15.75 (6.0°, 0.551) | 5.31° (`L/D = 15.70`) | 0.5389 | 13.6 |

</div>

<br>

> [!NOTE]
> Static margin is calculated from the linear $-dC_m/dC_L$ slope about each configuration's `CoG_x`.

---

### 2. Fluent RANS Comparison Across 5°, 7°, and 10°

<br>

<div align="center"> <img src="assets/plots/fig2_relative_gains.png" alt="Fluent Relative L/D and CD Gains vs Baseline" width="96%"> </div>

<br>

<div align="center">

| AoA (°) | Configuration | $C_L$ | $C_D$ | $L/D$ | $C_m$ (own CoG) | $\Delta L/D$ vs. Base | $\Delta C_D$ vs. Base | Status | $\Delta C_L$ p2p |
| :---: | --- | :---: | :---: | :---: | :---: | :---: | :---: | --- | :---: |
| **5°** | Baseline Rect | 0.5328 | 0.0557 | 9.56 | -0.0159 | — | — | Converged (`iter 104`) | 0.0001 |
| **5°** | Ref Elliptical | 0.5337 | 0.0544 | **9.81** | +0.0330 | **+2.6%** | -2.4% | Converged (`iter 86`) | 0.0006 |
| **5°** | V1 Taper 0.45 | 0.5288 | 0.0553 | 9.56 | +0.0510 | +0.0% | -0.8% | Converged (`iter 87`) | 0.0008 |
| **5°** | V2 Taper 0.45 + 3° Washout | 0.4617 | **0.0507** | 9.11 | +0.0454 | -4.7% | **-9.1%** | Converged (`iter 79`) | 0.0013 |
| **7°** | Baseline Rect | 0.6540 | 0.0804 | 8.13 | -0.0841 | — | — | Cap Avg (`155–254`) | 0.0495 |
| **7°** | Ref Elliptical | 0.6658 | 0.0750 | 8.87 | -0.0025 | +9.1% | -6.7% | Cap Avg (`144–198`) | 0.0515 |
| **7°** | V1 Taper 0.45 | 0.6647 | 0.0772 | 8.61 | +0.0319 | +5.8% | -4.0% | Cap Avg (`138–237`) | 0.0061 |
| **7°** | **V2 Taper 0.45 + 3° Washout** | 0.6123 | **0.0653** | **9.38** | +0.0334 | **+15.3%** | **-18.8%** | **Converged (`iter 140`)** | **0.0008** |
| **10°** | Baseline Rect | 0.7264 | 0.1397 | 5.20 | -0.1946 | — | — | Cap Avg (`335–434`) | 0.1334 |
| **10°** | Ref Elliptical | 0.7464 | 0.1385 | 5.39 | -0.1099 | +3.7% | -0.9% | Cap Avg (`301–406`) | 0.1857 |
| **10°** | V1 Taper 0.45 | 0.7159 | 0.1410 | 5.08 | -0.0919 | -2.4% | +0.9% | Cap Avg (`318–417`) | 0.1554 |
| **10°** | **V2 Taper 0.45 + 3° Washout** | 0.7166 | **0.1243** | **5.76** | -0.0790 | **+10.9%** | **-11.0%** | Cap Avg (`221–320`) | **0.0924** |

</div>

<br>

> [!NOTE]
> **Matched-lift ($C_L$) check:** At 7°, `V2 Washout` looks `15.3%` better in $L/D$ than `Baseline` (`9.38` vs. `8.13`), but part of that is simply `3°` of washout shifting $\alpha_0$ by `+0.90°` so V2 makes less lift at the same AoA. Linearly interpolating $C_D(C_L)$ between `5°` and `7°` to **matched $C_L = 0.6123$** shows the gain still holds: `V2 Washout` leads `Baseline` by `+10.1%` $L/D$ (`-9.2%` $C_D$) and `V1 Taper 0.45` by `+5.3%` $L/D$ (`-5.0%` $C_D$). Its `+2.1%` margin over `Ref Elliptical` is small enough that I wouldn't call it decisive without a mesh-independence study.

---

### 3. Solver Convergence Behavior at 7°

Adding `-3.0°` of tip twist unloads the outer wing sections. At `7°`, `V2 Washout` was the only wing to hit the `1e-4` residual target cleanly, finishing with a peak-to-peak $\Delta C_L$ of just `0.0008` while the other three kept oscillating through the iteration cap. That fits what you'd expect from delayed outboard separation, though I'm careful not to overclaim here: steady-RANS iteration history isn't physical time, so proving actual flow steadiness or stall margin would require time-accurate URANS.

<br>

<div align="center"> <img src="assets/plots/fig3_unsteady_suppression_7deg.png" alt="Steady-Solver Convergence at 7 deg" width="95%"> </div>

<br>

---

## Discussion & Limitations

### The drag gap wasn't skin friction

<br>

<div align="center"> <img src="assets/plots/fig4_drag_audit_breakdown.png" alt="Drag Decomposition Audit flow5 vs Fluent" width="95%"> </div>

<br>

When I first saw Fluent's total drag come in so much higher than flow5's at `5°`, I assumed my fully turbulent $k\text{-}\omega$ SST setup was just adding extra viscous skin friction compared to flow5's XFOIL polars—or that I had a bug in the batch script.

To check, I wrote an audit script (`uav_audit_summary.csv`, `audit_state_dump.json`) to verify every `.cas.h5` file's inlet velocity vectors ($\lvert V_\infty \rvert = 18.000\text{ m/s}$ at `5°/7°/10°`), reference values, and body-to-wind-axis force projections. The setup checked out, and splitting the drag showed the opposite of what I expected: at `5°`, Fluent's viscous drag (`0.0148–0.0155`) was actually *lower* than flow5's (`0.0180–0.0184`). All of the extra drag came from **pressure drag** (`cd_press = 0.0354–0.0405` at `5°`), driven by the 3D fuselage/junction pressures flow5 doesn't model plus the mesh and domain constraints below.

### Known limitations (ANSYS Student & 8 GB RAM)

Running 12 full-aircraft 3D cases on a laptop meant making real trade-offs that affect absolute accuracy:

* **Buffer-layer $y^+$:** With only 3 prism layers, `yplus_avg` landed at `22.7–24.4`. Fluent's automatic wall treatment handles this numerically, but at $\mathrm{Re} \approx 2.5 \times 10^5$ it hurts absolute separation accuracy. I also didn't run a 3-mesh GCI study, so the comparisons assume relative rankings hold across the same mesh recipe.
* **Tight vertical domain:** The vertical tunnel span (`dom_z_span = 2.365 m`, or `0.47b` above/below the UAV) is tighter than the usual `5–10b` external-aero guideline, which affects absolute pressure recovery and $C_D$.
* **FTM geometry rounding:** Fault-Tolerant Meshing slightly rounded thin wingtips and trailing edges (`Elliptical` span came out `1.974 m`; `V2 Washout` length `1.606 m` vs. `1.638 m` CAD).
* **Steady RANS at high AoA:** Several `7°` and `10°` runs didn't hit `1e-4` and were averaged over the final iteration cycles. Iteration averages aren't true time averages, and `10°` shouldn't be treated as a clean stall peak.
* **flow5 quirks:** Turning on fuselage pressure forces in flow5 gave an unphysical pitch-up slope on all four wings, so I left it unchecked. The wing panels also stop at the fuselage width (`~13.4 cm` gap, pulling $e_{\text{ind}}$ down to `~0.60`), and `FF = 1.3` slightly overpredicts fuselage friction compared to a fineness-based `FF = 1.055` (`+0.00123 CD`).

### What I'd improve next time

If I revisit this with more RAM or a non-Student license, four changes would fix most of the limitations above:

1. **Half-span symmetry mesh ($y \ge 0$):** Immediately cuts the cell count in half, freeing up budget where it actually matters.
2. **Bigger domain:** Expand the boundaries out to at least `5b` in every direction to eliminate blockage and pressure-recovery effects.
3. **Proper boundary-layer resolution:** Use `10–15` prism layers targeting $y^+ \le 1$ and switch to the $\gamma\text{-}\mathrm{Re}_\theta$ transition SST model, which is much better suited for $\mathrm{Re} \approx 2.5 \times 10^5$.
4. **Watertight STEP geometry:** Export clean solid CAD with separate wall zones (`wing`, `fuselage`, `htail`, `vtail`) so I can split wing-only vs. fuselage drag directly and avoid FTM rounding on thin trailing edges.

---

## Automation & Repo Structure

All 12 Fluent cases were run headless via **`scripts/run_uav_batch.py`** (PyFluent), and the cycle-averaged CSV and all four plots are generated by **`scripts/plot_4uav_refined.py`**.

```bash
# 1. Run the 12-case PyFluent batch (set SINGLE_GATE_CHECK = False for full matrix)
python scripts/run_uav_batch.py

# 2. Compute cycle-averaged CSV from raw monitors & regenerate all 4 figures
python scripts/plot_4uav_refined.py
```

```text
.
├── README.md
├── assets/
│   ├── plots/                            # fig1–fig4 PNGs generated by plot_4uav_refined.py
│   └── screenshots/                      # 01–03 CAD, flow5, and Fluent visual captures
├── scripts/
│   ├── run_uav_batch.py                  # Automated 12-case PyFluent batch solver
│   └── plot_4uav_refined.py              # Cycle-averaging & figure generator
└── data/
    ├── flow5/                            # 4x Type-1 polar sweeps (-4° to 7°–8° @ 18 m/s)
    └── fluent/
        ├── uav_cfd_results_cycle_avg.csv # Cycle-averaged Fluent results
        ├── uav_cfd_results_refined.csv   # Raw final-iteration snapshots & y+ stats
        ├── uav_audit_summary.csv         # Post-solve viscous/pressure & geometry audit
        ├── audit_state_dump.json         # Solver & BC verification dump
        └── monitors/                     # 12x iteration histories (*_aoa5/7/10.out)
```

---

> [!NOTE]
> **Project Scope:** This is a student computational study run on a standard laptop with an ANSYS Student license. It's meant for comparing early design trends, not as wind-tunnel-validated performance data.
