"""
Batch PyFluent Solver for 4-UAV Multi-Fidelity Aerodynamic Study (Refined Mesh)
Configs: Baseline, Elliptical, Taper 045, Taper 045 + Washout -3 deg
AoAs:    5, 7, 10 deg at V_inf = 18.0 m/s, k-omega SST, Coupled 2-Stage Solver
Flow:    Stage 1 (40 iters 1st-Order) -> Stage 2 (150 iters 2nd-Order, 1e-4 residuals)
"""

import csv
import gc
import math
import time
from pathlib import Path

import ansys.fluent.core as pyfluent

# ==============================================================================
# CONFIGURATION
# ==============================================================================

# True  = Runs ONLY baseline @ 7 deg (~24 min) to verify Gate 2 (CL, L/D, y+, RAM)
# False = Runs all 12 cases (4 UAVs x 3 AoAs) and writes uav_cfd_results_refined.csv
SINGLE_GATE_CHECK = False

# Hardware limits (8 GB RAM + ANSYS Student)
# 4 cores is fastest within Student cap; drop to 2 if Task Manager RAM > 85%
PROCESSOR_COUNT = 4
PRECISION = "double"
SAVE_CAS_DAT = True
RESUME_FROM_CSV = True

# Freestream & Fluid Conditions (ICAO ISA Sea Level)
V_INF = 18.0              # m/s
RHO = 1.225               # kg/m^3
MU = 1.7894e-5            # kg/(m*s)
TURB_INTENSITY = 0.01     # 0.01 = 1% (open air); set 0.05 & 10.0 to match Fluent defaults
TURB_VISC_RATIO = 5.0

# Boundary & Region Names (identical across all 4 meshes)
UAV_WALL = "o---_stl_file_---"
FLUID_ZONE = "fluid-region-1"
VELOCITY_INLETS = ["tunnel-xmin", "tunnel-zmin"]
PRESSURE_OUTLETS = ["tunnel-xmax", "tunnel-zmax"]

# Angle of Attack Matrix & 2-Stage Iteration Budgets
AOA_LIST = [5.0, 7.0, 10.0]
WARMUP_ITERS_1ST_ORDER = 40
ITER_BUDGET_2ND_ORDER = {
    5.0: 150,
    7.0: 150,
    10.0: 180,
}
RESIDUAL_TARGET = 1e-4    # Stops early once all 6 equations drop below 1e-4

# UAV Mesh Matrix (matched directly to flow5 parameters)
UAV_CASES = [
    {
        "name": "Baseline",
        "mesh": "Baseline.msh.h5",
        "span_m": 2.000,
        "area_m2": 0.400,
        "mass_kg": 4.000,
        "root_chord_m": 0.200,
        "mac_m": 0.200,
        "aspect_ratio": 10.000,
        "taper_ratio": 1.000,
        "tip_twist_deg": 0.000,
        "moment_center": [0.475, 0.000, 0.000],
    },
    {
        "name": "Elliptical",
        "mesh": "Elliptical.msh.h5",
        "span_m": 2.000,
        "area_m2": 0.400,
        "mass_kg": 4.000,
        "root_chord_m": 0.257,
        "mac_m": 0.217,
        "aspect_ratio": 9.996,
        "taper_ratio": 0.097,
        "tip_twist_deg": 0.000,
        "moment_center": [0.500, 0.000, 0.000],
    },
    {
        "name": "Taper045",
        "mesh": "Taper045.msh.h5",
        "span_m": 2.000,
        "area_m2": 0.400,
        "mass_kg": 4.000,
        "root_chord_m": 0.276,
        "mac_m": 0.210,
        "aspect_ratio": 10.000,
        "taper_ratio": 0.449,
        "tip_twist_deg": 0.000,
        "moment_center": [0.510, 0.000, 0.000],
    },
    {
        "name": "Taper045_Washout3",
        "mesh": "Taper045_Washout3.msh.h5",
        "span_m": 2.000,
        "area_m2": 0.400,
        "mass_kg": 4.000,
        "root_chord_m": 0.276,
        "mac_m": 0.210,
        "aspect_ratio": 10.000,
        "taper_ratio": 0.449,
        "tip_twist_deg": -3.000,
        "moment_center": [0.510, 0.000, 0.000],
    },
]

WORK_DIR = Path(__file__).resolve().parent
SOLVED_DIR = WORK_DIR / "solved_cases_refined"
MONITOR_DIR = WORK_DIR / "monitors_refined"
OUTPUT_CSV = WORK_DIR / "uav_cfd_results_refined.csv"

CSV_FIELDS = [
    "uav",
    "aoa_deg",
    "cl",
    "cd",
    "l_over_d",
    "cm",
    "lift_N",
    "drag_N",
    "yplus_min",
    "yplus_avg",
    "yplus_max",
    "mac_m",
    "cog_x_m",
    "iters_1st_order",
    "iters_2nd_order_cap",
    "wall_time_s",
]


# ==============================================================================
# HELPER FUNCTIONS (Fluent 2027 R1 Settings API + Version-Safe Fallbacks)
# ==============================================================================

def _set(obj, value) -> None:
    if hasattr(obj, "set_state"):
        obj.set_state(value)
    else:
        raise TypeError(f"Object {obj} does not support set_state()")


def _set_first_child(parent, candidates: list[str], value, required: bool = False) -> bool:
    children = set(getattr(parent, "child_names", []))
    for name in candidates:
        if name in children:
            _set(getattr(parent, name), value)
            return True
    if required:
        raise AttributeError(
            f"None of {candidates} found on {type(parent).__name__}; available={sorted(children)}"
        )
    return False


def load_completed_runs(csv_path: Path) -> set[tuple[str, float]]:
    completed = set()
    if not csv_path.exists():
        return completed
    with csv_path.open("r", newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            try:
                completed.add((row["uav"], float(row["aoa_deg"])))
            except (KeyError, ValueError):
                continue
    return completed


def append_result_row(csv_path: Path, row: dict) -> None:
    file_exists = csv_path.exists() and csv_path.stat().st_size > 0
    with csv_path.open("a", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=CSV_FIELDS)
        if not file_exists:
            writer.writeheader()
        writer.writerow(row)


def set_viscous_sst(solver) -> None:
    models = solver.settings.setup.models
    turb = models.turbulence if "turbulence" in getattr(models, "child_names", []) else models.viscous
    allowed = list(turb.model.allowed_values())
    if "k-omega-sst" in allowed:
        _set(turb.model, "k-omega-sst")
    elif "k-omega" in allowed:
        _set(turb.model, "k-omega")
        _set_first_child(turb, ["k_omega_model"], "sst")
    else:
        raise RuntimeError(f"Could not find k-omega SST in turbulence models: {allowed}")


def set_air_properties(solver) -> None:
    air = solver.settings.setup.materials.fluid["air"]
    for prop, val in [(air.density, RHO), (air.viscosity, MU)]:
        allowed = list(prop.option.allowed_values())
        opt = "value" if "value" in allowed else "constant"
        _set(prop.option, opt)
        _set(prop.value, val)


def set_reference_values(solver, area_m2: float, mac_m: float) -> None:
    ref = solver.settings.setup.reference_values
    _set_first_child(ref, ["zone"], FLUID_ZONE)
    _set(ref.area, area_m2)
    _set(ref.density, RHO)
    _set(ref.length, mac_m)
    _set(ref.velocity, V_INF)
    _set(ref.viscosity, MU)


def configure_velocity_inlet(solver, zone_name: str, vx: float, vy: float, vz: float) -> None:
    inlet = solver.settings.setup.boundary_conditions.velocity_inlet[zone_name]
    try:
        mom = inlet.momentum
        _set(mom.velocity_specification_method, "Components")
        children = set(getattr(mom, "child_names", []))

        if "velocity_components" in children:
            _set(mom.velocity_components, [vx, vy, vz])
        elif "velocity" in children:
            _set(mom.velocity, [vx, vy, vz])
        elif {"x_velocity", "y_velocity", "z_velocity"}.issubset(children):
            _set(mom.x_velocity.value, vx)
            _set(mom.y_velocity.value, vy)
            _set(mom.z_velocity.value, vz)
        else:
            raise AttributeError(f"Unrecognized momentum children: {sorted(children)}")

        turb = inlet.turbulence
        _set_first_child(
            turb,
            ["turbulence_specification", "turbulent_specification"],
            "Intensity and Viscosity Ratio",
        )
        _set_first_child(turb, ["turbulent_intensity", "turbulence_intensity"], TURB_INTENSITY)
        _set_first_child(
            turb,
            ["turbulent_viscosity_ratio", "turbulence_viscosity_ratio"],
            TURB_VISC_RATIO,
        )
    except Exception:
        solver.tui.define.boundary_conditions.set.velocity_inlet(
            zone_name, (),
            "velocity-spec", "no", "yes",
            "x-velocity", "no", vx,
            "y-velocity", "no", vy,
            "z-velocity", "no", vz,
            "ke-spec", "no", "no", "no", "yes",
            "turb-intensity", TURB_INTENSITY * 100.0,
            "turb-viscosity-ratio", TURB_VISC_RATIO,
            "quit",
        )


def configure_pressure_outlet(solver, zone_name: str) -> None:
    outlet = solver.settings.setup.boundary_conditions.pressure_outlet[zone_name]
    try:
        _set(outlet.momentum.gauge_pressure.value, 0.0)
        turb = outlet.turbulence
        _set_first_child(
            turb,
            ["turbulence_specification", "turbulent_specification"],
            "Intensity and Viscosity Ratio",
        )
        _set_first_child(
            turb,
            ["backflow_turbulent_intensity", "backflow_turbulence_intensity"],
            TURB_INTENSITY,
        )
        _set_first_child(
            turb,
            ["backflow_turbulent_viscosity_ratio", "backflow_turbulence_viscosity_ratio"],
            TURB_VISC_RATIO,
        )
    except Exception:
        pass


def _ensure_coefficient_output(report_obj) -> None:
    children = set(getattr(report_obj, "child_names", []))
    if "report_output_type" in children:
        allowed = list(report_obj.report_output_type.allowed_values())
        coeff_opt = next((opt for opt in allowed if "coeff" in opt.lower()), None)
        if coeff_opt is not None:
            _set(report_obj.report_output_type, coeff_opt)
    elif "scaled" in children:
        _set(report_obj.scaled, True)


def setup_report_definitions(solver, moment_center: list[float]) -> None:
    rdefs = solver.settings.solution.report_definitions

    # Lift coefficient
    rdefs.lift["cl_uav"] = {}
    cl_def = rdefs.lift["cl_uav"]
    _set_first_child(cl_def, ["zones", "thread_names", "surface_names"], [UAV_WALL], required=True)
    _ensure_coefficient_output(cl_def)
    _set_first_child(cl_def, ["force_vector"], [0.0, 0.0, 1.0], required=True)

    # Drag coefficient
    rdefs.drag["cd_uav"] = {}
    cd_def = rdefs.drag["cd_uav"]
    _set_first_child(cd_def, ["zones", "thread_names", "surface_names"], [UAV_WALL], required=True)
    _ensure_coefficient_output(cd_def)
    _set_first_child(cd_def, ["force_vector"], [1.0, 0.0, 0.0], required=True)

    # Pitching moment coefficient (+Y axis = nose-up for +X aft, +Z up)
    rdefs.moment["cm_uav"] = {}
    cm_def = rdefs.moment["cm_uav"]
    _set_first_child(cm_def, ["zones", "thread_names", "surface_names"], [UAV_WALL], required=True)
    _ensure_coefficient_output(cm_def)
    _set_first_child(cm_def, ["mom_axis", "moment_axis"], [0.0, 1.0, 0.0], required=True)
    _set_first_child(cm_def, ["mom_center", "moment_center"], moment_center, required=True)

    # Wall y+ (Avg, Min, Max)
    rdefs.surface["yplus_avg"] = {}
    yp_avg = rdefs.surface["yplus_avg"]
    _set(yp_avg.report_type, "surface-areaavg")
    _set_first_child(yp_avg, ["surface_names", "zones", "thread_names"], [UAV_WALL], required=True)
    allowed_fields = list(yp_avg.field.allowed_values())
    yplus_field = "y-plus" if "y-plus" in allowed_fields else "wall-yplus"
    _set(yp_avg.field, yplus_field)

    rdefs.surface["yplus_min"] = {}
    yp_min = rdefs.surface["yplus_min"]
    allowed_rtypes = list(yp_min.report_type.allowed_values())
    min_rtype = "surface-vertexmin" if "surface-vertexmin" in allowed_rtypes else "surface-facetmin"
    _set(yp_min.report_type, min_rtype)
    _set_first_child(yp_min, ["surface_names", "zones", "thread_names"], [UAV_WALL], required=True)
    _set(yp_min.field, yplus_field)

    rdefs.surface["yplus_max"] = {}
    yp_max = rdefs.surface["yplus_max"]
    max_rtype = "surface-vertexmax" if "surface-vertexmax" in allowed_rtypes else "surface-facetmax"
    _set(yp_max.report_type, max_rtype)
    _set_first_child(yp_max, ["surface_names", "zones", "thread_names"], [UAV_WALL], required=True)
    _set(yp_max.field, yplus_field)


def attach_report_file(solver, out_path: Path) -> None:
    """Save iteration-by-iteration cl, cd, cm history to a .out file for the current AoA."""
    try:
        out_path.parent.mkdir(exist_ok=True)
        out_path.unlink(missing_ok=True)
        rfiles = solver.settings.solution.monitor.report_files
        if "aero_history" not in rfiles.get_object_names():
            rfiles["aero_history"] = {}
            rf = rfiles["aero_history"]
            _set_first_child(rf, ["report_defs", "report_definitions"], ["cl_uav", "cd_uav", "cm_uav"])
            _set_first_child(rf, ["print"], False)
        else:
            rf = rfiles["aero_history"]
        _set_first_child(rf, ["file_name"], str(out_path))
    except Exception as exc:
        print(f"    [WARN] Could not attach .out monitor file ({exc}); continuing.")


def update_aero_vectors(solver, aoa_deg: float) -> None:
    rad = math.radians(aoa_deg)
    cos_a = math.cos(rad)
    sin_a = math.sin(rad)
    rdefs = solver.settings.solution.report_definitions
    _set(rdefs.drag["cd_uav"].force_vector, [cos_a, 0.0, sin_a])
    _set(rdefs.lift["cl_uav"].force_vector, [-sin_a, 0.0, cos_a])


def set_discretization_order(solver, scheme: str) -> None:
    """Set mom, k, and omega to 'first-order-upwind' or 'second-order-upwind'."""
    methods = solver.settings.solution.methods
    if "spatial_discretization" in getattr(methods, "child_names", []):
        disc = methods.spatial_discretization.discretization_scheme
    else:
        disc = methods.discretization_scheme
    for eq in ("mom", "k", "omega"):
        _set(disc[eq], scheme)


def configure_solver_and_residuals(solver) -> None:
    """Enable Coupled solver and set all 6 residual criteria to 1e-4."""
    try:
        _set(solver.settings.solution.methods.p_v_coupling.flow_scheme, "Coupled")
    except Exception:
        pass

    try:
        eqs = solver.settings.solution.monitor.residual.equations
        for eq_name in eqs.get_object_names():
            eq = eqs[eq_name]
            if hasattr(eq, "absolute_criteria"):
                _set(eq.absolute_criteria, RESIDUAL_TARGET)
    except Exception:
        pass


def compute_reports(solver, names: list[str]) -> dict[str, float]:
    raw = solver.settings.solution.report_definitions.compute(report_defs=names)
    values: dict[str, float] = {}
    items = [raw] if isinstance(raw, dict) else list(raw)
    for entry in items:
        if isinstance(entry, dict):
            for k, v in entry.items():
                val = v[0] if isinstance(v, (list, tuple)) else v
                values[k] = float(val)
    return values


# ==============================================================================
# MAIN BATCH EXECUTION
# ==============================================================================

def run_uav(uav_cfg: dict, completed: set[tuple[str, float]]) -> None:
    uav_name = uav_cfg["name"]
    mesh_path = WORK_DIR / uav_cfg["mesh"]
    area_m2 = uav_cfg["area_m2"]
    mac_m = uav_cfg["mac_m"]
    moment_center = uav_cfg["moment_center"]

    if not mesh_path.exists():
        raise FileNotFoundError(f"Mesh file not found: {mesh_path}")

    aoas_to_run = [7.0] if SINGLE_GATE_CHECK else [
        aoa for aoa in AOA_LIST if not (RESUME_FROM_CSV and (uav_name, aoa) in completed)
    ]

    if not aoas_to_run:
        print(f"[SKIP] {uav_name}: all AoAs already recorded in {OUTPUT_CSV.name}")
        return

    print(f"\n{'=' * 72}")
    print(f"Launching Fluent ({PROCESSOR_COUNT} cores) for {uav_name} ({mesh_path.name}) | AoAs: {aoas_to_run}")
    print(
        f"Ref: S={area_m2:.3f} m^2, MAC={mac_m:.3f} m, "
        f"CoG={tuple(moment_center)} m, twist={uav_cfg['tip_twist_deg']:.1f} deg"
    )
    print(f"{'=' * 72}")

    solver = pyfluent.launch_fluent(
        mode="solver",
        dimension=3,
        precision=PRECISION,
        processor_count=PROCESSOR_COUNT,
        ui_mode="no_gui",
        cleanup_on_exit=True,
    )

    try:
        # 1. Load mesh & verify
        solver.settings.file.read_mesh(file_name=str(mesh_path))
        solver.settings.mesh.check()

        # 2. Physics, reference values, outlets, Coupled + 1e-4 residuals, reports
        set_viscous_sst(solver)
        set_air_properties(solver)
        set_reference_values(solver, area_m2, mac_m)
        for out_zone in PRESSURE_OUTLETS:
            configure_pressure_outlet(solver, out_zone)
        configure_solver_and_residuals(solver)
        setup_report_definitions(solver, moment_center)

        q_inf = 0.5 * RHO * (V_INF ** 2)
        initialized = False

        # 3. AoA sweep: Stage 1 (40 iters 1st-Order) on cold start -> Stage 2 (2nd-Order)
        for aoa in aoas_to_run:
            t0 = time.perf_counter()
            rad = math.radians(aoa)
            vx = V_INF * math.cos(rad)
            vy = 0.0
            vz = V_INF * math.sin(rad)

            print(f"\n--> [{uav_name}] AoA = {aoa:.1f} deg | V = ({vx:.3f}, 0.0, {vz:.3f}) m/s")

            for in_zone in VELOCITY_INLETS:
                configure_velocity_inlet(solver, in_zone, vx, vy, vz)
            update_aero_vectors(solver, aoa)

            monitor_file = MONITOR_DIR / f"{uav_name}_aoa{int(aoa)}.out"
            attach_report_file(solver, monitor_file)

            iters_1st = 0
            if not initialized:
                # Stage 1: Hybrid Init + 40 iters First-Order Upwind warm-up
                set_discretization_order(solver, "first-order-upwind")
                solver.settings.solution.initialization.hybrid_initialize()
                _set(solver.settings.solution.run_calculation.iter_count, WARMUP_ITERS_1ST_ORDER)
                print(f"    Stage 1: {WARMUP_ITERS_1ST_ORDER} iters (1st-Order Upwind warm-up)...")
                solver.settings.solution.run_calculation.iterate()
                iters_1st = WARMUP_ITERS_1ST_ORDER
                initialized = True

            # Stage 2: Second-Order Upwind (no re-init) until 1e-4 residuals or cap
            n_iter_2nd = ITER_BUDGET_2ND_ORDER[aoa]
            set_discretization_order(solver, "second-order-upwind")
            _set(solver.settings.solution.run_calculation.iter_count, n_iter_2nd)
            print(f"    Stage 2: up to {n_iter_2nd} iters (2nd-Order Upwind, target={RESIDUAL_TARGET:.0e})...")
            solver.settings.solution.run_calculation.iterate()

            # 4. Extract aerodynamic results + Wall y+ (Min/Avg/Max)
            rep = compute_reports(
                solver,
                ["cl_uav", "cd_uav", "cm_uav", "yplus_min", "yplus_avg", "yplus_max"],
            )
            cl = rep["cl_uav"]
            cd = rep["cd_uav"]
            cm = rep["cm_uav"]
            l_over_d = cl / cd if abs(cd) > 1e-9 else float("nan")
            lift_n = cl * q_inf * area_m2
            drag_n = cd * q_inf * area_m2
            elapsed = time.perf_counter() - t0

            print(
                f"    DONE ({elapsed:.1f}s) | "
                f"CL={cl:.4f}, CD={cd:.5f}, L/D={l_over_d:.2f}, Cm={cm:.4f} | "
                f"L={lift_n:.2f} N, D={drag_n:.2f} N | "
                f"y+ min={rep['yplus_min']:.1f}, avg={rep['yplus_avg']:.1f}, max={rep['yplus_max']:.1f}"
            )

            if SINGLE_GATE_CHECK:
                gate_ok = (0.55 <= cl <= 0.90) and (l_over_d >= 7.0) and (rep["yplus_avg"] <= 45.0)
                verdict = "PASS - safe to mesh remaining 3 UAVs & set SINGLE_GATE_CHECK = False" if gate_ok else "FAIL - check mesh resolution before running full batch"
                print(f"    >>> GATE 2 CHECK: {verdict}")
                continue

            # 5. Save solved case/data for post-processing screenshots
            if SAVE_CAS_DAT:
                SOLVED_DIR.mkdir(exist_ok=True)
                out_file = SOLVED_DIR / f"{uav_name}_aoa{int(aoa)}.cas.h5"
                solver.settings.file.write_case_data(file_name=str(out_file))

            # 6. Write checkpoint row immediately
            append_result_row(
                OUTPUT_CSV,
                {
                    "uav": uav_name,
                    "aoa_deg": aoa,
                    "cl": round(cl, 5),
                    "cd": round(cd, 6),
                    "l_over_d": round(l_over_d, 3),
                    "cm": round(cm, 5),
                    "lift_N": round(lift_n, 3),
                    "drag_N": round(drag_n, 4),
                    "yplus_min": round(rep["yplus_min"], 2),
                    "yplus_avg": round(rep["yplus_avg"], 2),
                    "yplus_max": round(rep["yplus_max"], 2),
                    "mac_m": mac_m,
                    "cog_x_m": moment_center[0],
                    "iters_1st_order": iters_1st,
                    "iters_2nd_order_cap": n_iter_2nd,
                    "wall_time_s": round(elapsed, 1),
                },
            )

    finally:
        solver.exit()
        gc.collect()
        time.sleep(15)


def main() -> None:
    completed = load_completed_runs(OUTPUT_CSV) if RESUME_FROM_CSV else set()
    cases = [UAV_CASES[0]] if SINGLE_GATE_CHECK else UAV_CASES

    if SINGLE_GATE_CHECK:
        print("*** GATE 2 CHECK: Running Baseline @ 7 deg (40 1st-Order + 150 2nd-Order) ***")

    t_start = time.perf_counter()
    for cfg in cases:
        run_uav(cfg, completed)

    total_min = (time.perf_counter() - t_start) / 60.0
    print(f"\nRun finished in {total_min:.1f} min.")
    if not SINGLE_GATE_CHECK:
        print(f"Results CSV:    {OUTPUT_CSV}")
        print(f"Monitor files:  {MONITOR_DIR}")
        if SAVE_CAS_DAT:
            print(f"Case/Data dir:  {SOLVED_DIR}")


if __name__ == "__main__":
    main()
