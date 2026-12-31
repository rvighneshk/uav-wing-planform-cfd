"""
Post-Processing & Figure Generator for 4-UAV Multi-Fidelity Aerodynamic Study.

1. Reads Fluent monitor histories (*.out) across steady/periodic windows,
   computes cycle-averaged statistics, and writes uav_cfd_results_cycle_avg.csv.
2. Reads the four flow5 Type-1 polars and uav_audit_summary.csv.
3. Generates all four README comparison figures in assets/plots/:
   - fig1_polars_flow5_vs_cfd.png
   - fig2_relative_gains.png
   - fig3_unsteady_suppression_7deg.png
   - fig4_drag_audit_breakdown.png
"""

from pathlib import Path
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent if SCRIPT_DIR.name == "scripts" else SCRIPT_DIR


def resolve_file(candidates: list[Path]) -> Path:
    for path in candidates:
        if path.exists():
            return path
    tried = "\n  - ".join(str(p) for p in candidates)
    raise FileNotFoundError(f"Could not find required file. Checked:\n  - {tried}")


FLOW5_FILES = {
    "Baseline": "Baseline 18 ms.txt",
    "Elliptical": "Elliptical 18 ms.txt",
    "Taper045": "Taper 045 18 ms.txt",
    "Taper045_Washout3": "Taper 045 Washout 3 18 ms.txt",
}

UAV_META = {
    "Baseline": {"mac": 0.200, "cog": 0.475},
    "Elliptical": {"mac": 0.217, "cog": 0.500},
    "Taper045": {"mac": 0.210, "cog": 0.510},
    "Taper045_Washout3": {"mac": 0.210, "cog": 0.510},
}

# Averaging windows: (start_iter, end_iter, converged_flag)
CYCLE_WINDOWS = {
    ("Baseline", 5): (85, 104, True),
    ("Baseline", 7): (155, 254, False),
    ("Baseline", 10): (335, 434, False),
    ("Elliptical", 5): (67, 86, True),
    ("Elliptical", 7): (144, 198, False),
    ("Elliptical", 10): (301, 406, False),
    ("Taper045", 5): (68, 87, True),
    ("Taper045", 7): (138, 237, False),
    ("Taper045", 10): (318, 417, False),
    ("Taper045_Washout3", 5): (60, 79, True),
    ("Taper045_Washout3", 7): (121, 140, True),
    ("Taper045_Washout3", 10): (221, 320, False),
}

UAV_ORDER = ["Baseline", "Elliptical", "Taper045", "Taper045_Washout3"]
AOA_ORDER = [5, 7, 10]
COLORS = {
    "Baseline": "#1f77b4",
    "Elliptical": "#2ca02c",
    "Taper045": "#ff7f0e",
    "Taper045_Washout3": "#d62728",
}
LABELS = {
    "Baseline": "Baseline Rect",
    "Elliptical": "Ref Elliptical",
    "Taper045": "V1 Taper 0.45",
    "Taper045_Washout3": "V2 Taper 0.45 + 3° Washout",
}
SHORT_LABELS = {
    "Baseline": "Baseline\nRect",
    "Elliptical": "Ref\nElliptical",
    "Taper045": "V1 Taper\n0.45",
    "Taper045_Washout3": "V2 Taper 0.45\n+ 3° Washout",
}

V_INF = 18.0
RHO = 1.225
S_REF = 0.400
Q_S = 0.5 * RHO * V_INF**2 * S_REF


def load_flow5_polar(path: Path) -> pd.DataFrame:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    header_idx = next(i for i, line in enumerate(lines) if line.strip().startswith("Ctrl"))
    cols = re.split(r"\s{2,}", lines[header_idx].strip())
    rows = [[float(x) for x in line.strip().split()] for line in lines[header_idx + 1:] if line.strip()]
    return pd.DataFrame(rows, columns=cols)


def load_monitor(path: Path) -> pd.DataFrame:
    lines = [
        line.strip()
        for line in path.read_text(encoding="utf-8", errors="replace").splitlines()
        if line.strip() and not line.strip().startswith(('"', "("))
    ]
    arr = np.array([[float(x) for x in line.split()] for line in lines])
    return pd.DataFrame(arr, columns=["iter", "cl", "cd", "cm"])


def build_cycle_avg_csv(out_csv: Path) -> pd.DataFrame:
    rows = []
    for uav in UAV_ORDER:
        for aoa in AOA_ORDER:
            mon_path = resolve_file([
                REPO_ROOT / "data" / "fluent" / "monitors" / f"{uav}_aoa{aoa}.out",
                REPO_ROOT / "monitors_refined" / f"{uav}_aoa{aoa}.out",
                REPO_ROOT / f"{uav}_aoa{aoa}.out",
            ])
            mon = load_monitor(mon_path)
            w_start, w_end, converged = CYCLE_WINDOWS[(uav, aoa)]
            sub = mon[(mon["iter"] >= w_start) & (mon["iter"] <= w_end)]

            final_iter = int(mon["iter"].iloc[-1])
            cl_snap = float(mon["cl"].iloc[-1])
            cd_snap = float(mon["cd"].iloc[-1])
            cm_snap = float(mon["cm"].iloc[-1])

            if converged:
                cl_mean, cd_mean, cm_mean = cl_snap, cd_snap, cm_snap
                cl_std, cd_std, cm_std = 0.0, 0.0, 0.0
                status = f"Converged (iter {final_iter})"
            else:
                cl_mean = float(sub["cl"].mean())
                cd_mean = float(sub["cd"].mean())
                cm_mean = float(sub["cm"].mean())
                cl_std = float(sub["cl"].std(ddof=0))
                cd_std = float(sub["cd"].std(ddof=0))
                cm_std = float(sub["cm"].std(ddof=0))
                status = f"Cap ({w_start}-{w_end})"

            rows.append({
                "uav": uav,
                "aoa": aoa,
                "status": status,
                "window": f"{w_start}-{w_end}",
                "cl_snap": cl_snap,
                "cl_mean": cl_mean,
                "cl_std": cl_std,
                "cl_p2p": float(sub["cl"].max() - sub["cl"].min()),
                "cd_snap": cd_snap,
                "cd_mean": cd_mean,
                "cd_std": cd_std,
                "cd_p2p": float(sub["cd"].max() - sub["cd"].min()),
                "cm_snap": cm_snap,
                "cm_mean": cm_mean,
                "cm_std": cm_std,
                "cm_p2p": float(sub["cm"].max() - sub["cm"].min()),
                "ld_snap": cl_snap / cd_snap,
                "ld_mean": cl_mean / cd_mean,
                "mac": UAV_META[uav]["mac"],
                "cog": UAV_META[uav]["cog"],
                "final_iter": final_iter,
            })

    df_cyc = pd.DataFrame(rows)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    df_cyc.to_csv(out_csv, index=False)
    return df_cyc


def shift_cm_flow5(df: pd.DataFrame, x_ref: float = 0.500, c_ref: float = 0.200) -> pd.Series:
    cog = df["CoG_x (m)"].iloc[0]
    rad = np.radians(df["α (°)"])
    normal_force = df["Lift (N)"] * np.cos(rad) + df["Drag (N)"] * np.sin(rad)
    return (df["M (N.m)"] + normal_force * (x_ref - cog)) / (Q_S * c_ref)


def shift_cm_cfd(row: pd.Series, x_ref: float = 0.500, c_ref: float = 0.200) -> float:
    rad = np.radians(row["aoa"])
    m_cog = row["cm_mean"] * Q_S * row["mac"]
    normal_force = (row["cl_mean"] * np.cos(rad) + row["cd_mean"] * np.sin(rad)) * Q_S
    return (m_cog + normal_force * (x_ref - row["cog"])) / (Q_S * c_ref)


def plot_all(polars: dict[str, pd.DataFrame], cfd: pd.DataFrame, aud: pd.DataFrame, plot_dir: Path) -> None:
    plot_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.edgecolor": "#444444",
        "axes.linewidth": 0.9,
        "grid.color": "#cccccc",
        "grid.linestyle": "--",
        "grid.alpha": 0.65,
    })

    # Fig 1: 2x2 Multi-Fidelity Overlay
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.6), dpi=200)
    for uav in UAV_ORDER:
        df = polars[uav]
        c = COLORS[uav]
        axes[0, 0].plot(df["α (°)"], df["CL"], color=c, lw=2.2)
        axes[0, 1].plot(df["CL"], df["CD"], color=c, lw=2.2)
        axes[1, 0].plot(df["α (°)"], df["CL/CD"], color=c, lw=2.2)
        axes[1, 1].plot(df["α (°)"], shift_cm_flow5(df), color=c, lw=2.2)

        sub = cfd[cfd["uav"] == uav].sort_values("aoa")
        axes[0, 0].plot(sub["aoa"], sub["cl_mean"], color=c, ls=":", lw=1.2, alpha=0.75)
        axes[0, 1].plot(sub["cl_mean"], sub["cd_mean"], color=c, ls=":", lw=1.2, alpha=0.75)
        axes[1, 0].plot(sub["aoa"], sub["ld_mean"], color=c, ls=":", lw=1.2, alpha=0.75)
        axes[1, 1].plot(sub["aoa"], [shift_cm_cfd(r) for _, r in sub.iterrows()], color=c, ls=":", lw=1.2, alpha=0.75)

        for _, r in sub.iterrows():
            aoa = int(r["aoa"])
            marker = {5: "o", 7: "s", 10: "^"}[aoa]
            is_conv = "Converged" in str(r["status"])
            fc = c if is_conv else "white"
            if not is_conv and r["cl_std"] > 0:
                axes[0, 0].errorbar(aoa, r["cl_mean"], yerr=r["cl_std"], color=c, fmt="none", elinewidth=1.2, capsize=3, alpha=0.8, zorder=4)
                axes[0, 1].errorbar(r["cl_mean"], r["cd_mean"], xerr=r["cl_std"], yerr=r["cd_std"], color=c, fmt="none", elinewidth=1.1, capsize=2.5, alpha=0.75, zorder=4)
            axes[0, 0].scatter(aoa, r["cl_mean"], facecolor=fc, edgecolor=c, s=62, marker=marker, lw=1.7, zorder=6)
            axes[0, 1].scatter(r["cl_mean"], r["cd_mean"], facecolor=fc, edgecolor=c, s=62, marker=marker, lw=1.7, zorder=6)
            axes[1, 0].scatter(aoa, r["ld_mean"], facecolor=fc, edgecolor=c, s=62, marker=marker, lw=1.7, zorder=6)
            axes[1, 1].scatter(aoa, shift_cm_cfd(r), facecolor=fc, edgecolor=c, s=62, marker=marker, lw=1.7, zorder=6)

    cl_1g = 4.0 * 9.80665 / Q_S
    axes[0, 0].axhline(cl_1g, color="#666666", ls="--", lw=1.1)
    axes[0, 0].text(-3.8, cl_1g + 0.03, f"1g Level Flight ($C_L$ = {cl_1g:.3f})", fontsize=8.5, color="#555555")
    axes[0, 0].set(title="(a) Lift Curve: $C_L$ vs. $\\alpha$", xlabel="Angle of Attack $\\alpha$ (°)", ylabel="Lift Coefficient $C_L$", xlim=(-4.5, 10.8), ylim=(-0.35, 0.90))
    axes[0, 1].set(title="(b) Drag Polar: $C_D$ vs. $C_L$", xlabel="Lift Coefficient $C_L$", ylabel="Drag Coefficient $C_D$", xlim=(-0.32, 0.85), ylim=(0.0, 0.165))
    axes[1, 0].set(title="(c) Aerodynamic Efficiency: $L/D$ vs. $\\alpha$", xlabel="Angle of Attack $\\alpha$ (°)", ylabel="Lift-to-Drag Ratio $L/D$", xlim=(-1.0, 10.8), ylim=(0.0, 17.8))
    axes[1, 0].annotate(
        "V2 Washout stays converged\n(+15.3% L/D vs. Baseline)",
        xy=(7.0, 9.55), xytext=(6.0, 11.7), fontsize=8.3, fontweight="bold", color="#d62728",
        arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.2),
        bbox=dict(boxstyle="round,pad=0.3", fc="#fff5f5", ec="#d62728", lw=0.8),
    )
    axes[1, 1].axhline(0.0, color="#666666", ls="--", lw=1.0)
    axes[1, 1].set(
        title="(d) Pitching Moment $C_m$ (Shifted to $x_{ref}=0.500\\,\\mathrm{m},\\, c_{ref}=0.200\\,\\mathrm{m}$)",
        xlabel="Angle of Attack $\\alpha$ (°)", ylabel="Pitching Moment Coefficient $C_m$ (nose-up +)", xlim=(-4.5, 10.8),
    )
    for ax in axes.flat:
        ax.title.set_fontweight("bold")
        ax.grid(True)

    planform_handles = [Line2D([0], [0], color=COLORS[u], lw=2.3, label=f"{LABELS[u]} (flow5)") for u in UAV_ORDER]
    marker_handles = [
        Line2D([0], [0], marker="o", color="#222222", ls=":", lw=1.2, markerfacecolor="#222222", markersize=6.5, label="Fluent 5° (converged)"),
        Line2D([0], [0], marker="s", color="#222222", ls="None", markerfacecolor="#222222", markersize=6.5, label="Fluent 7° (converged)"),
        Line2D([0], [0], marker="s", color="#222222", ls="None", markerfacecolor="white", markeredgewidth=1.6, markersize=6.5, label="Fluent 7° (cycle-avg ±1σ)"),
        Line2D([0], [0], marker="^", color="#222222", ls="None", markerfacecolor="white", markeredgewidth=1.6, markersize=6.5, label="Fluent 10° (cycle-avg ±1σ)"),
    ]
    fig.legend(handles=planform_handles + marker_handles, loc="lower center", ncol=4, frameon=True, facecolor="white", edgecolor="#cccccc", fontsize=9.0, bbox_to_anchor=(0.5, -0.015))
    fig.suptitle("Multi-Fidelity Aerodynamic Comparison: flow5 Panel Polars vs. ANSYS Fluent RANS (18 m/s)", fontsize=13.5, fontweight="bold", y=0.985)
    plt.tight_layout(rect=[0, 0.065, 1, 0.955])
    plt.savefig(plot_dir / "fig1_polars_flow5_vs_cfd.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    # Fig 2: Relative Gains vs Baseline (%)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.4), dpi=200)
    comp_uavs = ["Elliptical", "Taper045", "Taper045_Washout3"]
    x = np.arange(len(AOA_ORDER))
    width = 0.25

    for i, uav in enumerate(comp_uavs):
        d_ld, d_cd = [], []
        for aoa in AOA_ORDER:
            base_r = cfd[(cfd["uav"] == "Baseline") & (cfd["aoa"] == aoa)].iloc[0]
            cur_r = cfd[(cfd["uav"] == uav) & (cfd["aoa"] == aoa)].iloc[0]
            d_ld.append((cur_r["ld_mean"] / base_r["ld_mean"] - 1.0) * 100.0)
            d_cd.append((cur_r["cd_mean"] / base_r["cd_mean"] - 1.0) * 100.0)
        offset = (i - 1) * width
        b1 = ax1.bar(x + offset, d_ld, width, label=LABELS[uav], color=COLORS[uav], edgecolor="#333333", linewidth=0.7)
        b2 = ax2.bar(x + offset, d_cd, width, label=LABELS[uav], color=COLORS[uav], edgecolor="#333333", linewidth=0.7)
        for bar, val in zip(b1, d_ld):
            ax1.text(bar.get_x() + bar.get_width() / 2, val + (0.45 if val >= 0 else -0.45), f"{val:+.1f}%", ha="center", va="bottom" if val >= 0 else "top", fontsize=8.8, fontweight="bold" if (uav == "Taper045_Washout3" and val > 10) else "normal")
        for bar, val in zip(b2, d_cd):
            ax2.text(bar.get_x() + bar.get_width() / 2, val + (0.45 if val >= 0 else -0.45), f"{val:+.1f}%", ha="center", va="bottom" if val >= 0 else "top", fontsize=8.8, fontweight="bold" if (uav == "Taper045_Washout3" and val < -10) else "normal")

    xlabels = ["α = 5°\n(Attached Cruise)", "α = 7°\n(Separation Onset)", "α = 10°\n(Post-Stall)"]
    ax1.axhline(0, color="#333333", lw=1.0)
    ax1.set(xticks=x, xticklabels=xlabels, ylabel="Relative $L/D$ Change vs. Baseline (%)", title="(a) Aerodynamic Efficiency Gain ($\\Delta L/D$ %)", ylim=(-8.5, 19.5))
    ax1.title.set_fontweight("bold")
    ax1.grid(True, axis="y")

    ax2.axhline(0, color="#333333", lw=1.0)
    ax2.set(xticks=x, xticklabels=xlabels, ylabel="Relative $C_D$ Change vs. Baseline (%)", title="(b) Total Drag Reduction ($\\Delta C_D$ %, Lower is Better)", ylim=(-23.5, 5.5))
    ax2.title.set_fontweight("bold")
    ax2.grid(True, axis="y")

    handles, leg_labels = ax1.get_legend_handles_labels()
    fig.legend(handles, leg_labels, loc="lower center", ncol=3, frameon=True, facecolor="white", edgecolor="#cccccc", fontsize=9.5, bbox_to_anchor=(0.5, -0.02))
    fig.suptitle("Fluent RANS Relative Performance vs. Baseline Rectangular Wing (Cycle-Averaged)", fontsize=13.0, fontweight="bold", y=0.98)
    plt.tight_layout(rect=[0, 0.06, 1, 0.94])
    plt.savefig(plot_dir / "fig2_relative_gains.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    # Fig 3: Steady-Solver Convergence at 7 deg
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12.2, 7.8), dpi=200, sharex=True)
    for uav in UAV_ORDER:
        mon_path = resolve_file([
            REPO_ROOT / "data" / "fluent" / "monitors" / f"{uav}_aoa7.out",
            REPO_ROOT / "monitors_refined" / f"{uav}_aoa7.out",
            REPO_ROOT / f"{uav}_aoa7.out",
        ])
        mon = load_monitor(mon_path)
        rel_it = mon["iter"] - mon["iter"].iloc[0]
        c = COLORS[uav]
        row_cyc = cfd[(cfd["uav"] == uav) & (cfd["aoa"] == 7)].iloc[0]
        status_str = f"Converged @ +{int(rel_it.iloc[-1])} iters" if "Converged" in str(row_cyc["status"]) else f"Oscillatory (p2p ΔCL={row_cyc['cl_p2p']:.4f})"
        ax1.plot(rel_it, mon["cl"], color=c, lw=2.0, label=f"{LABELS[uav]}  [{status_str}]")
        ax2.plot(rel_it, mon["cd"], color=c, lw=2.0, label=f"{LABELS[uav]}  [p2p ΔCD={row_cyc['cd_p2p']:.4f}]")
        if "Converged" in str(row_cyc["status"]):
            ax1.scatter(rel_it.iloc[-1], mon["cl"].iloc[-1], color=c, s=80, marker="*", zorder=7)
            ax2.scatter(rel_it.iloc[-1], mon["cd"].iloc[-1], color=c, s=80, marker="*", zorder=7)

    ax1.annotate("V2 Washout converges early\n(1e-4 residuals @ +61 iters;\nΔCL p2p = 0.0008)", xy=(61, 0.6123), xytext=(68, 0.535), fontsize=8.8, fontweight="bold", color="#d62728", arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.3), bbox=dict(boxstyle="round,pad=0.35", fc="#fff5f5", ec="#d62728", lw=0.9))
    ax1.set(ylabel="Lift Coefficient $C_L$", title="Steady-Solver Convergence at $\\alpha = 7°$ (Fluent Monitors)", ylim=(0.44, 0.72))
    ax1.title.set_fontweight("bold")
    ax1.legend(loc="lower right", fontsize=8.8, frameon=True, facecolor="white", edgecolor="#cccccc")
    ax1.grid(True)

    ax2.annotate("18.8% lower drag at same AoA\n(9.2% at matched $C_L$)\n$C_D$ = 0.0653 vs. 0.0804 Baseline", xy=(61, 0.0653), xytext=(38, 0.0565), fontsize=8.8, fontweight="bold", color="#d62728", arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.3), bbox=dict(boxstyle="round,pad=0.35", fc="#fff5f5", ec="#d62728", lw=0.9))
    ax2.set(xlabel="2nd-Order Solver Iterations at $\\alpha = 7°$ (Warm-Started from $\\alpha = 5°$)", ylabel="Drag Coefficient $C_D$", xlim=(0, 154), ylim=(0.051, 0.089))
    ax2.legend(loc="lower right", fontsize=8.8, frameon=True, facecolor="white", edgecolor="#cccccc")
    ax2.grid(True)
    plt.tight_layout()
    plt.savefig(plot_dir / "fig3_unsteady_suppression_7deg.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    # Fig 4: Drag Decomposition Audit
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 6.0), dpi=200, sharey=True)
    for ax, aoa, title in [(ax1, 5, "(a) $\\alpha = 5°$ (Attached Cruise)"), (ax2, 7, "(b) $\\alpha = 7°$ (Separation Onset)")]:
        x = np.arange(len(UAV_ORDER))
        w = 0.34
        f5_visc, f5_ind, cfd_visc, cfd_press = [], [], [], []
        for uav in UAV_ORDER:
            r_f5 = polars[uav][polars[uav]["α (°)"] == aoa].iloc[0]
            r_aud = aud[(aud["uav"] == uav) & (aud["aoa_deg"] == float(aoa))].iloc[0]
            f5_visc.append(r_f5["CD_viscous"])
            f5_ind.append(r_f5["CD_induced"])
            cfd_visc.append(r_aud["cd_visc"])
            cfd_press.append(r_aud["cd_press"])

        ax.bar(x - w / 2 - 0.02, f5_visc, w, color="#5b9bd5", edgecolor="#222222", lw=0.7, label="flow5 Viscous ($C_{D,v}$)" if aoa == 5 else None)
        ax.bar(x - w / 2 - 0.02, f5_ind, w, bottom=f5_visc, color="#a9d18e", edgecolor="#222222", lw=0.7, label="flow5 Induced ($C_{D,i}$)" if aoa == 5 else None)
        ax.bar(x + w / 2 + 0.02, cfd_visc, w, color="#2f5597", edgecolor="#222222", lw=0.7, label="Fluent Viscous ($C_{D,\\mathrm{visc}}$)" if aoa == 5 else None)
        ax.bar(x + w / 2 + 0.02, cfd_press, w, bottom=cfd_visc, color="#e06666", edgecolor="#222222", lw=0.7, label="Fluent Pressure ($C_{D,\\mathrm{press}}$)" if aoa == 5 else None)

        for i in range(len(UAV_ORDER)):
            ax.text(x[i] - w / 2 - 0.02, f5_visc[i] + f5_ind[i] + 0.0014, f"{f5_visc[i] + f5_ind[i]:.4f}", ha="center", va="bottom", fontsize=8.4, fontweight="bold")
            ax.text(x[i] + w / 2 + 0.02, cfd_visc[i] + cfd_press[i] + 0.0014, f"{cfd_visc[i] + cfd_press[i]:.4f}", ha="center", va="bottom", fontsize=8.4, color="#a61c00", fontweight="bold")
            ax.text(x[i] + w / 2 + 0.02, cfd_visc[i] / 2, f"{cfd_visc[i]:.3f}", ha="center", va="center", fontsize=7.6, color="white", fontweight="bold")
            ax.text(x[i] - w / 2 - 0.02, f5_visc[i] / 2, f"{f5_visc[i]:.3f}", ha="center", va="center", fontsize=7.6, color="white", fontweight="bold")

        ax.set(xticks=x, xticklabels=[SHORT_LABELS[u] for u in UAV_ORDER], title=title)
        ax.title.set_fontweight("bold")
        ax.grid(True, axis="y")

    ax1.set(ylabel="Drag Coefficient $C_D$", ylim=(0, 0.100))
    ax1.annotate("Fluent viscous drag (~0.015)\nis LOWER than flow5 (~0.018);\ngap is entirely pressure drag", xy=(0.20, 0.0158), xytext=(0.45, 0.076), fontsize=8.6, color="#1f3864", fontweight="bold", arrowprops=dict(arrowstyle="->", color="#1f3864", lw=1.2), bbox=dict(boxstyle="round,pad=0.35", fc="#eef4fc", ec="#2f5597", lw=0.8))
    ax2.annotate("Washout cuts pressure drag\nby 22.3% vs. Baseline at 7°", xy=(3.19, 0.0705), xytext=(1.45, 0.089), fontsize=8.6, color="#a61c00", fontweight="bold", arrowprops=dict(arrowstyle="->", color="#a61c00", lw=1.2), bbox=dict(boxstyle="round,pad=0.35", fc="#fff5f5", ec="#cc0000", lw=0.8))

    handles, leg_labels = ax1.get_legend_handles_labels()
    fig.legend(handles, leg_labels, loc="lower center", ncol=4, frameon=True, facecolor="white", edgecolor="#cccccc", fontsize=9.0, bbox_to_anchor=(0.5, -0.02))
    fig.suptitle("Post-Solve Drag Decomposition Audit: flow5 vs. ANSYS Fluent (Snapshot Audit Values)", fontsize=13.0, fontweight="bold", y=0.98)
    plt.tight_layout(rect=[0, 0.06, 1, 0.94])
    plt.savefig(plot_dir / "fig4_drag_audit_breakdown.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    audit_path = resolve_file([
        REPO_ROOT / "data" / "fluent" / "uav_audit_summary.csv",
        REPO_ROOT / "uav_audit_summary.csv",
    ])
    out_csv = audit_path.parent / "uav_cfd_results_cycle_avg.csv"

    audit_df = pd.read_csv(audit_path)
    cfd_cyc = build_cycle_avg_csv(out_csv)

    polars = {
        uav: load_flow5_polar(resolve_file([
            REPO_ROOT / "data" / "flow5" / fname,
            REPO_ROOT / fname,
        ]))
        for uav, fname in FLOW5_FILES.items()
    }

    plot_dir = REPO_ROOT / "assets" / "plots"
    plot_all(polars, cfd_cyc, audit_df, plot_dir)
    print(f"Wrote {out_csv} ({len(cfd_cyc)} rows) and 4 figures to {plot_dir}")


if __name__ == "__main__":
    main()