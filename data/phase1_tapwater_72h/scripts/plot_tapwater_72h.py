#!/usr/bin/env python3
"""
Generate 4 publication-grade (300 DPI) figures for the Phase 1 72.93-hour
tap-water bench burn-in dataset (raw, honest, zero-fluff presentation).

Inputs (READ-ONLY — raw CSV is never touched):
  ../processed/tapwater_72h_annotated.csv
  ../processed/tapwater_72h_summary.json

Outputs (300 DPI PNG):
  ../figures/fig1_overview_72h_timeseries.png
  ../figures/fig2_barometer_s2_rls5x5.png
  ../figures/fig3_sensor_stability_and_seal_ab.png
  ../figures/fig4_timing_jitter_and_scorecard.png
"""

from __future__ import annotations

import csv
from datetime import datetime
import json
from pathlib import Path
from typing import Any, Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np


BASE_DIR = Path(__file__).resolve().parent.parent
ANNOTATED_CSV = BASE_DIR / "processed" / "tapwater_72h_annotated.csv"
SUMMARY_JSON = BASE_DIR / "processed" / "tapwater_72h_summary.json"
FIGURES_DIR = BASE_DIR / "figures"

# Colorblind-friendly palette (Okabe-Ito + neutral slate accents)
C_BLUE = "#0072B2"
C_VERMILION = "#D55E00"
C_TEAL = "#009E73"
C_AMBER = "#E69F00"
C_PURPLE = "#9E3B7B"
C_SKY = "#56B4E9"
C_SLATE = "#1E293B"
C_MUTED = "#64748B"
C_LIGHT_GRAY = "#CBD5E1"
C_GRID = "#E2E8F0"
C_MAINT_BG = "#FEF3C7"
C_MAINT_EDGE = "#D97706"
C_ALARM_BG = "#FEE2E2"
C_WARMUP_BG = "#F1F5F9"


def configure_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "font.size": 9.0,
            "axes.titlesize": 10.2,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.2,
            "axes.labelcolor": C_SLATE,
            "axes.edgecolor": "#94A3B8",
            "axes.linewidth": 0.85,
            "xtick.labelsize": 8.4,
            "ytick.labelsize": 8.4,
            "xtick.color": "#334155",
            "ytick.color": "#334155",
            "grid.color": C_GRID,
            "grid.linewidth": 0.65,
            "grid.linestyle": "-",
            "legend.fontsize": 8.0,
            "legend.frameon": True,
            "legend.framealpha": 0.95,
            "legend.edgecolor": "#CBD5E1",
            "figure.facecolor": "#FFFFFF",
            "axes.facecolor": "#FFFFFF",
            "savefig.facecolor": "#FFFFFF",
            "savefig.dpi": 300,
        }
    )


def load_data() -> Tuple[List[Dict[str, Any]], Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    with ANNOTATED_CSV.open("r", encoding="utf-8", newline="") as fp:
        reader = csv.DictReader(fp)
        for r in reader:
            rows.append(
                {
                    "seq": int(r["seq"]),
                    "uptime_s": int(r["uptime_s"]),
                    "t_water_c": float(r["t_water_c"]),
                    "t_air_c": float(r["t_air_c"]),
                    "rh_pct": float(r["rh_pct"]),
                    "p_hpa": float(r["p_hpa"]),
                    "tds_mV": float(r["tds_mV"]),
                    "turb_adc_mV": float(r["turb_adc_mV"]),
                    "ph_adc_mV": float(r["ph_adc_mV"]),
                    "bat_adc_mV": float(r["bat_adc_mV"]),
                    "bat_V": float(r["bat_V"]),
                    "lora_ok": int(r["lora_ok"]),
                    "global_row": int(r["global_row"]),
                    "segment_id": int(r["segment_id"]),
                    "dt_s": None if r["dt_s"] == "" else int(r["dt_s"]),
                    "cum_active_h": float(r["cum_active_h"]),
                    "approx_dt": datetime.fromisoformat(r["approx_local_time_utc7"]),
                    "qc_flag": r["qc_flag"],
                    "turb_clean_mV": np.nan if r["turb_clean_mV"] == "" else float(r["turb_clean_mV"]),
                    "t_diff_c": float(r["t_air_minus_t_water_c"]),
                    "tds_est_ppm": float(r["tds_est_ppm_uncal_25c"]),
                    "rls_p_fit_hpa": float(r["rls_p_fit_hpa"]),
                    "rls_p_resid_hpa": float(r["rls_p_resid_hpa"]),
                }
            )
    summary = json.loads(SUMMARY_JSON.read_text(encoding="utf-8"))
    return rows, summary


def run_verbatim_rls_seg23(rows: List[Dict[str, Any]]) -> Dict[str, np.ndarray]:
    """Reproduce exact verbatim Paper #1 float32 RLS 5x5 + EWMA + Dual-EWMA HP on Seg 2 + Seg 3."""
    s23 = [r for r in rows if r["segment_id"] in (2, 3)]
    t0 = s23[0]["approx_dt"]
    t_h = np.array([(r["approx_dt"] - t0).total_seconds() / 3600.0 for r in s23], dtype=np.float64)
    p = np.array([r["p_hpa"] for r in s23], dtype=np.float64)
    seg = np.array([r["segment_id"] for r in s23], dtype=int)
    seq = np.array([r["seq"] for r in s23], dtype=int)
    upd = seq >= 4

    p_ref = np.float32(1010.0)
    w1 = np.float32(2.0 * np.pi / 24.0)
    w2 = np.float32(2.0 * np.pi / 12.0)
    lam = np.float32(0.990)
    inv_lam = np.float32(1.0) / lam
    huber = np.float32(0.50)
    warmup = 24.0
    alpha_ew = np.float32(0.42)
    one_m_ew = np.float32(1.0) - alpha_ew
    alpha_slow = np.float32(0.04)
    one_m_s = np.float32(1.0) - alpha_slow
    th_hi = np.float32(0.55)
    th_lo = np.float32(0.30)

    theta = np.zeros(5, dtype=np.float32)
    P = np.eye(5, dtype=np.float32) * np.float32(25.0)
    phi = np.zeros(5, dtype=np.float32)

    n = len(t_h)
    p_pred = np.full(n, np.nan, dtype=np.float32)
    resid = np.full(n, np.nan, dtype=np.float32)
    ewma = np.zeros(n, dtype=np.float32)
    hp = np.zeros(n, dtype=np.float32)
    trig = np.zeros(n, dtype=bool)
    trig_hp = np.zeros(n, dtype=bool)

    ew_val = np.float32(0.0)
    ew_f, ew_s = np.float32(0.0), np.float32(0.0)
    st, on_c, off_c = 0, 0, 0
    st_hp, on_hp, off_hp = 0, 0, 0

    for i in range(n):
        th = np.float32(t_h[i])
        phi[0] = np.float32(1.0)
        phi[1] = np.cos(np.float32(w1 * th))
        phi[2] = np.sin(np.float32(w1 * th))
        phi[3] = np.cos(np.float32(w2 * th))
        phi[4] = np.sin(np.float32(w2 * th))

        y_hat = np.float32(np.dot(phi, theta))
        p_pred[i] = np.float32(p_ref + y_hat)
        err = np.float32(np.float32(p[i]) - p_ref - y_hat)
        resid[i] = err

        if bool(upd[i]):
            err_u = err if t_h[i] < warmup else np.float32(np.clip(err, -huber, huber))
            P_phi = (P @ phi).astype(np.float32)
            k = (P_phi / np.float32(lam + np.dot(phi, P_phi))).astype(np.float32)
            theta = (theta + k * err_u).astype(np.float32)
            P = ((P - np.outer(k, P_phi)) * inv_lam).astype(np.float32)
            P = (np.float32(0.5) * (P + P.T)).astype(np.float32)

            ew_f = np.float32(alpha_ew * err + one_m_ew * ew_f)
            ew_s = np.float32(alpha_slow * err + one_m_s * ew_s)
            d_hp = np.float32(ew_f - ew_s)
            hp[i] = d_hp

            if t_h[i] >= warmup:
                ew_val = np.float32(alpha_ew * err + one_m_ew * ew_val)
                ewma[i] = ew_val
                if st == 0:
                    on_c = on_c + 1 if ew_val >= th_hi else 0
                    if on_c >= 2:
                        st, on_c, off_c = 1, 0, 0
                else:
                    off_c = off_c + 1 if ew_val <= th_lo else 0
                    if off_c >= 2:
                        st, on_c, off_c = 0, 0, 0
                trig[i] = (st == 1)

                if st_hp == 0:
                    on_hp = on_hp + 1 if d_hp >= th_hi else 0
                    if on_hp >= 2:
                        st_hp, on_hp, off_hp = 1, 0, 0
                else:
                    off_hp = off_hp + 1 if d_hp <= th_lo else 0
                    if off_hp >= 2:
                        st_hp, on_hp, off_hp = 0, 0, 0
                trig_hp[i] = (st_hp == 1)
            else:
                ewma[i] = ew_val
        else:
            ewma[i] = ew_val
            hp[i] = np.float32(ew_f - ew_s)
            trig[i] = (st == 1)
            trig_hp[i] = (st_hp == 1)

    return {
        "t_h": t_h,
        "p": p,
        "seg": seg,
        "seq": seq,
        "upd": upd,
        "p_pred": p_pred.astype(np.float64),
        "resid": resid.astype(np.float64),
        "ewma": ewma.astype(np.float64),
        "hp": hp.astype(np.float64),
        "trig": trig,
        "trig_hp": trig_hp,
    }


def plot_fig1_overview(rows: List[Dict[str, Any]], summary: Dict[str, Any]) -> Path:
    t = np.array([r["cum_active_h"] for r in rows])
    seg = np.array([r["segment_id"] for r in rows])
    seq = np.array([r["seq"] for r in rows])
    tw = np.array([r["t_water_c"] for r in rows])
    ta = np.array([r["t_air_c"] for r in rows])
    rh = np.array([r["rh_pct"] for r in rows])
    ph_p = np.array([r["p_hpa"] for r in rows])
    tds = np.array([r["tds_mV"] for r in rows])
    turb_raw = np.array([r["turb_adc_mV"] for r in rows])
    turb_clean = np.array([r["turb_clean_mV"] for r in rows])
    ph_mv = np.array([r["ph_adc_mV"] for r in rows])
    lora = np.array([r["lora_ok"] for r in rows])
    bat_v = np.array([r["bat_V"] for r in rows])

    seg1_end = float(t[seg == 1][-1])
    seg2_end = float(t[seg == 2][-1])
    maint_mask = np.array([r["qc_flag"] == "MAINT_TURB_UNPLUGGED" for r in rows])
    maint_start = float(t[maint_mask][0])
    maint_end = float(t[maint_mask][-1])

    fig, axes = plt.subplots(
        6,
        1,
        figsize=(12.8, 14.0),
        sharex=True,
        gridspec_kw={"height_ratios": [1.22, 1.15, 1.16, 1.25, 1.12, 0.88], "hspace": 0.25},
    )
    fig.subplots_adjust(top=0.925)

    fig.suptitle(
        "Phase 1 Bench Burn-In Overview: 72.93 h Continuous Tap-Water Telemetry (n = 884 rows)",
        fontsize=13.0,
        fontweight="bold",
        color=C_SLATE,
        y=0.978,
    )
    fig.text(
        0.5,
        0.953,
        "3 power-cycle segments (Seg 1: 0.34 h | Seg 2: 17.00 h | Seg 3: 55.59 h) · Open-lid ABS box, room A/C ~30 °C + fan · Approx. UTC+07:00 (no RTC) · Analog channels in raw uncalibrated mV",
        ha="center",
        va="top",
        fontsize=8.35,
        color=C_MUTED,
    )

    def add_shared_markers(ax: plt.Axes, show_top_labels: bool = False) -> None:
        ax.axvspan(maint_start, maint_end, color=C_MAINT_BG, alpha=0.85, zorder=0)
        ax.axvline(maint_start, color=C_MAINT_EDGE, ls=":", lw=0.9, alpha=0.85, zorder=1)
        ax.axvline(maint_end, color=C_MAINT_EDGE, ls=":", lw=0.9, alpha=0.85, zorder=1)
        ax.axvline(seg1_end, color=C_MUTED, ls="--", lw=1.0, alpha=0.85, zorder=2)
        ax.axvline(seg2_end, color=C_MUTED, ls="--", lw=1.0, alpha=0.85, zorder=2)
        ax.grid(True, axis="both", alpha=0.7)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        if show_top_labels:
            ax.annotate(
                "Seg 1\n(0.34 h)",
                xy=(seg1_end * 0.6, 32.85),
                xytext=(2.2, 32.85),
                fontsize=7.6,
                fontweight="bold",
                color=C_SLATE,
                ha="left",
                va="center",
                bbox={"boxstyle": "round,pad=0.18", "facecolor": "#F8FAFC", "edgecolor": C_LIGHT_GRAY, "lw": 0.7},
                arrowprops={"arrowstyle": "->", "color": C_MUTED, "lw": 0.9},
                zorder=6,
            )
            ax.text(
                13.0,
                32.85,
                "Seg 2\n(17.00 h)",
                ha="center",
                va="center",
                fontsize=7.8,
                fontweight="bold",
                color=C_SLATE,
                bbox={"boxstyle": "round,pad=0.18", "facecolor": "#F8FAFC", "edgecolor": C_LIGHT_GRAY, "lw": 0.7},
                zorder=6,
            )
            ax.text(
                57.5,
                32.85,
                "Seg 3 (55.59 h)",
                ha="center",
                va="center",
                fontsize=8.0,
                fontweight="bold",
                color=C_SLATE,
                bbox={"boxstyle": "round,pad=0.18", "facecolor": "#F8FAFC", "edgecolor": C_LIGHT_GRAY, "lw": 0.7},
                zorder=6,
            )
            ax.text(
                (maint_start + maint_end) * 0.5,
                32.85,
                "MJKDZ Sealant\nUnplug (2.17 h)",
                ha="center",
                va="center",
                fontsize=7.4,
                fontweight="bold",
                color="#92400E",
                bbox={"boxstyle": "round,pad=0.20", "facecolor": "#FFFBEB", "edgecolor": C_MAINT_EDGE, "lw": 0.75},
                zorder=6,
            )

    # Panel (a): Water & Open-Lid Box Air Temperature
    ax = axes[0]
    ax.plot(t, ta, color=C_VERMILION, lw=1.4, label="Open-Lid Box Air Temp (BME280)")
    ax.plot(t, tw, color=C_BLUE, lw=1.45, label="Water Temp (DS18B20)")
    ax.fill_between(t, tw, ta, color="#FED7AA", alpha=0.35, label="Open-lid air − water offset (+1.75 ± 0.41 °C)")
    ax.set_ylim(26.2, 33.7)
    ax.set_yticks([27, 28, 29, 30, 31, 32, 33])
    ax.set_ylabel("Temperature (°C)")
    ax.set_title("(a) Water & Open-Lid Housing Air Temperature", loc="left", pad=6)
    add_shared_markers(ax, show_top_labels=True)
    ax.legend(loc="lower left", ncol=3, handlelength=1.8, columnspacing=1.0)

    # Panel (b): Barometric Pressure & Housing RH
    ax = axes[1]
    ax2 = ax.twinx()
    l1 = ax.plot(t, ph_p, color=C_BLUE, lw=1.45, label="Barometric Pressure (hPa, left)")
    l2 = ax2.plot(t, rh, color=C_TEAL, lw=1.25, alpha=0.88, label="Open-Lid Box RH (%, right)")
    ax.set_ylim(998.2, 1005.8)
    ax2.set_ylim(25.0, 58.0)
    ax.set_ylabel("Pressure (hPa)", color=C_BLUE)
    ax2.set_ylabel("Box RH (%)", color=C_TEAL)
    ax.tick_params(axis="y", colors=C_BLUE)
    ax2.tick_params(axis="y", colors=C_TEAL)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_color(C_TEAL)
    ax.set_title("(b) Tropical Indoor Barometric Pressure (S2 Semidiurnal Tide) & Relative Humidity", loc="left", pad=5)
    add_shared_markers(ax)
    lines = l1 + l2
    ax.legend(lines, [l.get_label() for l in lines], loc="upper left", ncol=2, handlelength=1.8)

    # Panel (c): Raw Uncalibrated TDS (NO forced global OLS across 5 abrupt steps!)
    ax = axes[2]
    ax.plot(t, tds, color=C_TEAL, lw=1.35, label="Raw TDS (SMT3251, uncalibrated mV · Seg 3 net 205 → 248 mV)")
    # Mark key abrupt step events honestly
    def get_s3_point(target_seq: int) -> Tuple[float, float]:
        r = [row for row in rows if row["segment_id"] == 3 and row["seq"] == target_seq][0]
        return float(r["cum_active_h"]), float(r["tds_mV"])

    t213, y213 = get_s3_point(213)
    t271, y271 = get_s3_point(271)
    t388, y388 = get_s3_point(388)
    ax.scatter([t213, t271, t388], [y213, y271, y388], color=C_VERMILION, s=22, zorder=5, label="Abrupt steps (1 unlogged top-up + handling; no global OLS)")

    ax.annotate(
        "−15 mV step\n(#213)",
        xy=(t213, y213),
        xytext=(21.0, 244),
        fontsize=7.3,
        color=C_SLATE,
        bbox={"boxstyle": "round,pad=0.20", "facecolor": "#FFFFFF", "edgecolor": C_LIGHT_GRAY},
        arrowprops={"arrowstyle": "->", "color": C_VERMILION, "lw": 0.85},
    )
    ax.annotate(
        "Handling steps\n(+19/−23/+18 mV)",
        xy=(t271, y271),
        xytext=(38.6, 255),
        fontsize=7.25,
        color=C_SLATE,
        ha="right",
        bbox={"boxstyle": "round,pad=0.20", "facecolor": "#FFFFFF", "edgecolor": C_LIGHT_GRAY},
        arrowprops={"arrowstyle": "->", "color": C_VERMILION, "lw": 0.85},
    )
    ax.annotate(
        "−17 mV step\n(#388)",
        xy=(t388, y388),
        xytext=(t388 + 3.2, 213),
        fontsize=7.4,
        color=C_SLATE,
        bbox={"boxstyle": "round,pad=0.20", "facecolor": "#FFFFFF", "edgecolor": C_LIGHT_GRAY},
        arrowprops={"arrowstyle": "->", "color": C_VERMILION, "lw": 0.85},
    )

    ax.set_ylim(172, 272)
    ax.set_ylabel("TDS\n(raw uncal. mV)")
    ax.set_title("(c) Raw Uncalibrated TDS Signal (Evaporation + 5 Abrupt Step Discontinuities)", loc="left", pad=5)
    add_shared_markers(ax)
    ax.legend(loc="lower right", ncol=2, handlelength=1.6, fontsize=7.6)

    # Panel (d): Raw & Clean Turbidity + 2500 mV Safety Ceiling
    ax = axes[3]
    ax.plot(t, turb_raw, color="#94A3B8", lw=1.1, label="Raw Turbidity incl. maint. drop (n = 884)")
    ax.plot(t, turb_clean, color=C_BLUE, lw=1.45, label="Clean Turbidity (n = 858, mean 1,522.2 ± 22.4 mV)")
    ax.axhline(
        2500,
        color=C_VERMILION,
        ls="--",
        lw=1.25,
        label="GPIO 34 ADC safety ceiling (2,500 mV; peak 1,752 mV)",
    )
    ax.set_ylim(0, 2750)
    ax.set_yticks([0, 500, 1000, 1500, 2000, 2500])
    ax.set_ylabel("Turbidity\n(raw uncal. mV)")
    ax.set_title("(d) Raw & Clean Uncalibrated Turbidity (MJKDZ Optical Sensor via 1:2 Divider)", loc="left", pad=5)
    add_shared_markers(ax)
    ax.annotate(
        "Unplugged ADC floor: 142 mV\n(Seg 3 seq 271–296, n = 26; rear-cavity seal)",
        xy=((maint_start + maint_end) * 0.5, 165),
        xytext=(maint_end + 3.0, 430),
        fontsize=7.6,
        color="#92400E",
        bbox={"boxstyle": "round,pad=0.24", "facecolor": "#FFFBEB", "edgecolor": C_MAINT_EDGE, "lw": 0.8},
        arrowprops={"arrowstyle": "->", "color": C_MAINT_EDGE, "lw": 0.95},
    )
    ax.legend(loc="upper right", ncol=1, handlelength=1.8)

    # Panel (e): Raw Uncalibrated pH
    ax = axes[4]
    ax.plot(t, ph_mv, color=C_PURPLE, lw=1.25, label="Raw pH (PH-4502C, separate halved bottle, uncalibrated mV)")
    ss_mean = summary["ph_warmup_drift_and_noise"]["overall_steady_seq_ge_16"]["mean"]
    ax.axhline(ss_mean, color=C_SLATE, ls=":", lw=1.0, alpha=0.75, label=f"Steady mean (seq ≥ 16): {ss_mean:,.1f} mV")
    spike_row = [r for r in rows if r["segment_id"] == 3 and r["seq"] == 645][0]
    ax.scatter([spike_row["cum_active_h"]], [spike_row["ph_adc_mV"]], color=C_VERMILION, s=28, zorder=5)
    ax.annotate(
        "Isolated impulse (1,628 mV)\nNo C104 cap on GPIO 39",
        xy=(spike_row["cum_active_h"], spike_row["ph_adc_mV"]),
        xytext=(spike_row["cum_active_h"] - 19.5, 1622),
        fontsize=7.6,
        color=C_SLATE,
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "#FFFFFF", "edgecolor": C_LIGHT_GRAY},
        arrowprops={"arrowstyle": "->", "color": C_VERMILION, "lw": 0.9},
    )
    ax.set_ylim(1375, 1705)
    ax.set_ylabel("pH\n(raw uncal. mV)")
    ax.set_title("(e) Raw Uncalibrated pH Signal (Boot Transients & Unbuffered GPIO 39 Noise)", loc="left", pad=5)
    add_shared_markers(ax)
    ax.legend(loc="upper left", bbox_to_anchor=(0.025, 0.97), ncol=2, handlelength=1.8)

    # Panel (f): LoRa TX & Battery Voltage
    ax = axes[5]
    ax2 = ax.twinx()
    l1 = ax.step(t, lora, where="mid", color=C_TEAL, lw=1.5, label="LoRa TX Logged (lora_ok = 884/884, ≤ +14 dBm)")
    ax.fill_between(t, 0, lora, step="mid", color=C_TEAL, alpha=0.14)
    l2 = ax2.plot(t, bat_v, color=C_AMBER, ls="--", lw=1.6, label="Battery Rail bat_V = 0.28 V (empty 18650 holder)")
    ax.set_ylim(-0.08, 1.42)
    ax.set_yticks([0, 1])
    ax.set_yticklabels(["Fail (0)", "OK (1)"])
    ax2.set_ylim(0.0, 1.0)
    ax2.set_yticks([0.0, 0.28, 0.6, 1.0])
    ax.set_ylabel("LoRa Status", color=C_TEAL)
    ax2.set_ylabel("bat_V (V)", color="#B45309")
    ax.tick_params(axis="y", colors=C_TEAL)
    ax2.tick_params(axis="y", colors="#B45309")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_color(C_AMBER)
    ax.set_title("(f) LoRa Telemetry Status & Empty Battery-Holder ADC Floor (USB 5 V Powered)", loc="left", pad=5)
    add_shared_markers(ax)
    lines = l1 + l2
    ax.legend(lines, [l.get_label() for l in lines], loc="upper right", ncol=2, handlelength=1.8)

    ax.set_xlim(0.0, 73.2)
    ax.set_xticks(np.arange(0, 73, 6))
    ax.set_xlabel("Cumulative Active Runtime (hours, exact via ESP32 uptime_s)")

    out_path = FIGURES_DIR / "fig1_overview_72h_timeseries.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)
    return out_path


def plot_fig2_barometer_rls(rows: List[Dict[str, Any]], summary: Dict[str, Any]) -> Path:
    rls = run_verbatim_rls_seg23(rows)
    t_h = rls["t_h"]
    p = rls["p"]
    seg = rls["seg"]
    upd = rls["upd"]
    p_pred = rls["p_pred"]
    resid = rls["resid"]
    ewma = rls["ewma"]
    hp = rls["hp"]
    trig = rls["trig"]

    s23_stats = summary["rls_5x5_tropical_indoor_barometer"]["continuous_seg2_plus_seg3"]["post_warmup_24h"]
    eval_mask = upd & (t_h >= 24.0)
    rmse_check = float(np.sqrt(np.mean(resid[eval_mask] ** 2)))
    assert abs(rmse_check - s23_stats["resid_rmse_hpa"]) < 5e-4, f"RMSE mismatch: {rmse_check}"

    steady_idx = np.where(upd)[0]
    t_st = t_h[steady_idx]
    p_st = p[steady_idx]
    pred_st = p_pred[steady_idx].copy()
    resid_st = resid[steady_idx].copy()
    pred_st[0] = np.nan
    resid_st[0] = np.nan
    ewma_st = ewma[steady_idx].copy()
    hp_st = hp[steady_idx].copy()
    ewma_st[t_st < 24.0] = np.nan
    hp_st[t_st < 24.0] = np.nan

    seg3_start_t = float(t_h[seg == 3][0])

    episodes: List[Tuple[float, float]] = []
    in_ep = False
    ep0 = 0.0
    for i in range(len(t_h)):
        if trig[i] and not in_ep:
            in_ep = True
            ep0 = float(t_h[i])
        elif (not trig[i]) and in_ep:
            in_ep = False
            episodes.append((ep0, float(t_h[i - 1])))
    if in_ep:
        episodes.append((ep0, float(t_h[-1])))

    fig, (ax1, ax2) = plt.subplots(
        2,
        1,
        figsize=(12.4, 8.3),
        sharex=True,
        gridspec_kw={"height_ratios": [1.22, 1.0], "hspace": 0.19},
    )
    fig.subplots_adjust(top=0.895)

    fig.suptitle(
        "Causal RLS 5×5 (140 B, float32) Atmospheric-Tide Filter on Tropical Indoor Barometer",
        fontsize=12.6,
        fontweight="bold",
        color=C_SLATE,
        y=0.975,
    )
    fig.text(
        0.5,
        0.938,
        "48.7 h calm-weather sanity check (0 real storms) · Seg 2 + Seg 3 (~72.7 h across 8.7-min SD gap) · λ = 0.990, Huber ±0.50 hPa, EWMA α = 0.42",
        ha="center",
        va="top",
        fontsize=8.55,
        color=C_MUTED,
    )

    # Panel (a): Observed vs RLS 5x5 prediction
    ax1.axvspan(0, 24.0, color=C_WARMUP_BG, alpha=0.9, zorder=0)
    ax1.axvline(24.0, color=C_SLATE, ls="-.", lw=1.0, alpha=0.75, zorder=2)
    ax1.axvline(seg3_start_t, color=C_MUTED, ls="--", lw=0.95, alpha=0.85, zorder=2)
    for ep_a, ep_b in episodes:
        ax1.axvspan(ep_a, ep_b, color=C_ALARM_BG, alpha=0.65, zorder=0)

    ax1.plot(t_st, p_st, color=C_BLUE, lw=1.65, label="Observed Tropical Indoor Pressure (BME280, hPa)")
    ax1.plot(t_st, pred_st, color=C_VERMILION, lw=1.4, ls="--", label="Causal RLS 5×5 Prediction (DC + S1 24 h + S2 12 h)")

    ax1.set_ylim(998.0, 1006.7)
    ax1.set_yticks([999, 1000, 1001, 1002, 1003, 1004, 1005, 1006])
    ax1.set_ylabel("Barometric Pressure (hPa)")
    ax1.set_title("(a) Observed Tropical Semidiurnal Barometric Tide vs. Causal RLS 5×5 One-Step Forecast", loc="left", pad=6)
    ax1.grid(True, alpha=0.7)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    ax1.text(
        8.2,
        1006.25,
        "24 h Cold-Start Warmup\n(RLS learning S1 & S2)",
        ha="center",
        va="top",
        fontsize=7.9,
        color=C_MUTED,
        fontweight="bold",
    )
    ax1.annotate(
        "Seg 2 → Seg 3\n(8.7-min SD gap)",
        xy=(seg3_start_t, 1004.55),
        xytext=(seg3_start_t + 1.8, 1004.55),
        ha="left",
        va="center",
        fontsize=7.55,
        color=C_SLATE,
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "#FFFFFF", "edgecolor": C_LIGHT_GRAY, "alpha": 0.94},
        arrowprops={"arrowstyle": "->", "color": C_MUTED, "lw": 0.9},
        zorder=5,
    )

    stats_txt = (
        f"Post-24 h Calm Sanity Check (n = {s23_stats['n_eval']}, {s23_stats['duration_h']:.1f} h, 0 storms): "
        f"RMSE = {s23_stats['resid_rmse_hpa']:.3f} hPa | MAE = {s23_stats['resid_mae_hpa']:.3f} hPa | "
        f"SD cut = {s23_stats['sd_reduction_pct']:.1f}%\n"
        f"OLS Tide Suppression: S2 = {s23_stats['s2_ols_suppression_pct']:.1f}%, S1 = {s23_stats['s1_ols_suppression_pct']:.1f}% | "
        f"State RAM = 140 B | 0 NaN | max |f32−f64| = 5.7×10⁻⁵ hPa"
    )
    ax1.text(
        0.55,
        0.965,
        stats_txt,
        transform=ax1.transAxes,
        ha="center",
        va="top",
        fontsize=7.4,
        color=C_SLATE,
        bbox={"boxstyle": "round,pad=0.32", "facecolor": "#FFFFFF", "edgecolor": "#CBD5E1", "alpha": 0.96},
        zorder=6,
    )
    ax1.legend(loc="lower left", bbox_to_anchor=(0.01, 0.03), ncol=1, handlelength=2.0, fontsize=7.8)

    # Panel (b): Residuals & Storm Trigger Margin
    ax2.axvspan(0, 24.0, color=C_WARMUP_BG, alpha=0.9, zorder=0)
    ax2.axvline(24.0, color=C_SLATE, ls="-.", lw=1.0, alpha=0.75, zorder=2)
    ax2.axvline(seg3_start_t, color=C_MUTED, ls="--", lw=0.95, alpha=0.85, zorder=2)
    for idx_ep, (ep_a, ep_b) in enumerate(episodes):
        ax2.axvspan(
            ep_a,
            ep_b,
            color=C_ALARM_BG,
            alpha=0.80,
            zorder=0,
            label="Frozen V2.2 synoptic-lag false-alarm episodes (2×, 7.0% duty)" if idx_ep == 0 else None,
        )

    ax2.axhline(0.0, color=C_MUTED, lw=0.85, zorder=1)
    ax2.axhline(0.55, color=C_VERMILION, ls="--", lw=1.25, label="Storm-trigger ON threshold (+0.55 hPa, dwell = 2)")
    ax2.axhline(0.30, color=C_AMBER, ls=":", lw=1.15, label="Schmitt OFF hysteresis (+0.30 hPa)")

    ax2.plot(t_st, resid_st, color="#94A3B8", lw=1.0, alpha=0.85, label="Causal residual r(t) = p(t) − p̂(t)")
    ax2.plot(t_st, ewma_st, color=C_BLUE, lw=1.65, label="Frozen V2.2 EWMA (α = 0.42; peak +0.656 hPa)")
    ax2.plot(
        t_st,
        hp_st,
        color=C_TEAL,
        lw=1.55,
        label="In-sample calm-only Dual-EWMA HP (+4 B, α_slow = 0.04; peak +0.399 hPa, unvalidated on storms)",
    )

    ax2.set_ylim(-0.62, 0.98)
    ax2.set_ylabel("Residual / Trigger Metric (hPa)")
    ax2.set_xlabel("Elapsed Wall-Clock Time from Seg 2 Boot (hours; approx. UTC+07:00)")
    ax2.set_title("(b) Calm-Weather Residual, Frozen V2.2 Synoptic-Lag Alerts & In-Sample Calm-Only Dual-EWMA", loc="left", pad=6)
    ax2.grid(True, alpha=0.7)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    if len(episodes) >= 2:
        ep1_mid = 0.5 * (episodes[0][0] + episodes[0][1])
        ep2_mid = 0.5 * (episodes[1][0] + episodes[1][1])
        ax2.annotate(
            "Ep 1: +0.656 hPa\n(midnight ridge)",
            xy=(ep1_mid, 0.656),
            xytext=(ep1_mid - 11.5, 0.77),
            fontsize=7.6,
            color="#991B1B",
            fontweight="bold",
            arrowprops={"arrowstyle": "->", "color": C_VERMILION, "lw": 0.9},
        )
        ax2.annotate(
            "Ep 2: +0.573 hPa\n(1004.7 hPa crest)",
            xy=(ep2_mid, 0.573),
            xytext=(ep2_mid + 2.2, 0.77),
            fontsize=7.6,
            color="#991B1B",
            fontweight="bold",
            arrowprops={"arrowstyle": "->", "color": C_VERMILION, "lw": 0.9},
        )

    ax2.text(
        11.5,
        -0.52,
        "Warmup suppressed\n(triggers gated off)",
        ha="center",
        va="bottom",
        fontsize=7.8,
        color=C_MUTED,
    )

    ax2.set_xlim(0.0, 73.2)
    ax2.set_xticks(np.arange(0, 73, 6))
    ax2.legend(loc="upper center", bbox_to_anchor=(0.50, -0.22), ncol=2, handlelength=1.8, columnspacing=1.2, fontsize=7.55)

    out_path = FIGURES_DIR / "fig2_barometer_s2_rls5x5.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)
    return out_path


def plot_fig3_diagnostics(rows: List[Dict[str, Any]], summary: Dict[str, Any]) -> Path:
    fig, axes = plt.subplots(
        2,
        2,
        figsize=(13.4, 10.0),
        gridspec_kw={"wspace": 0.25, "hspace": 0.35},
    )
    fig.subplots_adjust(top=0.895)

    fig.suptitle(
        "Phase 1 Sensor Diagnostics: Same-Unit Seal A/B, pH Noise, TDS Steps & Open-Lid Offset",
        fontsize=12.6,
        fontweight="bold",
        color=C_SLATE,
        y=0.975,
    )
    fig.text(
        0.5,
        0.940,
        "Derived from tapwater_72h_annotated.csv (n = 884) · All analog channels in raw uncalibrated mV · Sample SD (ddof = 1)",
        ha="center",
        va="top",
        fontsize=8.6,
        color=C_MUTED,
    )

    # ------------------------------------------------------------------
    # (a) MJKDZ Turbidity Pre-Seal vs Post-Seal (Seg 3, Same Unit)
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    s3_pre = np.array([r["turb_adc_mV"] for r in rows if r["segment_id"] == 3 and 4 <= r["seq"] <= 270])
    s3_post = np.array([r["turb_adc_mV"] for r in rows if r["segment_id"] == 3 and 297 <= r["seq"] <= 670])
    s3_post_in = s3_post[s3_post >= 1490]

    bins = np.arange(1494, 1548, 2.0)
    ax.hist(
        s3_pre,
        bins=bins,
        density=True,
        color=C_BLUE,
        alpha=0.58,
        edgecolor="#FFFFFF",
        lw=0.6,
        label=f"Pre-seal (seq 4–270, n = {len(s3_pre)})",
    )
    ax.hist(
        s3_post_in,
        bins=bins,
        density=True,
        color=C_VERMILION,
        alpha=0.52,
        edgecolor="#FFFFFF",
        lw=0.6,
        label=f"Post-seal (seq 297–670, n = {len(s3_post)}*)",
    )
    m_pre = float(np.mean(s3_pre))
    m_post = float(np.mean(s3_post))
    ax.axvline(m_pre, color=C_BLUE, ls="--", lw=1.6)
    ax.axvline(m_post, color=C_VERMILION, ls="--", lw=1.6)

    y_top = ax.get_ylim()[1]
    ax.set_ylim(0, y_top * 1.62)
    y_arr = y_top * 1.07
    ax.annotate(
        "",
        xy=(m_post, y_arr),
        xytext=(m_pre, y_arr),
        arrowprops={"arrowstyle": "<->", "color": C_SLATE, "lw": 1.35},
    )
    ax.text(
        0.5 * (m_pre + m_post),
        y_arr + y_top * 0.04,
        f"Δmean = {m_post - m_pre:.1f} mV",
        ha="center",
        va="bottom",
        fontsize=8.1,
        fontweight="bold",
        color=C_SLATE,
        bbox={"boxstyle": "round,pad=0.14", "facecolor": "#FFFFFF", "edgecolor": "none", "alpha": 0.85},
    )
    ax.text(
        0.975,
        0.96,
        f"Same unit (rear-cavity ZHANLIDA/JC-804B)\n"
        f"Immediate return: 1,542–1,543 mV (#297–298)\n"
        f"−10.7 mV shift driven by temp (r = −0.78)\n"
        f"  + indoor lights (curtains drawn)\n"
        f"Pre: {m_pre:.1f}±{np.std(s3_pre, ddof=1):.1f} | Post: {m_post:.1f}±{np.std(s3_post, ddof=1):.1f} mV\n"
        f"*1 multi-ch glitch #410 (1,404 mV) off-axis",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=6.95,
        color=C_SLATE,
        bbox={"boxstyle": "round,pad=0.26", "facecolor": "#FFFFFF", "edgecolor": C_LIGHT_GRAY, "alpha": 0.95},
    )
    ax.set_xlim(1494, 1566)
    ax.set_xlabel("MJKDZ Turbidity Output (raw uncalibrated mV)")
    ax.set_ylabel("Probability Density (mV⁻¹)")
    ax.set_title("(a) MJKDZ Turbidity Pre-Seal vs. Post-Seal Shift (Same Unit, Seg 3)", loc="left", pad=6)
    ax.grid(True, alpha=0.7)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper left", fontsize=7.25, handlelength=1.4)

    # ------------------------------------------------------------------
    # (b) pH Step-to-Step Noise Histogram + Warmup Stabilization Inset
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    diffs = []
    for a, b in zip(rows, rows[1:]):
        if a["segment_id"] == b["segment_id"] and b["seq"] == a["seq"] + 1 and a["seq"] >= 16:
            diffs.append(b["ph_adc_mV"] - a["ph_adc_mV"])
    diffs_arr = np.asarray(diffs, dtype=np.float64)
    in_range = diffs_arr[(diffs_arr >= -20) & (diffs_arr <= 20)]
    n_outliers = int(np.sum((diffs_arr < -20) | (diffs_arr > 20)))

    bins_ph = np.arange(-20.5, 21.5, 1.0)
    ax.hist(in_range, bins=bins_ph, color=C_PURPLE, alpha=0.76, edgecolor="#FFFFFF", lw=0.45)
    ax.axvline(0.0, color=C_SLATE, ls="--", lw=1.0)
    ax.set_xlim(-21, 21)
    ax.set_ylim(0, 345)
    ax.set_xlabel("Step-to-Step ΔpH (raw uncalibrated mV, 5-min cadence)")
    ax.set_ylabel("Count (consecutive steady pairs)")
    ax.set_title("(b) pH Step Noise (Missing C104 on GPIO 39) & Boot Warmup", loc="left", pad=6)
    ax.grid(True, alpha=0.7)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.text(
        0.025,
        0.96,
        f"Steady seq ≥ 16 (n = {len(diffs_arr)}):\n"
        f"• SD(Δ) = {np.std(diffs_arr, ddof=1):.2f} mV\n"
        f"  (vs TDS 2.14 mV)\n"
        f"• Med |Δ| = 1.0 | p95 = 5.0 mV\n"
        f"• {n_outliers} impulses > ±20 mV\n"
        f"  (max |Δ| = 99 mV, #645)",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=7.35,
        color=C_SLATE,
        bbox={"boxstyle": "round,pad=0.28", "facecolor": "#FFFFFF", "edgecolor": C_LIGHT_GRAY, "alpha": 0.95},
    )

    ax_in = ax.inset_axes([0.62, 0.49, 0.36, 0.44])
    for s_id, col, mk, lbl in [
        (1, C_AMBER, "^", "Seg 1"),
        (2, C_BLUE, "o", "Seg 2"),
        (3, C_VERMILION, "s", "Seg 3"),
    ]:
        sub = [r for r in rows if r["segment_id"] == s_id and r["seq"] <= 15]
        ax_in.plot(
            [r["seq"] for r in sub],
            [r["ph_adc_mV"] for r in sub],
            color=col,
            marker=mk,
            ms=3.0,
            lw=1.2,
            label=lbl,
        )
    ax_in.axvspan(0.7, 3.3, color=C_MAINT_BG, alpha=0.8, zorder=0)
    ax_in.set_title("Boot Warmup (seq 1–15)", fontsize=7.5, fontweight="bold", pad=3)
    ax_in.set_xlabel("seq", fontsize=7.1, labelpad=1)
    ax_in.set_ylabel("pH (mV)", fontsize=7.1, labelpad=1)
    ax_in.tick_params(labelsize=6.7)
    ax_in.set_xlim(0.5, 15.5)
    ax_in.set_xticks([1, 4, 8, 12, 15])
    ax_in.set_ylim(1380, 1685)
    ax_in.grid(True, alpha=0.55)
    ax_in.legend(loc="lower right", fontsize=6.5, handlelength=1.2, borderpad=0.25, labelspacing=0.2)

    # ------------------------------------------------------------------
    # (c) Raw Seg 3 TDS with 5 Abrupt Step Discontinuities & 4 Undisturbed Sub-Windows
    #     (NO single forced OLS line across steps!)
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    s3_st = [r for r in rows if r["segment_id"] == 3 and r["seq"] >= 4]
    d_all = np.array([r["uptime_s"] / 86400.0 for r in s3_st])
    y_all = np.array([r["tds_mV"] for r in s3_st])
    seq_s3 = np.array([r["seq"] for r in s3_st])

    m_sub1 = (seq_s3 >= 4) & (seq_s3 <= 212)
    m_sub2 = (seq_s3 >= 213) & (seq_s3 <= 270)
    m_mnt = (seq_s3 >= 271) & (seq_s3 <= 296)
    m_sub3 = (seq_s3 >= 297) & (seq_s3 <= 387)
    m_sub4 = (seq_s3 >= 388) & (seq_s3 != 410)
    m_g410 = seq_s3 == 410

    ax.axvspan(d_all[m_mnt][0], d_all[m_mnt][-1], color=C_MAINT_BG, alpha=0.9, zorder=0)

    # Mark the 5 abrupt step locations vertically with thin dotted lines
    step_specs = [
        (213, "−15"),
        (271, "+19"),
        (283, "−23"),
        (289, "+18"),
        (388, "−17"),
    ]
    for st_seq, _ in step_specs:
        x_st = float(d_all[seq_s3 == st_seq][0])
        ax.axvline(x_st, color=C_VERMILION, ls=":", lw=0.85, alpha=0.7, zorder=1)

    ax.scatter(d_all[m_sub1], y_all[m_sub1], s=10, color=C_BLUE, alpha=0.78, label="Sub 1 (#4–212): +33.0 mV/day")
    ax.scatter(d_all[m_sub2], y_all[m_sub2], s=10, color=C_SKY, edgecolor=C_BLUE, lw=0.3, label="Sub 2 (#213–270): +7.6 mV/day")
    ax.scatter(d_all[m_mnt], y_all[m_mnt], s=13, color=C_AMBER, edgecolor="#92400E", lw=0.35, label="Maint handling (#271–296)")
    ax.scatter(d_all[m_sub3], y_all[m_sub3], s=10, color=C_PURPLE, alpha=0.82, label="Sub 3 (#297–387): +53.6 mV/day")
    ax.scatter(d_all[m_sub4], y_all[m_sub4], s=10, color=C_TEAL, alpha=0.78, label="Sub 4 (#388–670 ex #410): +14.1 mV/day")
    ax.scatter(d_all[m_g410], y_all[m_g410], s=32, marker="X", color=C_VERMILION, zorder=6, label="Multi-ch glitch #410 (251 mV)")

    # Local OLS fit ONLY inside each undisturbed sub-window (no global line across steps!)
    for mask_sub, col_sub in [
        (m_sub1, "#004C7A"),
        (m_sub2, "#0284C7"),
        (m_sub3, "#701A75"),
        (m_sub4, "#00664B"),
    ]:
        xs_loc = d_all[mask_sub]
        ys_loc = y_all[mask_sub]
        coef = np.polyfit(xs_loc, ys_loc, 1)
        ax.plot([xs_loc[0], xs_loc[-1]], np.polyval(coef, [xs_loc[0], xs_loc[-1]]), color=col_sub, lw=1.45, ls="--", zorder=4)

    # Compact step callouts without clutter
    x213 = float(d_all[seq_s3 == 213][0])
    x388 = float(d_all[seq_s3 == 388][0])
    x271 = float(d_all[seq_s3 == 271][0])
    ax.annotate(
        "−15 mV\n(#213)",
        xy=(x213, 209),
        xytext=(x213 - 0.30, 201),
        fontsize=7.0,
        color="#991B1B",
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": C_VERMILION, "lw": 0.8},
    )
    ax.annotate(
        "+19/−23/+18 mV\n(#271/#283/#289)",
        xy=(x271 + 0.04, 232),
        xytext=(x271 - 0.50, 236),
        fontsize=6.9,
        color="#92400E",
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": C_MAINT_EDGE, "lw": 0.8},
    )
    ax.annotate(
        "−17 mV\n(#388)",
        xy=(x388, 235),
        xytext=(x388 + 0.12, 224),
        fontsize=7.0,
        color="#991B1B",
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": C_VERMILION, "lw": 0.8},
    )

    ax.set_ylim(195, 267)
    ax.set_xlim(-0.04, 2.38)
    ax.set_xlabel("Seg 3 Elapsed Uptime (days)")
    ax.set_ylabel("TDS Output (raw uncalibrated mV)")
    ax.set_title("(c) Raw Seg 3 TDS: 5 Abrupt Steps & Undisturbed Sub-Windows", loc="left", pad=6)
    ax.grid(True, alpha=0.7)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.text(
        0.025,
        0.96,
        "Raw Seg 3 net: 205 → 248 mV (+43 mV)\n"
        "5 abrupt steps (1 unlogged top-up + handling)\n"
        "→ Single OLS line confounded; dashed lines\n"
        "  fit undisturbed sub-windows only",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=7.15,
        color=C_SLATE,
        bbox={"boxstyle": "round,pad=0.26", "facecolor": "#FFFFFF", "edgecolor": C_LIGHT_GRAY, "alpha": 0.95},
    )
    ax.legend(loc="lower right", fontsize=6.75, ncol=1, handlelength=1.3, borderpad=0.28, labelspacing=0.25)

    # ------------------------------------------------------------------
    # (d) Open-Lid Air − Water Offset (Open ABS Box + Room Fan)
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    t_cum = np.array([r["cum_active_h"] for r in rows])
    seg_arr = np.array([r["segment_id"] for r in rows])
    tdiff = np.array([r["t_diff_c"] for r in rows])
    seg1_end = float(t_cum[seg_arr == 1][-1])
    seg2_end = float(t_cum[seg_arr == 2][-1])
    maint_mask = np.array([r["qc_flag"] == "MAINT_TURB_UNPLUGGED" for r in rows])
    m_start = float(t_cum[maint_mask][0])
    m_end = float(t_cum[maint_mask][-1])

    roll = np.full_like(tdiff, np.nan)
    for s_id in (2, 3):
        idx = np.where(seg_arr == s_id)[0]
        vals = tdiff[idx]
        for k in range(len(idx)):
            lo = max(0, k - 5)
            hi = min(len(idx), k + 7)
            roll[idx[k]] = float(np.mean(vals[lo:hi]))

    ht_all = summary["open_lid_air_vs_water_offset"]["overall_all_884"]
    mu_h, sd_h = ht_all["mean"], ht_all["sd"]

    ax.axvspan(m_start, m_end, color=C_MAINT_BG, alpha=0.85, zorder=0)
    ax.axvline(seg1_end, color=C_MUTED, ls="--", lw=0.9, alpha=0.8)
    ax.axvline(seg2_end, color=C_MUTED, ls="--", lw=0.9, alpha=0.8)
    ax.axhspan(mu_h - sd_h, mu_h + sd_h, color="#FED7AA", alpha=0.38, label=f"Mean ± 1 SD (+{mu_h:.2f} ± {sd_h:.2f} °C)")
    ax.axhline(mu_h, color=C_VERMILION, ls="--", lw=1.25)

    ax.plot(t_cum, tdiff, color="#94A3B8", lw=0.85, alpha=0.75, label="5-min samples (n = 884)")
    ax.plot(t_cum, roll, color=C_VERMILION, lw=1.65, label="~1 h rolling mean")

    # Call out seq 280-281 peak (+4.00 C due to water dip to 26.75 C, NOT box overheat)
    pk_row = [r for r in rows if r["segment_id"] == 3 and r["seq"] == 281][0]
    ax.scatter([pk_row["cum_active_h"]], [pk_row["t_diff_c"]], color=C_SLATE, s=26, zorder=6)
    ax.annotate(
        "Peak +4.00 °C (seq 280–281):\nT_water dipped to 26.75 °C\n(handling/cooling, not box overheat)",
        xy=(pk_row["cum_active_h"], pk_row["t_diff_c"]),
        xytext=(5.0, 3.72),
        fontsize=7.0,
        color=C_SLATE,
        ha="left",
        va="center",
        bbox={"boxstyle": "round,pad=0.24", "facecolor": "#FFFBEB", "edgecolor": C_MAINT_EDGE, "lw": 0.75},
        arrowprops={"arrowstyle": "->", "color": C_SLATE, "lw": 0.9},
        zorder=7,
    )

    ax.set_xlim(0, 73.2)
    ax.set_xticks(np.arange(0, 73, 12))
    ax.set_ylim(0.25, 4.55)
    ax.set_xlabel("Cumulative Active Runtime (hours)")
    ax.set_ylabel("T_air − T_water (°C)")
    ax.set_title("(d) Open-Lid Air − Water Offset (Open ABS Box + Room Fan)", loc="left", pad=6)
    ax.grid(True, alpha=0.7)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.text(
        0.975,
        0.96,
        f"Mean: +{mu_h:.2f} ± {sd_h:.2f} °C | Med: +{ht_all['median']:.2f} °C\n"
        f"Range: +{ht_all['min']:.2f} to +{ht_all['max']:.2f} °C\n"
        f"Open lid + A/C ~30 °C + room fan\n"
        f"(local board warmth + water evap. cooling)",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=7.15,
        color=C_SLATE,
        bbox={"boxstyle": "round,pad=0.26", "facecolor": "#FFFFFF", "edgecolor": C_LIGHT_GRAY, "alpha": 0.95},
    )
    ax.legend(loc="lower left", fontsize=7.35, ncol=1, handlelength=1.6)

    out_path = FIGURES_DIR / "fig3_sensor_stability_and_seal_ab.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)
    return out_path


def plot_fig4_jitter_scorecard(rows: List[Dict[str, Any]], summary: Dict[str, Any]) -> Path:
    jit = summary["sampling_interval_jitter"]["steady_state_seq_ge_4"]
    n_300 = jit["exact_300s_count"]
    n_301 = jit["exact_301s_count"]
    n_tot = jit["n"]

    fig = plt.figure(figsize=(13.8, 6.8))
    gs = fig.add_gridspec(1, 2, width_ratios=[0.86, 1.50], wspace=0.14)
    fig.subplots_adjust(top=0.845)
    ax_left = fig.add_subplot(gs[0, 0])
    ax_right = fig.add_subplot(gs[0, 1])

    fig.suptitle(
        "Phase 1 72.93 h Bench Burn-In: Sampling Cadence & Run Summary",
        fontsize=12.6,
        fontweight="bold",
        color=C_SLATE,
        y=0.975,
    )
    fig.text(
        0.5,
        0.922,
        "Raw CSV intact (52,988 B, 884 rows, 0 NA) | Official grader run with --ph-in-water | Indoor tap-water bench test",
        ha="center",
        va="top",
        fontsize=8.6,
        color=C_MUTED,
    )

    # ------------------------------------------------------------------
    # Panel (a): Sampling Interval dt_s Distribution
    # ------------------------------------------------------------------
    xs = np.array([298, 299, 300, 301, 302])
    counts = np.array([0, 0, n_300, n_301, 0])
    colors = [C_LIGHT_GRAY, C_LIGHT_GRAY, C_BLUE, C_TEAL, C_LIGHT_GRAY]

    ax_left.bar(xs, counts, width=0.56, color=colors, edgecolor=C_SLATE, linewidth=0.75, zorder=3)
    for x_v, c_v in zip(xs, counts):
        if c_v > 0:
            pct = 100.0 * c_v / n_tot
            ax_left.text(
                x_v,
                c_v + 18,
                f"{c_v}\n({pct:.2f}%)",
                ha="center",
                va="bottom",
                fontsize=8.4,
                fontweight="bold",
                color=C_SLATE,
            )
        else:
            ax_left.text(x_v, 10, "0", ha="center", va="bottom", fontsize=7.8, color=C_MUTED)

    ax_left.axvline(300.0, color=C_SLATE, ls=":", lw=1.0, alpha=0.55, zorder=1)
    ax_left.set_xlim(297.5, 303.4)
    ax_left.set_xticks(xs)
    ax_left.set_ylim(0, 1260)
    ax_left.set_xlabel("Steady-State Sampling Interval dt_s (seconds, seq ≥ 4)")
    ax_left.set_ylabel("Interval Count (total n = 875)")
    ax_left.set_title("(a) Cadence Timing Stability Around 300 s Target", loc="left", pad=8)
    ax_left.grid(True, axis="y", alpha=0.7)
    ax_left.spines["top"].set_visible(False)
    ax_left.spines["right"].set_visible(False)

    ax_left.text(
        0.97,
        0.96,
        f"Steady cadence (seq ≥ 4, n = {n_tot}):\n"
        f"• Mean = {jit['mean']:.3f} s | SD = {jit['sd']:.3f} s\n"
        f"• Range = {int(jit['min'])}–{int(jit['max'])} s (max gap {jit['max_gap_s']} s)\n"
        f"• Gaps > 320 s: {jit['gaps_gt_320s']} | NA rows: 0\n"
        f"• Boot burst (seq 2–3): 6 × 5 s",
        transform=ax_left.transAxes,
        ha="right",
        va="top",
        fontsize=7.45,
        color=C_SLATE,
        bbox={"boxstyle": "round,pad=0.32", "facecolor": "#F8FAFC", "edgecolor": "#CBD5E1", "alpha": 0.96},
    )

    # ------------------------------------------------------------------
    # Panel (b): Plain Technical Summary Table (white background, thin slate borders)
    # ------------------------------------------------------------------
    ax_right.axis("off")
    ax_right.set_xlim(0.0, 1.0)
    ax_right.set_ylim(0.0, 1.0)
    ax_right.set_title("(b) Bench Summary (72.93 h)", loc="left", pad=8)

    turb_clean = summary["channel_stats"]["overall_all_884"]["turb_clean_mV"]
    rls_s23 = summary["rls_5x5_tropical_indoor_barometer"]["continuous_seg2_plus_seg3"]["post_warmup_24h"]
    ht = summary["open_lid_air_vs_water_offset"]["overall_all_884"]

    table_rows = [
        ("Active runtime", "72.93 h total (884 rows: Seg 1 0.34 h, Seg 2 17.00 h, Seg 3 55.59 h)"),
        ("LoRa TX logging", "884 / 884 logged (SX1278 <= +14 dBm), 0 NA, 0 malformed rows"),
        ("Long-run resets", "0 unexpected resets in 17.0 h & 55.6 h runs (2 planned SD-readout swaps)"),
        ("Sampling cadence", "300.01 +/- 0.10 s (867 x 300 s, 8 x 301 s; 0 gaps > 320 s)"),
        ("Clean turbidity (MJKDZ)", f"{turb_clean['mean']:,.1f} +/- {turb_clean['sd']:.1f} mV (n = 858; peak 1,752 < 2,500 mV; 26 seal rows excl.)"),
        ("Barometer RLS 5x5", f"RMSE {rls_s23['resid_rmse_hpa']:.3f} hPa, S2 supp. {rls_s23['s2_ols_suppression_pct']:.1f}% (48.7 h calm check, 0 storms; 2 V2.2 alerts)"),
        ("Official grader", "11 PASS, 4 WARN, 1 FAIL (--ph-in-water; only FAIL = 26 planned seal rows)"),
        ("Open-lid air - water", f"+{ht['mean']:.2f} +/- {ht['sd']:.2f} C (open lid + board warmth + fan; +4.00 C = 26.75 C water dip)"),
    ]

    x_split = 0.295
    y_top = 0.96
    hdr_h = 0.070
    row_h = 0.083
    n_rows = len(table_rows)
    y_table_bot = y_top - hdr_h - n_rows * row_h

    # Outer frame
    ax_right.add_patch(
        plt.Rectangle((0.0, y_table_bot), 1.0, y_top - y_table_bot, facecolor="#FFFFFF", edgecolor="#475569", lw=1.0, zorder=1)
    )
    # Header row
    ax_right.add_patch(
        plt.Rectangle((0.0, y_top - hdr_h), 1.0, hdr_h, facecolor="#F1F5F9", edgecolor="#475569", lw=0.9, zorder=2)
    )
    ax_right.text(0.018, y_top - hdr_h * 0.5, "Metric", ha="left", va="center", fontsize=8.2, fontweight="bold", color=C_SLATE, zorder=3)
    ax_right.text(x_split + 0.018, y_top - hdr_h * 0.5, "Observed Value", ha="left", va="center", fontsize=8.2, fontweight="bold", color=C_SLATE, zorder=3)

    for idx, (metric, val) in enumerate(table_rows):
        y_row_top = y_top - hdr_h - idx * row_h
        y_row_bot = y_row_top - row_h
        if idx % 2 == 1:
            ax_right.add_patch(
                plt.Rectangle((0.0, y_row_bot), 1.0, row_h, facecolor="#F8FAFC", edgecolor="none", zorder=1)
            )
        ax_right.plot([0.0, 1.0], [y_row_bot, y_row_bot], color="#CBD5E1", lw=0.75, zorder=2)
        ax_right.text(0.018, y_row_bot + row_h * 0.5, metric, ha="left", va="center", fontsize=7.6, fontweight="bold", color=C_SLATE, zorder=3)
        ax_right.text(x_split + 0.018, y_row_bot + row_h * 0.5, val, ha="left", va="center", fontsize=7.4, color="#334155", zorder=3)

    ax_right.plot([x_split, x_split], [y_table_bot, y_top], color="#94A3B8", lw=0.85, zorder=4)
    ax_right.add_patch(
        plt.Rectangle((0.0, y_table_bot), 1.0, y_top - y_table_bot, facecolor="none", edgecolor="#475569", lw=1.0, zorder=5)
    )

    # Plain engineer notes footer
    notes_y_top = y_table_bot - 0.035
    ax_right.add_patch(
        plt.Rectangle((0.0, 0.015), 1.0, notes_y_top - 0.015, facecolor="#FFFFFF", edgecolor="#94A3B8", lw=0.85, zorder=1)
    )
    ax_right.text(
        0.018,
        notes_y_top - 0.022,
        "Notes:",
        ha="left",
        va="top",
        fontsize=7.6,
        fontweight="bold",
        color=C_SLATE,
        zorder=2,
    )
    ax_right.text(
        0.018,
        0.028,
        "- Analog channels (TDS, turbidity, pH) are raw uncalibrated mV; no pH buffer or Formazin calibration yet.\n"
        "- Node has no RTC (timing via uptime_s), ran on 5 V USB with an open ABS lid, and empty 18650 holder = 0.28 V.\n"
        "- pH probe sat in a separate halved bottle (no Phase 1 isolation relay); GPIO 39 has no C104 cap.",
        ha="left",
        va="bottom",
        fontsize=7.0,
        color="#334155",
        linespacing=1.38,
        zorder=2,
    )

    out_path = FIGURES_DIR / "fig4_timing_jitter_and_scorecard.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)
    return out_path


def main() -> None:
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    configure_style()
    rows, summary = load_data()

    p1 = plot_fig1_overview(rows, summary)
    p2 = plot_fig2_barometer_rls(rows, summary)
    p3 = plot_fig3_diagnostics(rows, summary)
    p4 = plot_fig4_jitter_scorecard(rows, summary)

    for p in (p1, p2, p3, p4):
        print(f"Generated: {p} ({p.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
