#!/usr/bin/env python3
"""
Phase 1 72.93-Hour Tap-Water Burn-In Dataset Analysis & Verbatim Paper #1 RLS 5x5 Test.

Raw input (READ-ONLY):
  ../phase1_node1_tapwater_72h_20261221_20261224.csv

Outputs:
  ../processed/tapwater_72h_annotated.csv
  ../processed/tapwater_72h_summary.json

Algorithmic parity:
  Causal 5x5 float32 Huber-clipped RLS (140 B RAM) and EWMA + Schmitt + Dwell storm trigger
  parameters match Paper #1 (`research/Paper1_Colab_Sim_2026_12_18.ipynb` &
  `research/rls_real_weather_2026_12_22/scripts/run_rls_real_weather.py`) verbatim:
    DT_MIN = 5, P_REF_HPA = 1010.0, LAM = 0.990, P0 = 25.0 * I5,
    WARMUP_HOURS = 24.0, HUBER_CAP = 0.50 (strictly for t_hours >= 24.0),
    P = 0.5 * (P + P.T),
    ALPHA_EWMA = 0.42, TH_HIGH = 0.55, TH_LOW = 0.30, DWELL_ON = 2, DWELL_OFF = 2.
"""

from __future__ import annotations

import csv
from datetime import datetime, timedelta, timezone
import hashlib
import json
import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy import stats


BASE_DIR = Path(__file__).resolve().parent.parent
RAW_CSV = BASE_DIR / "phase1_node1_tapwater_72h_20261221_20261224.csv"
PROCESSED_DIR = BASE_DIR / "processed"
REPORTS_DIR = BASE_DIR / "reports"
ANNOTATED_CSV = PROCESSED_DIR / "tapwater_72h_annotated.csv"
SUMMARY_JSON = PROCESSED_DIR / "tapwater_72h_summary.json"

TZ_UTC7 = timezone(timedelta(hours=7))

# Approximate local boot times (UTC+07:00) consistent with README.md:
# - Seg 3 ends ~2026-12-24 21:21:00+07:00 (uptime_s=200,117 -> boot 2026-12-22 13:45:43+07:00)
# - Seg 2 ends ~2026-12-22 13:37:00+07:00 (uptime_s=61,215  -> boot 2026-12-21 20:36:45+07:00)
# - Seg 1 (uptime_s=1,212 = 20m12s) placed immediately prior with ~2.5 min swap before Seg 2
SEG_BOOT_UTC7 = {
    1: datetime(2026, 12, 21, 20, 14, 0, tzinfo=TZ_UTC7),
    2: datetime(2026, 12, 21, 20, 36, 45, tzinfo=TZ_UTC7),
    3: datetime(2026, 12, 22, 13, 45, 43, tzinfo=TZ_UTC7),
}

# Known maintenance event: MJKDZ turbidity probe unplugged to pot ZHANLIDA (JC-804B) black
# electronic adhesive into the rear blue plastic housing cavity around the 3-pin wire connector
# behind the green PCB (leaving the black optical U-slot open for water flow).
MAINT_SEG = 3
MAINT_SEQ_START = 271
MAINT_SEQ_END = 296

# Verbatim Paper #1 RLS 5x5 + EWMA/Schmitt/Dwell constants
P_REF_HPA = np.float32(1010.0)
OMEGA_S1 = np.float32(2.0 * np.pi / 24.0)
OMEGA_S2 = np.float32(2.0 * np.pi / 12.0)
LAM_F32 = np.float32(0.990)
P0_DIAG_F32 = np.float32(25.0)
WARMUP_HOURS = 24.0
HUBER_CAP_F32 = np.float32(0.50)

ALPHA_EWMA_F32 = np.float32(0.42)
TH_HIGH_F32 = np.float32(0.55)
TH_LOW_F32 = np.float32(0.30)
DWELL_ON = 2
DWELL_OFF = 2


def sha256_file(path: Path) -> Tuple[int, str]:
    raw = path.read_bytes()
    return len(raw), hashlib.sha256(raw).hexdigest()


def summary_stats(vals: Sequence[float], total_count: Optional[int] = None) -> Dict[str, Any]:
    arr = np.asarray(vals, dtype=np.float64)
    finite = arr[np.isfinite(arr)]
    n = int(finite.size)
    na_cnt = int((total_count - n) if total_count is not None else (arr.size - n))
    if n == 0:
        return {
            "n": 0,
            "na_count": na_cnt,
            "min": None,
            "max": None,
            "mean": None,
            "sd": None,
            "median": None,
            "iqr": None,
            "p05": None,
            "p25": None,
            "p75": None,
            "p95": None,
        }
    p05, p25, med, p75, p95 = np.percentile(finite, [5, 25, 50, 75, 95])
    sd = float(np.std(finite, ddof=1)) if n > 1 else 0.0
    return {
        "n": n,
        "na_count": na_cnt,
        "min": round(float(np.min(finite)), 4),
        "max": round(float(np.max(finite)), 4),
        "mean": round(float(np.mean(finite)), 4),
        "sd": round(sd, 4),
        "median": round(float(med), 4),
        "iqr": round(float(p75 - p25), 4),
        "p05": round(float(p05), 4),
        "p25": round(float(p25), 4),
        "p75": round(float(p75), 4),
        "p95": round(float(p95), 4),
    }


def ols_linear_fit(x: np.ndarray, y: np.ndarray) -> Dict[str, Any]:
    if len(x) < 3:
        return {"n": int(len(x)), "slope": None, "intercept": None, "r": None, "r2": None, "p_value": None}
    lr = stats.linregress(x, y)
    return {
        "n": int(len(x)),
        "slope": round(float(lr.slope), 6),
        "intercept": round(float(lr.intercept), 6),
        "r": round(float(lr.rvalue), 6),
        "r2": round(float(lr.rvalue ** 2), 6),
        "p_value": float(lr.pvalue),
        "stderr": round(float(lr.stderr), 6),
    }


def step_diff_stats(rows: List[Dict[str, Any]], key: str) -> Dict[str, Any]:
    """Compute step-to-step differences strictly between consecutive seq samples in the same segment."""
    diffs: List[float] = []
    for prev, cur in zip(rows, rows[1:]):
        if cur["segment_id"] == prev["segment_id"] and cur["seq"] == prev["seq"] + 1:
            v1 = prev.get(key)
            v2 = cur.get(key)
            if v1 is not None and v2 is not None and np.isfinite(v1) and np.isfinite(v2):
                diffs.append(float(v2) - float(v1))
    arr = np.asarray(diffs, dtype=np.float64)
    if arr.size == 0:
        return {"n_pairs": 0, "sd_diff": None, "mean_abs_diff": None, "median_abs_diff": None, "max_abs_diff": None}
    return {
        "n_pairs": int(arr.size),
        "mean_diff": round(float(np.mean(arr)), 4),
        "sd_diff": round(float(np.std(arr, ddof=1)) if arr.size > 1 else 0.0, 4),
        "rms_diff": round(float(np.sqrt(np.mean(arr ** 2))), 4),
        "mean_abs_diff": round(float(np.mean(np.abs(arr))), 4),
        "median_abs_diff": round(float(np.median(np.abs(arr))), 4),
        "p95_abs_diff": round(float(np.percentile(np.abs(arr), 95)), 4),
        "max_abs_diff": round(float(np.max(np.abs(arr))), 4),
    }


def uncal_dfrobot_tds_ppm(tds_mv: float, t_water_c: float) -> float:
    """Uncalibrated DFRobot Gravity / SMT3251 reference polynomial (25 C compensated, factor 0.5)."""
    v = tds_mv / 1000.0
    comp_coeff = 1.0 + 0.02 * (t_water_c - 25.0)
    v_comp = v / comp_coeff
    tds_ppm = (133.42 * (v_comp ** 3) - 255.86 * (v_comp ** 2) + 857.39 * v_comp) * 0.5
    return max(0.0, float(tds_ppm))


def ols_harmonic_amplitudes(t_hours: np.ndarray, y: np.ndarray) -> Dict[str, Optional[float]]:
    """Diagnostic least-squares fit of DC + S1 (24h) + S2 (12h) harmonics on a series."""
    valid = np.isfinite(t_hours) & np.isfinite(y)
    t = t_hours[valid]
    yv = y[valid]
    if t.size < 10:
        return {"s1_amp_hpa": None, "s2_amp_hpa": None}
    w1 = 2.0 * np.pi / 24.0
    w2 = 2.0 * np.pi / 12.0
    X = np.column_stack([np.ones_like(t), np.cos(w1 * t), np.sin(w1 * t), np.cos(w2 * t), np.sin(w2 * t)])
    coef, *_ = np.linalg.lstsq(X, yv, rcond=None)
    s1 = float(np.hypot(coef[1], coef[2]))
    s2 = float(np.hypot(coef[3], coef[4]))
    return {"dc_hpa": round(float(coef[0]), 4), "s1_amp_hpa": round(s1, 4), "s2_amp_hpa": round(s2, 4)}


def run_causal_rls_5x5(
    t_hours: np.ndarray,
    p_meas_hpa: np.ndarray,
    update_mask: Optional[np.ndarray] = None,
    warmup_hours: float = WARMUP_HOURS,
) -> Dict[str, Any]:
    """
    Exact verbatim Paper #1 5x5 float32 Huber-clipped RLS (140 B RAM) + float64 twin
    + causal EWMA + Schmitt + Dwell storm trigger.

    `update_mask`: boolean array indicating which steps update RLS state (e.g. steady 5-min
    samples `seq >= 4`, preventing 5-s startup bursts from triple-weighting t=0).
    Prediction (`p_pred`, `resid`) is still evaluated causally at every row.
    """
    n = len(t_hours)
    if update_mask is None:
        update_mask = np.ones(n, dtype=bool)

    theta = np.zeros(5, dtype=np.float32)
    P_cov = np.eye(5, dtype=np.float32) * P0_DIAG_F32
    phi = np.zeros(5, dtype=np.float32)
    inv_lam = np.float32(1.0) / LAM_F32

    theta64 = np.zeros(5, dtype=np.float64)
    P64 = np.eye(5, dtype=np.float64) * 25.0
    lam64 = 0.990
    inv_lam64 = 1.0 / lam64
    w1_64 = 2.0 * np.pi / 24.0
    w2_64 = 2.0 * np.pi / 12.0

    p_pred_f32 = np.full(n, np.nan, dtype=np.float32)
    resid_f32 = np.full(n, np.nan, dtype=np.float32)
    resid_f64 = np.full(n, np.nan, dtype=np.float64)
    theta_hist = np.full((n, 5), np.nan, dtype=np.float32)

    min_eig = float("inf")
    max_asym = 0.0
    max_cond = 0.0
    nan_or_inf_events = 0

    for t in range(n):
        th = np.float32(t_hours[t])
        phi[0] = np.float32(1.0)
        phi[1] = np.cos(np.float32(OMEGA_S1 * th))
        phi[2] = np.sin(np.float32(OMEGA_S1 * th))
        phi[3] = np.cos(np.float32(OMEGA_S2 * th))
        phi[4] = np.sin(np.float32(OMEGA_S2 * th))

        y_hat = np.float32(np.dot(phi, theta))
        p_pred_f32[t] = np.float32(P_REF_HPA + y_hat)

        p_raw = p_meas_hpa[t]
        if not np.isfinite(p_raw):
            theta_hist[t] = theta
            continue

        y_t = np.float32(np.float32(p_raw) - P_REF_HPA)
        err = np.float32(y_t - y_hat)
        resid_f32[t] = err

        th64 = float(t_hours[t])
        phi64 = np.array(
            [1.0, np.cos(w1_64 * th64), np.sin(w1_64 * th64), np.cos(w2_64 * th64), np.sin(w2_64 * th64)],
            dtype=np.float64,
        )
        y_t64 = float(p_raw) - 1010.0
        err64 = y_t64 - float(np.dot(phi64, theta64))
        resid_f64[t] = err64

        if bool(update_mask[t]):
            if t_hours[t] < warmup_hours:
                err_upd = err
                err_u64 = err64
            else:
                err_upd = np.float32(np.clip(err, -HUBER_CAP_F32, HUBER_CAP_F32))
                err_u64 = float(np.clip(err64, -0.50, 0.50))

            P_phi = (P_cov @ phi).astype(np.float32)
            denom = np.float32(LAM_F32 + np.dot(phi, P_phi))
            k_gain = (P_phi / denom).astype(np.float32)
            theta = (theta + k_gain * err_upd).astype(np.float32)
            P_cov = ((P_cov - np.outer(k_gain, P_phi)) * inv_lam).astype(np.float32)
            P_cov = (np.float32(0.5) * (P_cov + P_cov.T)).astype(np.float32)

            if not (np.isfinite(err) and np.isfinite(theta).all() and np.isfinite(P_cov).all()):
                nan_or_inf_events += 1

            asym = float(np.max(np.abs(P_cov - P_cov.T)))
            if asym > max_asym:
                max_asym = asym
            eigs = np.linalg.eigvalsh(P_cov.astype(np.float64))
            if float(eigs[0]) < min_eig:
                min_eig = float(eigs[0])
            cond = float(eigs[-1] / max(eigs[0], 1e-30))
            if cond > max_cond:
                max_cond = cond

            P64_phi = P64 @ phi64
            k64 = P64_phi / (lam64 + float(np.dot(phi64, P64_phi)))
            theta64 = theta64 + k64 * err_u64
            P64 = (P64 - np.outer(k64, P64_phi)) * inv_lam64
            P64 = 0.5 * (P64 + P64.T)

        theta_hist[t] = theta

    # Causal EWMA + Schmitt + Dwell state machine (Paper #1 Cell 4 verbatim)
    ewma_f32 = np.zeros(n, dtype=np.float32)
    trig = np.zeros(n, dtype=bool)
    ewma_val = np.float32(0.0)
    state, on_cnt, off_cnt = 0, 0, 0
    one_minus_a = np.float32(1.0) - ALPHA_EWMA_F32

    # In-sample calm-only +4 B Dual-EWMA High-Pass observation (NOT validated on real storms;
    # storm recall unverified; NOT Paper #1's frozen V2.2 default)
    alpha_slow = np.float32(0.04)
    one_m_s = np.float32(1.0) - alpha_slow
    ew_f, ew_s = np.float32(0.0), np.float32(0.0)
    hp_f32 = np.zeros(n, dtype=np.float32)
    trig_hp = np.zeros(n, dtype=bool)
    st_hp, on_hp, off_hp = 0, 0, 0

    for t in range(n):
        r = resid_f32[t]
        if (not bool(update_mask[t])) or (not np.isfinite(r)):
            if not np.isfinite(r):
                state, on_cnt, off_cnt = 0, 0, 0
                st_hp, on_hp, off_hp = 0, 0, 0
            ewma_f32[t] = ewma_val
            trig[t] = (state == 1)
            hp_f32[t] = np.float32(ew_f - ew_s)
            trig_hp[t] = (st_hp == 1)
            continue

        ew_f = np.float32(ALPHA_EWMA_F32 * r + one_minus_a * ew_f)
        ew_s = np.float32(alpha_slow * r + one_m_s * ew_s)
        d_hp = np.float32(ew_f - ew_s)
        hp_f32[t] = d_hp

        if t_hours[t] < warmup_hours:
            state, on_cnt, off_cnt = 0, 0, 0
            st_hp, on_hp, off_hp = 0, 0, 0
            ewma_f32[t] = ewma_val
            trig[t] = False
            trig_hp[t] = False
            continue

        ewma_val = np.float32(ALPHA_EWMA_F32 * r + one_minus_a * ewma_val)
        ewma_f32[t] = ewma_val
        if state == 0:
            on_cnt = on_cnt + 1 if ewma_val >= TH_HIGH_F32 else 0
            if on_cnt >= DWELL_ON:
                state, on_cnt, off_cnt = 1, 0, 0
        else:
            off_cnt = off_cnt + 1 if ewma_val <= TH_LOW_F32 else 0
            if off_cnt >= DWELL_OFF:
                state, on_cnt, off_cnt = 0, 0, 0
        trig[t] = (state == 1)

        if st_hp == 0:
            on_hp = on_hp + 1 if d_hp >= TH_HIGH_F32 else 0
            if on_hp >= DWELL_ON:
                st_hp, on_hp, off_hp = 1, 0, 0
        else:
            off_hp = off_hp + 1 if d_hp <= TH_LOW_F32 else 0
            if off_hp >= DWELL_OFF:
                st_hp, on_hp, off_hp = 0, 0, 0
        trig_hp[t] = (st_hp == 1)

    ram_bytes = int(theta.nbytes + P_cov.nbytes + phi.nbytes)
    assert ram_bytes == 140

    eval_mask = update_mask & (t_hours >= warmup_hours) & np.isfinite(resid_f32)
    all_upd_valid = update_mask & np.isfinite(resid_f32) & np.isfinite(resid_f64)
    f32_f64_max = float(np.max(np.abs(resid_f32[all_upd_valid].astype(np.float64) - resid_f64[all_upd_valid]))) if np.any(all_upd_valid) else 0.0
    f32_f64_rms = float(np.sqrt(np.mean((resid_f32[all_upd_valid].astype(np.float64) - resid_f64[all_upd_valid]) ** 2))) if np.any(all_upd_valid) else 0.0

    def summarize_window(mask: np.ndarray) -> Dict[str, Any]:
        if not np.any(mask):
            return {"n_eval": 0}
        r = resid_f32[mask].astype(np.float64)
        p = p_meas_hpa[mask].astype(np.float64)
        ew = ewma_f32[mask].astype(np.float64)
        tr = trig[mask]
        th = theta_hist[mask].astype(np.float64)
        s1_series = np.hypot(th[:, 1], th[:, 2])
        s2_series = np.hypot(th[:, 3], th[:, 4])
        raw_sd = float(np.std(p, ddof=1)) if p.size > 1 else 0.0
        res_sd = float(np.std(r, ddof=1)) if r.size > 1 else 0.0
        raw_harm = ols_harmonic_amplitudes(t_hours[mask], p)
        res_harm = ols_harmonic_amplitudes(t_hours[mask], r)
        # Count rising edges inside mask
        ep_starts = int(np.sum(tr & ~np.concatenate(([False], tr[:-1]))))
        tr_hp = trig_hp[mask]
        hp_vals = hp_f32[mask].astype(np.float64)
        hp_ep_starts = int(np.sum(tr_hp & ~np.concatenate(([False], tr_hp[:-1]))))
        return {
            "n_eval": int(r.size),
            "duration_h": round(float(t_hours[mask][-1] - t_hours[mask][0]), 3),
            "raw_p_sd_hpa": round(raw_sd, 4),
            "resid_rmse_hpa": round(float(np.sqrt(np.mean(r ** 2))), 4),
            "resid_mae_hpa": round(float(np.mean(np.abs(r))), 4),
            "resid_sd_hpa": round(res_sd, 4),
            "sd_reduction_pct": round(100.0 * (1.0 - res_sd / raw_sd), 2) if raw_sd > 1e-12 else None,
            "resid_min_hpa": round(float(np.min(r)), 4),
            "resid_max_hpa": round(float(np.max(r)), 4),
            "resid_max_abs_hpa": round(float(np.max(np.abs(r))), 4),
            "ewma_min_hpa": round(float(np.min(ew)), 4),
            "ewma_max_hpa": round(float(np.max(ew)), 4),
            "raw_resid_ge_0p55_steps": int(np.sum(r >= 0.55)),
            "ewma_ge_0p55_steps": int(np.sum(ew >= 0.55)),
            "storm_trigger_active_steps": int(np.sum(tr)),
            "storm_trigger_false_alarm_episodes": ep_starts,
            "storm_trigger_duty_pct": round(100.0 * float(np.mean(tr)), 3),
            "in_sample_calm_only_dual_ewma_hp_max_hpa": round(float(np.max(hp_vals)), 4),
            "in_sample_calm_only_dual_ewma_hp_false_alarm_episodes": hp_ep_starts,
            "in_sample_calm_only_dual_ewma_hp_active_steps": int(np.sum(tr_hp)),
            "dual_ewma_hp_disclaimer": "In-sample calm-only observation (0 real storms; NOT validated on real storms; storm recall unverified).",
            "rls_s1_amp_end_hpa": round(float(s1_series[-1]), 4),
            "rls_s1_amp_mean_hpa": round(float(np.mean(s1_series)), 4),
            "rls_s2_amp_end_hpa": round(float(s2_series[-1]), 4),
            "rls_s2_amp_mean_hpa": round(float(np.mean(s2_series)), 4),
            "ols_raw_harmonics": raw_harm,
            "ols_resid_harmonics": res_harm,
            "s2_ols_suppression_pct": (
                round(100.0 * (1.0 - res_harm["s2_amp_hpa"] / raw_harm["s2_amp_hpa"]), 2)
                if raw_harm["s2_amp_hpa"] and raw_harm["s2_amp_hpa"] > 1e-9
                else None
            ),
            "s1_ols_suppression_pct": (
                round(100.0 * (1.0 - res_harm["s1_amp_hpa"] / raw_harm["s1_amp_hpa"]), 2)
                if raw_harm["s1_amp_hpa"] and raw_harm["s1_amp_hpa"] > 1e-9
                else None
            ),
        }

    return {
        "p_pred_f32": p_pred_f32,
        "resid_f32": resid_f32,
        "ewma_f32": ewma_f32,
        "trig": trig,
        "theta_hist": theta_hist,
        "integrity": {
            "ram_bytes": ram_bytes,
            "nan_or_inf_events": nan_or_inf_events,
            "max_cov_asymmetry": max_asym,
            "min_cov_eigenvalue": round(min_eig, 6) if math.isfinite(min_eig) else None,
            "max_cov_condition_number": round(max_cond, 3),
            "f32_vs_f64_max_abs_hpa": round(f32_f64_max, 6),
            "f32_vs_f64_rms_hpa": round(f32_f64_rms, 6),
        },
        "post_warmup_24h": summarize_window(eval_mask),
        "post_12h_diagnostic": summarize_window(update_mask & (t_hours >= 12.0) & np.isfinite(resid_f32)),
        "post_6h_diagnostic": summarize_window(update_mask & (t_hours >= 6.0) & np.isfinite(resid_f32)),
    }


def channel_stats_block(rows: List[Dict[str, Any]]) -> Dict[str, Any]:
    n_tot = len(rows)
    out: Dict[str, Any] = {}
    channels = [
        "t_water_c",
        "t_air_c",
        "rh_pct",
        "p_hpa",
        "tds_mV",
        "turb_adc_mV",
        "ph_adc_mV",
        "bat_adc_mV",
        "bat_V",
        "t_air_minus_t_water_c",
        "tds_est_ppm_uncal_25c",
    ]
    for ch in channels:
        vals = [r[ch] for r in rows if r[ch] is not None]
        out[ch] = summary_stats(vals, total_count=n_tot)

    # Clean turbidity (excluding MAINT_TURB_UNPLUGGED)
    turb_clean = [r["turb_clean_mV"] for r in rows if r["turb_clean_mV"] is not None]
    out["turb_clean_mV"] = summary_stats(turb_clean, total_count=n_tot)

    lora_vals = [r["lora_ok"] for r in rows]
    out["lora_ok"] = {
        "n": n_tot,
        "ok_count": int(sum(1 for v in lora_vals if v == 1)),
        "ok_pct": round(100.0 * sum(1 for v in lora_vals if v == 1) / n_tot, 3) if n_tot else 0.0,
    }
    return out


def main() -> None:
    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)

    file_size, file_sha256 = sha256_file(RAW_CSV)

    # Load raw CSV verbatim
    raw_rows: List[Dict[str, str]] = []
    with RAW_CSV.open("r", encoding="utf-8-sig", newline="") as fp:
        reader = csv.DictReader(fp)
        orig_fieldnames = list(reader.fieldnames or [])
        for r in reader:
            raw_rows.append(r)

    # Parse into structured records and segment by boot reset
    records: List[Dict[str, Any]] = []
    seg_id = 1
    prev_seq: Optional[int] = None
    prev_up: Optional[int] = None
    cum_base_s = 0

    for idx, raw in enumerate(raw_rows, start=1):
        seq = int(raw["seq"])
        up = int(raw["uptime_s"])
        if prev_seq is not None and (seq < prev_seq or up < prev_up):
            cum_base_s += prev_up  # previous segment's end uptime_s
            seg_id += 1
            dt_s: Optional[int] = None
        elif prev_up is not None:
            dt_s = up - prev_up
        else:
            dt_s = None

        t_w = float(raw["t_water_c"])
        t_a = float(raw["t_air_c"])
        rh = float(raw["rh_pct"])
        p_hpa = float(raw["p_hpa"])
        tds_mv = int(raw["tds_mV"])
        turb_mv = int(raw["turb_adc_mV"])
        ph_mv = int(raw["ph_adc_mV"])
        bat_adc_mv = int(raw["bat_adc_mV"])
        bat_v = float(raw["bat_V"])
        lora_ok = int(raw["lora_ok"])

        cum_active_h = (cum_base_s + up) / 3600.0
        approx_dt = SEG_BOOT_UTC7[seg_id] + timedelta(seconds=up)

        if seq <= 3:
            qc_flag = "BOOT_WARMUP"
        elif seg_id == MAINT_SEG and MAINT_SEQ_START <= seq <= MAINT_SEQ_END:
            qc_flag = "MAINT_TURB_UNPLUGGED"
        else:
            qc_flag = "OK"

        turb_clean = None if qc_flag == "MAINT_TURB_UNPLUGGED" else turb_mv
        dt_air_water = t_a - t_w
        tds_ppm = uncal_dfrobot_tds_ppm(float(tds_mv), t_w)

        records.append(
            {
                "raw": raw,
                "global_row": idx,
                "segment_id": seg_id,
                "seq": seq,
                "uptime_s": up,
                "dt_s": dt_s,
                "cum_active_h": cum_active_h,
                "approx_dt": approx_dt,
                "approx_local_time_utc7": approx_dt.isoformat(timespec="seconds"),
                "qc_flag": qc_flag,
                "t_water_c": t_w,
                "t_air_c": t_a,
                "rh_pct": rh,
                "p_hpa": p_hpa,
                "tds_mV": tds_mv,
                "turb_adc_mV": turb_mv,
                "turb_clean_mV": turb_clean,
                "ph_adc_mV": ph_mv,
                "bat_adc_mV": bat_adc_mv,
                "bat_V": bat_v,
                "lora_ok": lora_ok,
                "t_air_minus_t_water_c": dt_air_water,
                "tds_est_ppm_uncal_25c": tds_ppm,
            }
        )
        prev_seq = seq
        prev_up = up

    # -------------------------------------------------------------------------
    # Run verbatim Paper #1 Causal RLS 5x5 on real tropical indoor p_hpa:
    # 1) Continuous stitched wall-clock across all 884 rows (for annotated CSV)
    #    Updating RLS only on steady 5-min samples (seq >= 4) so 5-s boot bursts
    #    do not triple-weight t=0; prediction evaluated at every row.
    # 2) Continuous stitched Seg 2 + Seg 3 (48.7 h post-24h calm-weather sanity check)
    # 3) Independent cold-start Seg 3 (55.59 h, full 24h warmup + 31.59 h eval)
    # 4) Independent cold-start Seg 2 (17.00 h, <24h warmup -> 6h/12h convergence)
    # -------------------------------------------------------------------------
    t0_all = records[0]["approx_dt"]
    t_h_all = np.array([(r["approx_dt"] - t0_all).total_seconds() / 3600.0 for r in records], dtype=np.float64)
    p_all = np.array([r["p_hpa"] for r in records], dtype=np.float64)
    upd_all = np.array([r["seq"] >= 4 for r in records], dtype=bool)
    rls_all = run_causal_rls_5x5(t_h_all, p_all, update_mask=upd_all)

    for i, r in enumerate(records):
        r["rls_p_fit_hpa"] = float(rls_all["p_pred_f32"][i])
        r["rls_p_resid_hpa"] = float(rls_all["resid_f32"][i])

    # Seg 2 + Seg 3 stitched
    recs_s23 = [r for r in records if r["segment_id"] in (2, 3)]
    t0_s23 = recs_s23[0]["approx_dt"]
    t_h_s23 = np.array([(r["approx_dt"] - t0_s23).total_seconds() / 3600.0 for r in recs_s23], dtype=np.float64)
    p_s23 = np.array([r["p_hpa"] for r in recs_s23], dtype=np.float64)
    upd_s23 = np.array([r["seq"] >= 4 for r in recs_s23], dtype=bool)
    rls_s23 = run_causal_rls_5x5(t_h_s23, p_s23, update_mask=upd_s23)

    # Independent Seg 3 (strictly using monotonic uptime_s / 3600.0 — zero clock assumptions!)
    recs_s3 = [r for r in records if r["segment_id"] == 3]
    t_h_s3 = np.array([r["uptime_s"] / 3600.0 for r in recs_s3], dtype=np.float64)
    p_s3 = np.array([r["p_hpa"] for r in recs_s3], dtype=np.float64)
    upd_s3 = np.array([r["seq"] >= 4 for r in recs_s3], dtype=bool)
    rls_s3 = run_causal_rls_5x5(t_h_s3, p_s3, update_mask=upd_s3)

    # Independent Seg 2 (strictly using monotonic uptime_s / 3600.0)
    recs_s2 = [r for r in records if r["segment_id"] == 2]
    t_h_s2 = np.array([r["uptime_s"] / 3600.0 for r in recs_s2], dtype=np.float64)
    p_s2 = np.array([r["p_hpa"] for r in recs_s2], dtype=np.float64)
    upd_s2 = np.array([r["seq"] >= 4 for r in recs_s2], dtype=bool)
    rls_s2 = run_causal_rls_5x5(t_h_s2, p_s2, update_mask=upd_s2)

    # Also verify sensitivity: updating on ALL rows including seq<=3 in Seg 3
    rls_s3_allrows = run_causal_rls_5x5(t_h_s3, p_s3, update_mask=np.ones(len(recs_s3), dtype=bool))

    # -------------------------------------------------------------------------
    # Write annotated CSV (all 884 rows verbatim + added columns)
    # -------------------------------------------------------------------------
    added_cols = [
        "global_row",
        "segment_id",
        "dt_s",
        "cum_active_h",
        "approx_local_time_utc7",
        "qc_flag",
        "turb_clean_mV",
        "t_air_minus_t_water_c",
        "tds_est_ppm_uncal_25c",
        "rls_p_fit_hpa",
        "rls_p_resid_hpa",
    ]
    out_fieldnames = orig_fieldnames + added_cols
    with ANNOTATED_CSV.open("w", encoding="utf-8", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=out_fieldnames)
        writer.writeheader()
        for r in records:
            out_row = dict(r["raw"])  # verbatim raw strings
            out_row.update(
                {
                    "global_row": r["global_row"],
                    "segment_id": r["segment_id"],
                    "dt_s": "" if r["dt_s"] is None else r["dt_s"],
                    "cum_active_h": f"{r['cum_active_h']:.4f}",
                    "approx_local_time_utc7": r["approx_local_time_utc7"],
                    "qc_flag": r["qc_flag"],
                    "turb_clean_mV": "" if r["turb_clean_mV"] is None else r["turb_clean_mV"],
                    "t_air_minus_t_water_c": f"{r['t_air_minus_t_water_c']:.2f}",
                    "tds_est_ppm_uncal_25c": f"{r['tds_est_ppm_uncal_25c']:.2f}",
                    "rls_p_fit_hpa": f"{r['rls_p_fit_hpa']:.4f}",
                    "rls_p_resid_hpa": f"{r['rls_p_resid_hpa']:.4f}",
                }
            )
            writer.writerow(out_row)

    # -------------------------------------------------------------------------
    # Detailed Analyses for JSON Summary
    # -------------------------------------------------------------------------
    segs = {s: [r for r in records if r["segment_id"] == s] for s in (1, 2, 3)}
    steady_all = [r for r in records if r["seq"] >= 4]
    steady_clean_turb = [r for r in steady_all if r["qc_flag"] != "MAINT_TURB_UNPLUGGED"]

    # 1. Sampling interval jitter
    steady_dts = [r["dt_s"] for r in records if r["seq"] >= 4 and r["dt_s"] is not None]
    burst_dts = [r["dt_s"] for r in records if r["seq"] in (2, 3) and r["dt_s"] is not None]
    jitter_summary = {
        "startup_burst_seq2_3": {
            "n": len(burst_dts),
            "values_s": burst_dts,
            "min_s": min(burst_dts),
            "max_s": max(burst_dts),
        },
        "steady_state_seq_ge_4": {
            **summary_stats(steady_dts),
            "exact_300s_count": int(sum(1 for d in steady_dts if d == 300)),
            "exact_301s_count": int(sum(1 for d in steady_dts if d == 301)),
            "other_dt_count": int(sum(1 for d in steady_dts if d not in (300, 301))),
            "max_gap_s": int(max(steady_dts)),
            "gaps_gt_320s": int(sum(1 for d in steady_dts if d > 320)),
        },
    }

    # 2. TDS linear drift in Seg 3 + correlations with t_water_c / rh_pct / t_air_c
    s3_by_seq = {r["seq"]: r for r in segs[3]}
    s3_steady = [r for r in segs[3] if r["seq"] >= 4]
    s3_days = np.array([r["uptime_s"] / 86400.0 for r in s3_steady], dtype=np.float64)
    s3_tds = np.array([r["tds_mV"] for r in s3_steady], dtype=np.float64)
    s3_tw = np.array([r["t_water_c"] for r in s3_steady], dtype=np.float64)
    s3_rh = np.array([r["rh_pct"] for r in s3_steady], dtype=np.float64)
    s3_ta = np.array([r["t_air_c"] for r in s3_steady], dtype=np.float64)
    tds_fit_s3 = ols_linear_fit(s3_days, s3_tds)
    s3_tds_init10 = float(np.mean(s3_tds[:10]))
    tds_pct_per_day = round(100.0 * tds_fit_s3["slope"] / s3_tds_init10, 4)

    # Also compute pre-maint (seq 4..270) and post-maint (seq 297..670) TDS slopes to note handling shift
    s3_pre = [r for r in segs[3] if 4 <= r["seq"] <= 270]
    s3_post = [r for r in segs[3] if 297 <= r["seq"] <= 670]
    s3_maint = [r for r in segs[3] if MAINT_SEQ_START <= r["seq"] <= MAINT_SEQ_END]

    tds_fit_pre = ols_linear_fit(
        np.array([r["uptime_s"] / 86400.0 for r in s3_pre]),
        np.array([r["tds_mV"] for r in s3_pre]),
    )
    tds_fit_post = ols_linear_fit(
        np.array([r["uptime_s"] / 86400.0 for r in s3_post]),
        np.array([r["tds_mV"] for r in s3_post]),
    )

    def corr_pair(a: np.ndarray, b: np.ndarray) -> Dict[str, Any]:
        pr, pp = stats.pearsonr(a, b)
        sr, sp = stats.spearmanr(a, b)
        return {
            "pearson_r": round(float(pr), 4),
            "pearson_p": float(pp),
            "spearman_rho": round(float(sr), 4),
            "spearman_p": float(sp),
        }

    def step_event(seq_prev: int, seq_cur: int, kind: str) -> Dict[str, Any]:
        r0, r1 = s3_by_seq[seq_prev], s3_by_seq[seq_cur]
        return {
            "segment_id": 3,
            "seq_from": seq_prev,
            "seq_to": seq_cur,
            "approx_time_utc7": r1["approx_local_time_utc7"],
            "tds_from_mV": int(r0["tds_mV"]),
            "tds_to_mV": int(r1["tds_mV"]),
            "delta_tds_mV": int(r1["tds_mV"] - r0["tds_mV"]),
            "category": kind,
        }

    def subwindow_tds_stats(rows_win: List[Dict[str, Any]], label: str, seq_label: str) -> Dict[str, Any]:
        t_days = np.array([r["uptime_s"] / 86400.0 for r in rows_win], dtype=np.float64)
        y_vals = np.array([r["tds_mV"] for r in rows_win], dtype=np.float64)
        fit = ols_linear_fit(t_days, y_vals)
        dur_h = round((rows_win[-1]["uptime_s"] - rows_win[0]["uptime_s"]) / 3600.0, 3)
        return {
            "label": label,
            "seq_range": seq_label,
            "n": len(rows_win),
            "duration_h": dur_h,
            "start_mV": int(rows_win[0]["tds_mV"]),
            "end_mV": int(rows_win[-1]["tds_mV"]),
            "net_change_mV": int(rows_win[-1]["tds_mV"] - rows_win[0]["tds_mV"]),
            "min_mV": int(np.min(y_vals)),
            "max_mV": int(np.max(y_vals)),
            "mean_mV": round(float(np.mean(y_vals)), 4),
            "slope_mV_per_day": round(fit["slope"], 4),
            "r2": fit["r2"],
            "p_value": fit["p_value"],
        }

    s3_sub1 = [s3_by_seq[q] for q in range(4, 213)]
    s3_sub2 = [s3_by_seq[q] for q in range(213, 271)]
    s3_sub3 = [s3_by_seq[q] for q in range(297, 388)]
    s3_sub4 = [s3_by_seq[q] for q in range(388, 671) if q != 410]

    tds_analysis = {
        "room_and_topup_context": {
            "room_environment": "Indoor room with A/C set near ~30 C plus an electric fan running, promoting evaporative cooling of the two open-top halved plastic water bottles and gradual evaporative concentration of dissolved solids.",
            "water_containers": "Two open-top halved plastic water bottles (separate container for pH probe vs TDS/DS18B20/MJKDZ probes to avoid Phase 1 ground-loop coupling).",
            "operator_topup_note": "Operator recalls 1 single tap-water top-up during the 72.93 h run (exact clock time unlogged). Because Seg 3 contains 5 abrupt step discontinuities (two downward steps at seq 213 and seq 388 plus three handling steps during probe unplugging), a single full-Seg-3 linear trend is confounded and MUST NOT be interpreted as pure evaporation; undisturbed sub-windows are reported separately.",
            "all_five_step_discontinuities": [
                step_event(212, 213, "abrupt_downward_step_candidate"),
                step_event(270, 271, "maint_unplug_handling_step"),
                step_event(282, 283, "maint_handling_step"),
                step_event(288, 289, "maint_handling_step"),
                step_event(387, 388, "abrupt_downward_step_candidate"),
            ],
            "abrupt_downward_steps_candidates": [
                step_event(212, 213, "abrupt_downward_step_candidate"),
                step_event(387, 388, "abrupt_downward_step_candidate"),
            ],
            "maint_handling_steps": [
                step_event(270, 271, "maint_unplug_handling_step"),
                step_event(282, 283, "maint_handling_step"),
                step_event(288, 289, "maint_handling_step"),
            ],
        },
        "undisturbed_subwindows": {
            "seg3_sub1_seq_4_212": subwindow_tds_stats(s3_sub1, "Pre-first-step undisturbed window", "4..212"),
            "seg3_sub2_seq_213_270": subwindow_tds_stats(s3_sub2, "Flat pre-maintenance window after -15 mV step", "213..270"),
            "seg3_sub3_seq_297_387": subwindow_tds_stats(s3_sub3, "Post-seal window before -17 mV step", "297..387"),
            "seg3_sub4_seq_388_670_ex410": subwindow_tds_stats(s3_sub4, "Post-step window to end (excluding seq 410 glitch)", "388..670 (ex 410)"),
        },
        "seg3_steady_seq_ge_4_confounded_reference": {
            **tds_fit_s3,
            "confounded_by_step_discontinuities": True,
            "confounding_note": "Full-Seg-3 OLS (+19.08 mV/day, R2=0.7273) crosses 5 abrupt step discontinuities (seq 213: -15 mV, seq 271: +19 mV, seq 283: -23 mV, seq 289: +18 mV, seq 388: -17 mV) and is reported for reference only — NOT as a pure evaporation rate. Use raw net change (205 -> 248 mV, +43 mV) and undisturbed_subwindows instead.",
            "slope_mV_per_day": round(tds_fit_s3["slope"], 4),
            "initial_10sample_mean_mV": round(s3_tds_init10, 4),
            "slope_pct_per_day_vs_initial": tds_pct_per_day,
            "start_val_seq4_mV": int(s3_steady[0]["tds_mV"]),
            "end_val_seq670_mV": int(s3_steady[-1]["tds_mV"]),
            "net_change_mV": int(s3_steady[-1]["tds_mV"] - s3_steady[0]["tds_mV"]),
            "corr_with_t_water_c": corr_pair(s3_tds, s3_tw),
            "corr_with_rh_pct": corr_pair(s3_tds, s3_rh),
            "corr_with_t_air_c": corr_pair(s3_tds, s3_ta),
            "step_diff": step_diff_stats(s3_steady, "tds_mV"),
        },
        "seg3_pre_maint_seq_4_270": {
            **tds_fit_pre,
            "slope_mV_per_day": round(tds_fit_pre["slope"], 4),
            "mean_mV": round(float(np.mean([r["tds_mV"] for r in s3_pre])), 4),
        },
        "seg3_during_maint_seq_271_296": {
            "n": len(s3_maint),
            "min_mV": int(min(r["tds_mV"] for r in s3_maint)),
            "max_mV": int(max(r["tds_mV"] for r in s3_maint)),
            "mean_mV": round(float(np.mean([r["tds_mV"] for r in s3_maint])), 4),
            "note": "Handling steps during MJKDZ unplugging window: seq 270->271 (+19 mV, 210->229 mV), seq 282->283 (-23 mV, 233->210 mV), and seq 288->289 (+18 mV, 213->231 mV).",
        },
        "seg3_post_maint_seq_297_670": {
            **tds_fit_post,
            "slope_mV_per_day": round(tds_fit_post["slope"], 4),
            "mean_mV": round(float(np.mean([r["tds_mV"] for r in s3_post])), 4),
        },
        "all_steady_seq_ge_4_correlations": {
            "corr_with_t_water_c": corr_pair(
                np.array([r["tds_mV"] for r in steady_all], dtype=np.float64),
                np.array([r["t_water_c"] for r in steady_all], dtype=np.float64),
            ),
            "corr_with_rh_pct": corr_pair(
                np.array([r["tds_mV"] for r in steady_all], dtype=np.float64),
                np.array([r["rh_pct"] for r in steady_all], dtype=np.float64),
            ),
        },
    }

    # 3. Turbidity pre-seal (Seg 3 seq 4..270) vs post-seal (Seg 3 seq 297..670)
    turb_pre_vals = np.array([r["turb_adc_mV"] for r in s3_pre], dtype=np.float64)
    turb_post_vals = np.array([r["turb_adc_mV"] for r in s3_post], dtype=np.float64)
    t_stat, t_p = stats.ttest_ind(turb_post_vals, turb_pre_vals, equal_var=False)
    u_stat, u_p = stats.mannwhitneyu(turb_post_vals, turb_pre_vals, alternative="two-sided")
    turb_post_fit = ols_linear_fit(
        np.array([r["uptime_s"] / 86400.0 for r in s3_post]),
        turb_post_vals,
    )
    turb_pre_fit = ols_linear_fit(
        np.array([r["uptime_s"] / 86400.0 for r in s3_pre]),
        turb_pre_vals,
    )
    turb_post_no_spike = [r for r in s3_post if r["seq"] != 410]
    turb_pre_tw = np.array([r["t_water_c"] for r in s3_pre], dtype=np.float64)
    turb_pre_ta = np.array([r["t_air_c"] for r in s3_pre], dtype=np.float64)
    turb_post_ex410_vals = np.array([r["turb_adc_mV"] for r in turb_post_no_spike], dtype=np.float64)
    turb_post_ex410_tw = np.array([r["t_water_c"] for r in turb_post_no_spike], dtype=np.float64)
    turb_post_ex410_ta = np.array([r["t_air_c"] for r in turb_post_no_spike], dtype=np.float64)
    turb_pre_tw_fit = ols_linear_fit(turb_pre_tw, turb_pre_vals)
    turb_post_tw_fit = ols_linear_fit(turb_post_ex410_tw, turb_post_ex410_vals)

    overnight_post = [r["turb_adc_mV"] for r in turb_post_no_spike if 392 <= r["seq"] <= 489]
    morning_day_post = [r["turb_adc_mV"] for r in turb_post_no_spike if 498 <= r["seq"] <= 599]
    r409, r410, r411 = s3_by_seq[409], s3_by_seq[410], s3_by_seq[411]

    turb_pre_post = {
        "pre_seal_seg3_seq_4_270": {
            **summary_stats(turb_pre_vals),
            "step_diff": step_diff_stats(s3_pre, "turb_adc_mV"),
            "linear_drift_mV_per_day": round(turb_pre_fit["slope"], 4),
            "linear_drift_r2": turb_pre_fit["r2"],
            "temp_sensitivity": {
                "corr_with_t_water_c": corr_pair(turb_pre_vals, turb_pre_tw),
                "corr_with_t_air_c": corr_pair(turb_pre_vals, turb_pre_ta),
                "slope_vs_t_water_mV_per_C": round(turb_pre_tw_fit["slope"], 4),
            },
        },
        "maint_unplugged_seg3_seq_271_296": {
            **summary_stats([r["turb_adc_mV"] for r in s3_maint]),
            "duration_h": round((s3_maint[-1]["uptime_s"] - s3_maint[0]["uptime_s"] + 300) / 3600.0, 3),
            "same_unit_ab_confirmed": True,
            "sealant_material": "ZHANLIDA black electronic adhesive tube (rear code JC-804B)",
            "sealant_location": "Potted into the rear blue plastic housing cavity around the 3-pin wire connector behind the green PCB, leaving the black optical U-slot open for water flow.",
            "preceding_handling_seq": 268,
            "preceding_handling_time_utc7": s3_by_seq[268]["approx_local_time_utc7"],
            "immediate_return_seq_297_298_mV": [int(s3_by_seq[297]["turb_adc_mV"]), int(s3_by_seq[298]["turb_adc_mV"])],
            "lighting_context": "True same-unit A/B: the exact same MJKDZ probe was removed, potted with ZHANLIDA (JC-804B) black electronic adhesive in the rear blue housing cavity around the 3-pin connector behind the green PCB (leaving the black optical U-slot open), dried, and reconnected. Window curtains remained fully drawn throughout and the setup sat near the room entrance door; indoor room lighting was on during the 2026-12-23 sealing window (~12:06-14:16, preceded by handling at seq 268 ~11:51); immediately upon reconnection at seq 297-298 (~14:16-14:21), turbidity returned to 1542-1543 mV (consistent with pre-seal 1535-1537 mV).",
        },
        "post_seal_seg3_seq_297_670": {
            **summary_stats(turb_post_vals),
            "step_diff": step_diff_stats(s3_post, "turb_adc_mV"),
            "step_diff_excluding_single_spike_seq410": step_diff_stats(turb_post_no_spike, "turb_adc_mV"),
            "temp_sensitivity_excluding_seq410": {
                "n": len(turb_post_no_spike),
                "corr_with_t_water_c": corr_pair(turb_post_ex410_vals, turb_post_ex410_tw),
                "corr_with_t_air_c": corr_pair(turb_post_ex410_vals, turb_post_ex410_ta),
                "slope_vs_t_water_mV_per_C": round(turb_post_tw_fit["slope"], 4),
            },
            "ambient_light_day_night_shift": {
                "evening_drop_seq_390_to_391": {
                    "approx_time_utc7": s3_by_seq[391]["approx_local_time_utc7"],
                    "turb_from_mV": int(s3_by_seq[390]["turb_adc_mV"]),
                    "turb_to_mV": int(s3_by_seq[391]["turb_adc_mV"]),
                    "delta_mV": int(s3_by_seq[391]["turb_adc_mV"] - s3_by_seq[390]["turb_adc_mV"]),
                },
                "overnight_seq_392_489_ex410": summary_stats(overnight_post),
                "morning_rise_seq_489_to_498": {
                    "start_time_utc7": s3_by_seq[490]["approx_local_time_utc7"],
                    "end_time_utc7": s3_by_seq[498]["approx_local_time_utc7"],
                    "turb_seq_489_mV": int(s3_by_seq[489]["turb_adc_mV"]),
                    "turb_seq_490_mV": int(s3_by_seq[490]["turb_adc_mV"]),
                    "turb_seq_498_mV": int(s3_by_seq[498]["turb_adc_mV"]),
                },
                "next_day_seq_498_599": summary_stats(morning_day_post),
                "lighting_geometry": "Window curtains were fully drawn/closed throughout; setup sat near the room entrance door, exposed only to indoor room lights and spill light from an adjacent bathroom (not window daylight).",
                "note": "Open U-slot MJKDZ phototransistor exhibits a ~10-14 mV indoor lights-off/lights-on shift (combined with strong negative temperature sensitivity r = -0.76 to -0.82, NOT window sunrise/daylight): dropping 1522->1508 mV at seq 391 (~22:06), holding 1500-1506 mV overnight (median 1504 mV), and stepping back up to 1514-1525 mV at seq 490..498 (~06:21-07:01).",
            },
            "multi_channel_glitch_seq_410": {
                "segment_id": 3,
                "seq": 410,
                "approx_time_utc7": r410["approx_local_time_utc7"],
                "tds_mV_seq_409_410_411": [int(r409["tds_mV"]), int(r410["tds_mV"]), int(r411["tds_mV"])],
                "delta_tds_mV": int(r410["tds_mV"] - r409["tds_mV"]),
                "turb_adc_mV_seq_409_410_411": [int(r409["turb_adc_mV"]), int(r410["turb_adc_mV"]), int(r411["turb_adc_mV"])],
                "delta_turb_mV": int(r410["turb_adc_mV"] - r409["turb_adc_mV"]),
                "ph_adc_mV_seq_409_410_411": [int(r409["ph_adc_mV"]), int(r410["ph_adc_mV"]), int(r411["ph_adc_mV"])],
                "delta_ph_mV": int(r410["ph_adc_mV"] - r409["ph_adc_mV"]),
                "interpretation": "Unverified single-sample multi-channel excursion at seq 410 (TDS +17 mV, Turb -101 mV, pH -12 mV, recovering at seq 411). Operator does not recall the exact cause; possibly an accidental physical bump/disturbance or brief 5V-rail transient rather than a turbidity-only hardware fault.",
            },
            "single_sample_spike_note": "Seg 3 seq 410 (approx 2026-12-23T23:41+07:00) recorded a multi-channel single-sample transient (Turb 1505->1404->1505 mV, TDS +17 mV, pH -12 mV), inflating raw post-seal Turb SD(diff) from 2.01 mV to 7.67 mV while median |diff| remained 1.0 mV.",
            "linear_drift_mV_per_day": round(turb_post_fit["slope"], 4),
            "linear_drift_r2": turb_post_fit["r2"],
        },
        "comparison_post_minus_pre": {
            "mean_shift_mV": round(float(np.mean(turb_post_vals) - np.mean(turb_pre_vals)), 4),
            "median_shift_mV": round(float(np.median(turb_post_vals) - np.median(turb_pre_vals)), 4),
            "sd_ratio_post_over_pre": round(
                float(np.std(turb_post_vals, ddof=1) / np.std(turb_pre_vals, ddof=1)), 4
            ),
            "welch_t_stat": round(float(t_stat), 4),
            "welch_p_value": float(t_p),
            "mannwhitney_u": float(u_stat),
            "mannwhitney_p_value": float(u_p),
            "note": "Post-seal turbidity returned immediately to 1542-1543 mV (seq 297-298) matching pre-seal ~1535-1537 mV, indicating potting ZHANLIDA (JC-804B) black electronic adhesive in the rear blue housing cavity (around the 3-pin connector behind the green PCB, with the black optical U-slot left open) did not degrade the optical baseline; the -10.67 mV post-seal mean difference is largely explained by strong negative temperature sensitivity (r = -0.76 to -0.82 vs t_water/t_air) combined with ~10-14 mV indoor lights-off/lights-on room-light shifts (curtains fully drawn, no window daylight) on the open U-slot phototransistor.",
        },
    }

    # 4. pH warmup behavior (seq 1..15 vs steady-state), long-term drift, and step-to-step noise (missing C104)
    def ph_seg_profile(seg_rows: List[Dict[str, Any]]) -> Dict[str, Any]:
        w1_3 = [r["ph_adc_mV"] for r in seg_rows if r["seq"] <= 3]
        w1_15 = [r["ph_adc_mV"] for r in seg_rows if r["seq"] <= 15]
        w4_15 = [r["ph_adc_mV"] for r in seg_rows if 4 <= r["seq"] <= 15]
        ss_ge16 = [r for r in seg_rows if r["seq"] >= 16]
        ss_ge4 = [r for r in seg_rows if r["seq"] >= 4]
        out: Dict[str, Any] = {
            "seq_1_to_3_boot_burst": {
                "values_mV": w1_3,
                "delta_seq1_to_seq3_mV": (w1_3[-1] - w1_3[0]) if len(w1_3) >= 2 else None,
            },
            "seq_1_to_15": summary_stats(w1_15),
            "seq_4_to_15": summary_stats(w4_15),
            "steady_state_seq_ge_16": summary_stats([r["ph_adc_mV"] for r in ss_ge16]),
            "step_diff_steady_seq_ge_16": step_diff_stats(ss_ge16, "ph_adc_mV"),
            "step_diff_steady_seq_ge_4": step_diff_stats(ss_ge4, "ph_adc_mV"),
        }
        if len(ss_ge16) >= 10:
            fit16 = ols_linear_fit(
                np.array([r["uptime_s"] / 86400.0 for r in ss_ge16]),
                np.array([r["ph_adc_mV"] for r in ss_ge16], dtype=np.float64),
            )
            out["long_term_drift_seq_ge_16"] = {
                **fit16,
                "slope_mV_per_day": round(fit16["slope"], 4),
            }
            out["warmup_vs_steady_mean_diff_mV"] = round(
                float(np.mean(w1_15) - np.mean([r["ph_adc_mV"] for r in ss_ge16])), 4
            )
            out["seq1_minus_steady_mean_mV"] = round(
                float(w1_3[0] - np.mean([r["ph_adc_mV"] for r in ss_ge16])), 4
            )
        return out

    ph_steady_all_ge16 = [r for r in records if r["seq"] >= 16]
    ph_analysis = {
        "seg1": ph_seg_profile(segs[1]),
        "seg2": ph_seg_profile(segs[2]),
        "seg3": ph_seg_profile(segs[3]),
        "overall_steady_seq_ge_16": {
            **summary_stats([r["ph_adc_mV"] for r in ph_steady_all_ge16]),
            "step_diff": step_diff_stats(ph_steady_all_ge16, "ph_adc_mV"),
        },
        "overall_steady_seq_ge_4_step_diff": step_diff_stats(steady_all, "ph_adc_mV"),
        "cross_channel_step_noise_comparison_seg3_clean": {
            "ph_adc_mV_sd_diff": step_diff_stats([r for r in segs[3] if r["seq"] >= 16], "ph_adc_mV")["sd_diff"],
            "tds_mV_sd_diff": step_diff_stats(s3_steady, "tds_mV")["sd_diff"],
            "turb_clean_pre_sd_diff": step_diff_stats(s3_pre, "turb_adc_mV")["sd_diff"],
            "turb_clean_post_sd_diff": step_diff_stats(s3_post, "turb_adc_mV")["sd_diff"],
        },
        "hardware_caveat": "GPIO 39 pH divider (10k/10k) lacks the 100 nF C104 decoupling capacitor in Phase 1 hardware (`Sheet1.SchDoc`), and PH-4502C exhibits a 73-141 mV startup transient across seq 1..4 on every power cycle.",
    }

    # 5. Open-lid housing air-vs-water offset (t_air_c - t_water_c)
    open_lid_offset = {
        "overall_all_884": summary_stats([r["t_air_minus_t_water_c"] for r in records]),
        "overall_steady_seq_ge_4": summary_stats([r["t_air_minus_t_water_c"] for r in steady_all]),
        "seg1": summary_stats([r["t_air_minus_t_water_c"] for r in segs[1]]),
        "seg2": summary_stats([r["t_air_minus_t_water_c"] for r in segs[2]]),
        "seg3": summary_stats([r["t_air_minus_t_water_c"] for r in segs[3]]),
        "corr_t_air_vs_t_water_all": corr_pair(
            np.array([r["t_air_c"] for r in records]),
            np.array([r["t_water_c"] for r in records]),
        ),
        "physical_context": {
            "enclosure_lid_state": "ABS enclosure lid remained OPEN throughout the entire 72.93 h indoor tap-water test for ventilation.",
            "water_containers": "Two open-top halved plastic water bottles (separate container for pH vs TDS/DS18B20/MJKDZ).",
            "room_environment": "Indoor A/C set near ~30 C plus electric fan; open-lid housing air-vs-water offset (t_air_c - t_water_c = +1.75 +/- 0.41 C) reflects local ESP32/board warmth inside the open-lid ABS box combined with fan-driven evaporative cooling of the halved-bottle water.",
            "peak_offset_event": {
                "segment_id": 3,
                "seq_range": [280, 281],
                "approx_time_utc7": [
                    s3_by_seq[280]["approx_local_time_utc7"],
                    s3_by_seq[281]["approx_local_time_utc7"],
                ],
                "t_water_c": [s3_by_seq[280]["t_water_c"], s3_by_seq[281]["t_water_c"]],
                "t_air_c": [s3_by_seq[280]["t_air_c"], s3_by_seq[281]["t_air_c"]],
                "delta_c": [
                    round(s3_by_seq[280]["t_air_minus_t_water_c"], 2),
                    round(s3_by_seq[281]["t_air_minus_t_water_c"], 2),
                ],
                "note": "The +4.00 C maximum offset occurred during the MJKDZ sealing window because t_water dipped to 26.75 C while t_air remained steady at 30.74-30.75 C (water cooling/handling, not box overheating).",
            },
        },
    }

    # 6. Load official grader JSON outputs if present to embed exact audit linkage
    grader_summary: Dict[str, Any] = {}
    for label, fname, exit_code in [
        ("full_csv", "grade_72h_full.json", None),
        ("seg3_latest_epoch", "grade_72h_seg3.json", None),
    ]:
        gp = REPORTS_DIR / fname
        if gp.exists():
            gdata = json.loads(gp.read_text(encoding="utf-8"))
            verdict = gdata.get("overall_verdict")
            ec = 0 if verdict == "PASS" else (1 if verdict == "WARN" else 2)
            flagged = [
                {"check_id": c["check_id"], "status": c["status"], "title": c["title"], "detail": c["detail"]}
                for c in gdata.get("checks", [])
                if c.get("status") in ("WARN", "FAIL")
            ]
            grader_summary[label] = {
                "report_json": gp.relative_to(BASE_DIR).as_posix(),
                "overall_verdict": verdict,
                "exit_code": ec,
                "summary_counts": gdata.get("summary_counts"),
                "flagged_checks": flagged,
            }

    # Extract exact V2.2 trigger episode intervals for Seg 2+3 stitched run
    v22_episodes: List[Dict[str, Any]] = []
    tr_s23 = rls_s23["trig"]
    ew_s23 = rls_s23["ewma_f32"]
    res_s23 = rls_s23["resid_f32"]
    in_ep = False
    ep_start_i = 0
    for i in range(len(recs_s23)):
        if bool(tr_s23[i]) and not in_ep:
            in_ep = True
            ep_start_i = i
        elif (not bool(tr_s23[i])) and in_ep:
            in_ep = False
            ep_end_i = i - 1
            sl = slice(ep_start_i, ep_end_i + 1)
            v22_episodes.append(
                {
                    "segment_id": recs_s23[ep_start_i]["segment_id"],
                    "seq_start": recs_s23[ep_start_i]["seq"],
                    "seq_end": recs_s23[ep_end_i]["seq"],
                    "approx_start_utc7": recs_s23[ep_start_i]["approx_local_time_utc7"],
                    "approx_end_utc7": recs_s23[ep_end_i]["approx_local_time_utc7"],
                    "n_steps": int(ep_end_i - ep_start_i + 1),
                    "duration_min": int((ep_end_i - ep_start_i + 1) * 5),
                    "peak_p_hpa": round(float(max(r["p_hpa"] for r in recs_s23[sl])), 2),
                    "peak_resid_hpa": round(float(np.max(res_s23[sl])), 4),
                    "peak_ewma_hpa": round(float(np.max(ew_s23[sl])), 4),
                    "max_rh_pct": round(float(max(r["rh_pct"] for r in recs_s23[sl])), 2),
                }
            )
    if in_ep:
        ep_end_i = len(recs_s23) - 1
        sl = slice(ep_start_i, ep_end_i + 1)
        v22_episodes.append(
            {
                "segment_id": recs_s23[ep_start_i]["segment_id"],
                "seq_start": recs_s23[ep_start_i]["seq"],
                "seq_end": recs_s23[ep_end_i]["seq"],
                "approx_start_utc7": recs_s23[ep_start_i]["approx_local_time_utc7"],
                "approx_end_utc7": recs_s23[ep_end_i]["approx_local_time_utc7"],
                "n_steps": int(ep_end_i - ep_start_i + 1),
                "duration_min": int((ep_end_i - ep_start_i + 1) * 5),
                "peak_p_hpa": round(float(max(r["p_hpa"] for r in recs_s23[sl])), 2),
                "peak_resid_hpa": round(float(np.max(res_s23[sl])), 4),
                "peak_ewma_hpa": round(float(np.max(ew_s23[sl])), 4),
                "max_rh_pct": round(float(max(r["rh_pct"] for r in recs_s23[sl])), 2),
            }
        )

    # Assemble final summary JSON
    summary: Dict[str, Any] = {
        "metadata": {
            "dataset_name": "Phase 1 72.93h Tap-Water Burn-In (Bo 1)",
            "water_source": "Unfiltered municipal tap water from an indoor residential sink",
            "enclosure_lid_state": "OPEN throughout entire 72.93 h indoor test (for ventilation)",
            "water_containers": "Two open-top halved plastic water bottles (separate container for pH vs TDS/DS18B20/MJKDZ)",
            "sealant_material": "ZHANLIDA black electronic adhesive tube (rear code JC-804B) potted into the rear blue plastic housing cavity around the 3-pin wire connector behind the green PCB on the same MJKDZ probe (black optical U-slot left open; Seg 3 seq 271..296)",
            "indoor_lighting_geometry": "Window curtains fully drawn/closed throughout; setup near room entrance door exposed only to indoor room lights and spill light from adjacent bathroom (no window daylight)",
            "raw_csv_path": RAW_CSV.relative_to(BASE_DIR).as_posix(),
            "raw_csv_bytes": file_size,
            "raw_csv_sha256": file_sha256,
            "annotated_csv_path": ANNOTATED_CSV.relative_to(BASE_DIR).as_posix(),
            "total_rows": len(records),
            "total_active_s": int(sum(segs[s][-1]["uptime_s"] for s in (1, 2, 3))),
            "total_active_h": round(sum(segs[s][-1]["uptime_s"] for s in (1, 2, 3)) / 3600.0, 4),
            "sd_formula": "sample standard deviation (ddof=1)",
            "timestamp_caveat": "Phase 1 node has no RTC. Relative timing within each segment is exact via ESP32 uptime_s; approx_local_time_utc7 is reconstructed from documented UTC+07:00 window anchors.",
            "tds_curve_caveat": "tds_est_ppm_uncal_25c uses the uncalibrated DFRobot/SMT3251 reference polynomial (2%/C compensation to 25 C, 0.5 factor) for indicative ordering only; raw tds_mV is primary.",
            "qc_flag_counts": {
                flag: int(sum(1 for r in records if r["qc_flag"] == flag))
                for flag in ("OK", "BOOT_WARMUP", "MAINT_TURB_UNPLUGGED")
            },
        },
        "segments_overview": {
            f"seg{s}": {
                "n_rows": len(segs[s]),
                "seq_start": segs[s][0]["seq"],
                "seq_end": segs[s][-1]["seq"],
                "uptime_start_s": segs[s][0]["uptime_s"],
                "uptime_end_s": segs[s][-1]["uptime_s"],
                "duration_h": round(segs[s][-1]["uptime_s"] / 3600.0, 4),
                "approx_start_utc7": segs[s][0]["approx_local_time_utc7"],
                "approx_end_utc7": segs[s][-1]["approx_local_time_utc7"],
            }
            for s in (1, 2, 3)
        },
        "official_grader": grader_summary,
        "channel_stats": {
            "overall_all_884": channel_stats_block(records),
            "overall_steady_seq_ge_4": channel_stats_block(steady_all),
            "overall_steady_clean_turb": {
                "n": len(steady_clean_turb),
                "turb_clean_mV": summary_stats([r["turb_clean_mV"] for r in steady_clean_turb]),
            },
            "seg1": channel_stats_block(segs[1]),
            "seg2": channel_stats_block(segs[2]),
            "seg3": channel_stats_block(segs[3]),
        },
        "sampling_interval_jitter": jitter_summary,
        "tds_drift_and_correlations": tds_analysis,
        "turbidity_pre_vs_post_seal": turb_pre_post,
        "ph_warmup_drift_and_noise": ph_analysis,
        "open_lid_air_vs_water_offset": open_lid_offset,
        "rls_5x5_tropical_indoor_barometer": {
            "scope_disclaimer": "Short 48.7 h calm-weather numerical sanity check (0 real storms) on real tropical indoor BME280 pressure. Checks float32 stability and S1+S2 tide subtraction only; does NOT validate storm detection. Any +4 B Dual-EWMA (alpha_slow=0.04) result is an in-sample calm-only observation (NOT validated on real storms; storm recall unverified).",
            "parameters_verbatim_paper1": {
                "dt_min": 5,
                "p_ref_hpa": round(float(P_REF_HPA), 2),
                "lam": round(float(LAM_F32), 4),
                "p0_diag": round(float(P0_DIAG_F32), 2),
                "warmup_hours": WARMUP_HOURS,
                "huber_cap_hpa": round(float(HUBER_CAP_F32), 2),
                "ewma_alpha": round(float(ALPHA_EWMA_F32), 2),
                "th_high_hpa": round(float(TH_HIGH_F32), 2),
                "th_low_hpa": round(float(TH_LOW_F32), 2),
                "dwell_on_steps": DWELL_ON,
                "dwell_off_steps": DWELL_OFF,
                "update_policy": "RLS and EWMA update on steady 5-min samples (seq >= 4) only; startup 5-s burst rows receive causal predictions without updating covariance.",
            },
            "continuous_all_segments_csv_col": {
                "integrity": rls_all["integrity"],
                "post_warmup_24h": rls_all["post_warmup_24h"],
            },
            "continuous_seg2_plus_seg3": {
                "note": "Primary 48.7 h post-24h tropical indoor calm-weather sanity check spanning Seg 2 + Seg 3 (~72.7 h wall clock across 8.7-min SD-readout gap; 0 real storms).",
                "integrity": rls_s23["integrity"],
                "post_warmup_24h": rls_s23["post_warmup_24h"],
                "v22_trigger_episodes": v22_episodes,
            },
            "independent_seg3_cold_start": {
                "note": "Strict single-boot monotonic uptime_s test (55.59 h total; 24.0 h warmup + 31.59 h post-warmup evaluation; zero wall-clock assumptions).",
                "integrity": rls_s3["integrity"],
                "post_warmup_24h": rls_s3["post_warmup_24h"],
                "post_12h_diagnostic": rls_s3["post_12h_diagnostic"],
                "sensitivity_updating_on_boot_burst_too": {
                    "post_warmup_24h": rls_s3_allrows["post_warmup_24h"],
                },
            },
            "independent_seg2_cold_start": {
                "note": "Seg 2 spans 17.00 h (< 24.0 h Paper #1 warmup threshold); post_6h and post_12h diagnostics shown for convergence inspection only.",
                "integrity": rls_s2["integrity"],
                "post_6h_diagnostic": rls_s2["post_6h_diagnostic"],
                "post_12h_diagnostic": rls_s2["post_12h_diagnostic"],
            },
        },
    }

    SUMMARY_JSON.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[OK] Wrote {ANNOTATED_CSV} ({ANNOTATED_CSV.stat().st_size} bytes)")
    print(f"[OK] Wrote {SUMMARY_JSON} ({SUMMARY_JSON.stat().st_size} bytes)")
    print(f"Raw CSV verified: {file_size} bytes, SHA-256={file_sha256}")


if __name__ == "__main__":
    main()
