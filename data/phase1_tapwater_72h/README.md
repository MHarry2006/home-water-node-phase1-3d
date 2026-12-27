# Phase 1 Bench Burn-In: Indoor Tap Water (`72.93 h`)

Raw microSD log and analysis scripts from a `72.93 h` indoor tap-water test on my Phase 1 node (`Bo 1`).

**Summary:** The node wrote `884 / 884` clean rows (`0` `NA`, `0` gaps `> 320 s`, `lora_ok = 884 / 884`, `0` unplanned resets in its `17.00 h` and `55.59 h` runs). Four Phase 1 limits showed up clearly for Phase 2 to fix: `MJKDZ` turbidity drifts with temperature (`r = -0.76` to `-0.82`) and indoor lights (`~10-14 mV`), `PH-4502C` on `GPIO 39` (no `C104` cap) has `~3x` higher step noise (`SD = 5.63 mV`), open-lid `BME280` reads `+1.75 °C` above water, and a `48.7 h` calm-weather `RLS 5x5` check fired `2` lag alerts.

*Notes:* Analog water channels are raw uncalibrated `mV` (not `ppm`, `NTU`, or `pH`). Phase 1 has no RTC (`+/-5-10 min` local time estimates; exact `uptime_s` per segment).

## Setup and Files

- Raw CSV: [`phase1_node1_tapwater_72h_20261221_20261224.csv`](phase1_node1_tapwater_72h_20261221_20261224.csv) (`52,988` B, `884` rows, SHA-256 `F7899A6D29304532BB2DBFECC0302AF2D74BAE031E835AE5FE20CFE3FEB2B1E1`).
- Window: `2026-12-21 ~20:14` to `2026-12-24 ~21:21` (`72.93 h` = `262,544 s`); `3 x 5 s` startup then `867 x 300 s` + `8 x 301 s`.
- Bench: `5 V / 2 A` USB (empty `18650` holder), **open ABS lid**, room A/C `~30 °C` + fan, curtains drawn near door (room/bathroom light only, no window sun), unfiltered municipal tap water in two open halved plastic bottles (`pH` separate; `1` unlogged top-up recalled).
- Contents: `scripts/`, `processed/` (`tapwater_72h_annotated.csv`, `tapwater_72h_summary.json`), `reports/` (`grade_72h_full.*`, `grade_72h_seg3.*`), and `figures/` (4 PNGs, `300 DPI`).

## Plots (`300 DPI`)

![Figure 1: 72.93 h timeline](figures/fig1_overview_72h_timeseries.png)
*Figure 1: All 884 rows (Seg 1-3), open-lid air-water offset, 5 TDS step jumps, and 2.17 h MJKDZ sealing unplug.*

![Figure 2: Tropical indoor barometer vs RLS 5x5](figures/fig2_barometer_s2_rls5x5.png)
*Figure 2: Short 48.7 h calm-weather sanity check (0 storms) of causal RLS 5x5 (140 B, float32).*

![Figure 3: Sealant A/B, pH noise, TDS steps, air-water offset](figures/fig3_sensor_stability_and_seal_ab.png)
*Figure 3: Same-unit MJKDZ seal check, pH step noise (no C104), Seg 3 TDS steps, and open-lid air-water offset.*

![Figure 4: Timing jitter and bench summary](figures/fig4_timing_jitter_and_scorecard.png)
*Figure 4: Steady dt_s histogram (867 x 300 s, 8 x 301 s) and bench summary table.*

## Segments and Stats (`n = 884`, `0` NA)

| Seg | Rows | `h` | Note |
| :---: | ---: | ---: | :--- |
| 1 | 7 | `0.34` | Check before `5 V / 2 A` wall adapter |
| 2 | 207 | `17.00` | Overnight (`0` resets); SD check pause |
| 3 | 670 | `55.59` | Multi-day (`0` resets); `26`-row sealing unplug (`#271-296`) |

| Channel | Min | Max | Mean ± SD | Note |
| :--- | ---: | ---: | ---: | :--- |
| `t_water_c` / `t_air_c` (°C) | 26.75 / 29.42 | 30.19 / 32.07 | 28.96±0.62 / 30.71±0.49 | Open-lid `t_air - t_water = +1.75 ± 0.41 °C` |
| `rh_pct` (%) / `p_hpa` | 29.1 / 998.9 | 54.0 / 1004.7 | 42.1±6.0 / 1001.9±1.37 | Tropical indoor air |
| `tds_mV` (raw mV) | 181 | 252 | 220.9 ± 19.9 | Uncalibrated `SMT3251` |
| `turb_clean_mV` (`n=858`) | 1404 | 1752 | 1522.2 ± 22.4 | Excludes `26` unplugged rows (`142 mV`) |
| `ph_adc_mV` (raw mV) | 1395 | 1664 | 1524.4 ± 19.4 | Uncalibrated `PH-4502C` (no `C104`) |
| `bat_V` / `lora_ok` | 0.28 V | 0.28 V | `884 / 884` | Empty holder; node TX (`Bo 2` RX checked separately) |

## Key Findings

- **Grader (`grade_bench_72h.py --ph-in-water`):** Full file gives `11 PASS / 4 WARN / 1 FAIL` ([`grade_72h_full.md`](reports/grade_72h_full.md)); Seg 3 gives `12 PASS / 3 WARN / 2 FAIL` ([`grade_72h_seg3.md`](reports/grade_72h_seg3.md), `0` resets). The only full-file `FAIL` is the `26`-row sealing unplug (`142 mV`); the `4` `WARN`s are `2` planned power cycles, a `14`-row flat `DS18B20` stretch, a `--ph-in-water` reminder (`r = 0.01`), and the `0.28 V` empty holder.
- **`MJKDZ` rear-cavity seal (`Seg 3`):** The same probe was potted with `ZHANLIDA` (`JC-804B`) black adhesive in the rear blue cavity around the 3-pin connector behind the green PCB, leaving the black optical U-slot open. Reconnecting (`#297-298`, lights on) returned to `1,542-1,543 mV` (pre-seal `1,535-1,537 mV`). The `-10.67 mV` post-seal shift reflects negative temperature drift (`r = -0.761` to `-0.821`, `-8.11` to `-12.09 mV/°C`) plus `~10-14 mV` room lights (`#391` drop to `1,500-1,506 mV` overnight; `#489-498` morning rise to `1,514-1,525 mV`). An unverified glitch at `#410` hit all three analog channels (`TDS +17`, `Turb -101`, `pH -12 mV`); without `#410`, post-seal `SD(diff)` is `2.01` vs `1.72 mV` pre-seal.
- **`TDS` steps (`Seg 3`):** Net change `+43 mV` (`205 -> 248 mV`) across `5` jumps: `2` drops (`#213: -15`, `#388: -17 mV`, both listed without guessing which was the `1` unlogged top-up) and `3` handling jumps (`#271: +19`, `#283: -23`, `#289: +18 mV`). Four quiet stretches rose at `+33.03` (`#4-212`, `R²=0.89`), `+7.57` (`#213-270`), `+53.61` (`#297-387`, `R²=0.93`), and `+14.09 mV/day` (`#388-670` ex `#410`, `R²=0.71`).
- **`pH` noise and open-lid offset:** `pH` ramps `+67` to `+110 mV` across `#1-4` on boot; steady step noise (`#16+`) is `SD(diff) = 5.63 mV` (`6.32 mV` Seg 3, spikes to `+99/-85 mV` at `#645`, `~3x` noisier than `TDS`/`Turb`). `t_air - t_water` averaged `+1.75 ± 0.41 °C` with an open lid; the `+4.00 °C` peak (`#280-281`) was water cooling to `26.75 °C` during sealing, not box overheating.
- **`48.7 h` calm `RLS 5x5` check (`0` storms):** `140 B` `float32` filter (`λ=0.99`, `24 h` warmup) gave `0` `NaN`/`Inf`, `f32`-vs-`f64` diff `<= 5.7e-5 hPa`, `RMSE = 0.2393 hPa` (`0.2542` cold Seg 3), and `95.53%` `S2` suppression, but fired `2` lag alerts (`7.01%` duty) at `0.55 hPa`. Adding `+4 B` Dual-EWMA high-pass (`α_slow=0.04`) peaked at `0.399 hPa` (`0` calm alerts), an **in-sample calm-only observation** unvalidated on real storms.

## Re-Run

```bash
py scripts/analyze_tapwater_72h.py
py scripts/plot_tapwater_72h.py
```
