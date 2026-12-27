# home-water-node-3d

Interactive Lite 3D hardware viewer for a home/bench water-monitoring simulation powered via a 5 V power bank or laptop USB port (ABS sensor node enclosure + LoRa 433.92 MHz gateway + 4-probe separate-cup layout + proposed outdoor mounting preview).

Built as a single self-contained `index.html` (406,754 bytes, ~397 KiB / 407 kB; zero external CDN or library dependencies) using lightweight WebGL 1.0 with automatic Canvas 2D fallback so it opens smoothly on both desktop and mobile browsers. The interactive UI inside `index.html` is in English.

## Features

### 5 Interactive Views
- **System Overview** — full home/bench simulation setup
- **Open ABS Box (Board 1)** — ABS enclosure lid open with ESP32, LoRa Ra-02, MicroSD, CN3791, and 1S 18650 layout
- **Board 2 Gateway** — LoRa receiver board close-up
- **4 Probes & Separate Cups** — 4 water probes (pH in its own cup; DS18B20, TDS, and sealed-cap MJKDZ Turbidity in the second cup)
- **Proposed Outdoor Layout** — outdoor canal-mounting concept with interactive tide slider (LLW -24 cm to HHW +10 cm)

**8 Interactive Controls:** Exploded view (`Exploded`), Cutaway / X-Ray, 1S 18650 battery toggle (`1S 18650 Cell`, off by default), 3 Design Notes, Labels, Auto-Rotate, light/dark theme toggle (`Theme: Dark` / `Theme: Light`), and Reset View (plus a collapsible Controls toggle on narrow mobile screens).

**Click/Hover Inspector:** English part descriptions, key dimensions, GPIO assignments, and practical setup reminders.

## How to View
- **Locally:** Download `index.html` and open it directly in any modern browser (no server or build step needed).
- **GitHub Pages (optional, when switched to Public):** Enable `Settings -> Pages -> Deploy from a branch (main / root)`.

## Design Notes & Hardware Reminders
- **Note #1 — Bench power & planned battery-powered revision (CN3791 / GPIO 36):** On this home/bench simulation, the ESP32 is powered from a 5 V power bank or laptop USB port (or KF2). The CN3791 MPPT board charges the single 1S 18650 cell from the 6 V solar panel (`PV IN -> BAT`), while the red/black pair wired to KF1 (`GPIO 36`) is voltage-sense only and does not power the ESP32. A dedicated battery-powered revision is planned where the charger directly powers the ESP32.
- **Note #2 — pH & TDS separate-cup reminder:** No isolation relay is needed right now because pH and TDS are measured in separate cups on the bench. As a simple reminder, keep them in separate cups to avoid ground-loop drift in stagnant water.
- **Note #3 — Turbidity probe (MJKDZ) top sealant cap:** The upper opening of the U-shaped turbidity probe is already capped/sealed with potting sealant (shown as a small matte-black rectangular block in the 3D model). Practical reminder for similar probes: apply epoxy/silicone potting over the top opening, add heat-shrink over the cable joint, keep the upper cap above the waterline, route a drip loop, and check periodically for moisture.
- **BME280 placement & JP5 rail:** BME280 is kept loosely inside the enclosure to avoid outdoor oxidation/corrosion, trading off possible minor self-heating. If placed outdoors, use a breathable protective housing, and verify that the module has an onboard 3.3 V LDO regulator before powering it from JP5 (+5 V in the schematic).
- **Battery warning (1S only):** Never wire 2S (two 18650 cells in series, ~8.4 V) into CN3791 or ESP32.
- **Single power source:** Never power Micro-USB and KF2 (+5 V) simultaneously.
- **RF safety:** Attach the Gateway's external SMA antenna before powering on.

## Balcony 3D Scene

The balcony layout has its own standalone viewer in [`balcony/index.html`](balcony/index.html) (618,678 bytes, single offline HTML file using WebGL 1.0 with automatic Canvas 2D fallback and no external CDN). I kept it separate from the main `index.html` bench scene so readers can compare the indoor desk setup and the balcony test setup without crowding either viewer.

It includes 7 camera views, a Simulation vs. Real mode toggle to switch between the planned layout and the actual tested setup, and quick toggles for the enclosure lid, day/night lighting, and rain. You can open `balcony/index.html` directly in any modern browser offline, or visit `/balcony/` once GitHub Pages (`main / root`) is turned on.

## 72.93 h Indoor Tap-Water Test

Before moving anything outside, I ran the Phase 1 node indoors on unfiltered tap water in two separate open containers (keeping pH and TDS apart) across 3 planned power cycles. The board logged a reading every 5 minutes to the microSD card and sent the same packet over 433.92 MHz LoRa at <= +14 dBm so I could check stability and catch weak spots early.

- The raw microSD log is stored in [`phase1_node1_tapwater_72h_20261221_20261224.csv`](data/phase1_tapwater_72h/phase1_node1_tapwater_72h_20261221_20261224.csv) (52,988 bytes, 884 rows, with zero missing values).
- Total recorded runtime is 72.93 h across 3 segments (0.34 h, 17.00 h, and 55.59 h), with zero unexpected gaps over 320 s (867 intervals at 300 s, 8 at 301 s) and `lora_ok` equal to 884 / 884.
- Because this Phase 1 prototype is meant for early bench checking, the analog water probes are saved as raw uncalibrated mV values, and the board does not have a real-time clock (RTC) yet, so timestamps in the CSV track relative uptime rather than wall-clock time.
- If you want the full write-up, file checksum, and reproducible plots, check [`data/phase1_tapwater_72h/README.md`](data/phase1_tapwater_72h/README.md). That folder also holds the processed files ([`tapwater_72h_annotated.csv`](data/phase1_tapwater_72h/processed/tapwater_72h_annotated.csv), [`tapwater_72h_summary.json`](data/phase1_tapwater_72h/processed/tapwater_72h_summary.json)), grading summaries ([`grade_72h_full.md`](data/phase1_tapwater_72h/reports/grade_72h_full.md), [`grade_72h_seg3.md`](data/phase1_tapwater_72h/reports/grade_72h_seg3.md)), Python [`scripts/`](data/phase1_tapwater_72h/scripts/), and all four plots in [`figures/`](data/phase1_tapwater_72h/figures/).

![72.93 h tap-water timeline](data/phase1_tapwater_72h/figures/fig1_overview_72h_timeseries.png)

![Sampling cadence and bench summary](data/phase1_tapwater_72h/figures/fig4_timing_jitter_and_scorecard.png)

## Real Bench Photos

These 6 photos were taken indoors between Dec 21 and Dec 23, 2026 (camera EXIF and GPS metadata removed, leaving only the corner timestamp) so you can compare the real wiring, open ABS box, and two-container setup directly against the 3D viewer.

| Unboxing | Internal Wiring |
| :---: | :---: |
| ![Node box and gateway](photos/2026-12-21_18-33-33_indoor_node_box_and_gateway.jpg) | ![Internal wiring](photos/2026-12-22_21-50-20_indoor_node_box_top_down.jpg) |
| ABS box, gateway PCB, antenna, and sensor cables laid out before assembly. | ESP32, Ra-02, MicroSD, PH-4502C, CN3791, and empty 1S battery holder inside the box. |

| Upright Antenna | Separate Cut Bottles (pH vs TDS) |
| :---: | :---: |
| ![Upright 433 MHz antenna](photos/2026-12-22_21-50-25_indoor_node_box_upright_antenna.jpg) | ![Separate water containers](photos/2026-12-22_21-50-30_indoor_two_separate_water_cups.jpg) |
| External 433.92 MHz antenna mounted upright on the side of the enclosure. | Two separate cut plastic bottles keep pH and TDS isolated to avoid Phase 1 ground loops. |

| Bench Overhead | Turbidity Rear-Cavity Sealant |
| :---: | :---: |
| ![Bench overhead](photos/2026-12-22_21-50-35_indoor_bench_setup_overhead.jpg) | ![MJKDZ rear cavity potted with ZHANLIDA JC-804B](photos/2026-12-23_12-11-23_turbidity_u_slot_black_sealant.jpg) |
| Open ABS box, 6 V solar panel, and both tap-water containers during the indoor run. | Black ZHANLIDA (JC-804B) adhesive potted in the rear blue housing cavity around the 3-pin wire connector behind the green PCB, leaving the black optical U-slot open for water flow. |

## Status & License
Unpublished prototype visualization — all rights reserved until public release (no reuse or redistribution license is granted yet).
