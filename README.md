# home-water-node-3d

Interactive **Lite 3D hardware viewer** for a **home/bench water-monitoring simulation** powered via a **5 V power bank or laptop USB port** (ABS sensor node enclosure + LoRa `433.92 MHz` gateway + 4-probe separate-cup layout + proposed outdoor mounting preview).

> Built as a **single self-contained `index.html`** (`406,754` bytes, `~397 KiB` / `407 kB`; zero external CDN or library dependencies) using lightweight WebGL 1.0 with automatic Canvas 2D fallback so it opens smoothly on both desktop and mobile browsers. The interactive UI inside `index.html` is in English.

## Features

- **5 Interactive Views**
  1. `System Overview` — full home/bench simulation setup
  2. `Open ABS Box (Board 1)` — ABS enclosure lid open with ESP32, LoRa Ra-02, MicroSD, CN3791, and 1S 18650 layout
  3. `Board 2 Gateway` — LoRa receiver board close-up
  4. `4 Probes & Separate Cups` — 4 water probes (pH in its own cup; DS18B20, TDS, and sealed-cap MJKDZ Turbidity in the second cup)
  5. `Proposed Outdoor Layout` — outdoor canal-mounting concept with interactive tide slider (`LLW -24 cm` to `HHW +10 cm`)
- **8 Interactive Controls**: Exploded view (`Exploded`), Cutaway / X-Ray, 1S 18650 battery toggle (`1S 18650 Cell`, off by default), **`3 Design Notes`**, Labels, Auto-Rotate, light/dark theme toggle (`Theme: Dark` / `Theme: Light`), and Reset View (plus a collapsible `Controls` toggle on narrow mobile screens).
- **Click/Hover Inspector**: English part descriptions, key dimensions, GPIO assignments, and practical setup reminders.

## How to View

- **Locally**: Download `index.html` and open it directly in any modern browser (no server or build step needed).
- **GitHub Pages (optional, when switched to Public)**: Enable `Settings -> Pages -> Deploy from a branch (main / root)`.

## Design Notes & Hardware Reminders

- **Note #1 — Bench power & planned battery-powered revision (`CN3791` / `GPIO 36`)**: On this home/bench simulation, the `ESP32` is powered from a **5 V power bank or laptop USB port** (or `KF2`). The `CN3791` MPPT board **charges** the single `1S 18650` cell from the 6 V solar panel (`PV IN -> BAT`), while the red/black pair wired to `KF1` (`GPIO 36`) is **voltage-sense only** and does not power the `ESP32`. A dedicated battery-powered revision is planned where the charger directly powers the `ESP32`.
- **Note #2 — `pH` & `TDS` separate-cup reminder**: No isolation relay is needed right now because `pH` and `TDS` are measured in **separate cups** on the bench. As a simple reminder, keep them in separate cups to avoid ground-loop drift in stagnant water.
- **Note #3 — Turbidity probe (`MJKDZ`) top sealant cap**: The upper opening of the U-shaped turbidity probe is already capped/sealed with potting sealant (shown as a small matte-black rectangular block in the 3D model). Practical reminder for similar probes: apply epoxy/silicone potting over the top opening, add heat-shrink over the cable joint, keep the upper cap above the waterline, route a drip loop, and check periodically for moisture.
- **`BME280` placement & `JP5` rail**: `BME280` is kept loosely inside the enclosure to avoid outdoor oxidation/corrosion, trading off possible minor self-heating. If placed outdoors, use a breathable protective housing, and verify that the module has an onboard `3.3 V` LDO regulator before powering it from `JP5` (`+5 V` in the schematic).
- **Battery warning (`1S` only)**: Never wire `2S` (two 18650 cells in series, `~8.4 V`) into `CN3791` or `ESP32`.
- **Single power source**: Never power `Micro-USB` and `KF2 (+5 V)` simultaneously.
- **RF safety**: Attach the Gateway's external `SMA` antenna before powering on.

## Status & License

Unpublished prototype visualization — **all rights reserved** until public release (no reuse or redistribution license is granted yet).
