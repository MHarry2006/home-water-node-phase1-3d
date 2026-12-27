# Bao Cao Cham Test Ban 72 Gio — Pha 1 (`72h Bench Grader`)

- **Ket luan chung (`Overall Verdict`):** **`FAIL`**
- **Node SD CSV:** `phase1_node1_tapwater_72h_20261221_20261224.csv` (670 dong hop le)

| Trang thai | Hang muc | Chi tiet ky thuat | Tom tat tieng Viet |
| :---: | :--- | :--- | :--- |
| **PASS** | Node SD CSV integrity | 884 valid rows, 0 malformed rows (repeated headers=0). | File Node SD dung dinh dang (884 dong hop le, 0 dong loi). |
| **PASS** | SD historical epoch scoping | Excluded 2 older SD boot epoch(s) predating the active Gateway session (pass --include-prior-sd-epochs to force whole-SD). | Da tu dong bo qua 2 dot log cu tren the SD truoc phien Gateway hien tai. |
| **FAIL** | Test duration coverage | Node active=55.59h / target 72.0h (77.2%, pkts=670 ~77.5%). [gw_uptime=0.00h, pc_wall=0.00h, dead_downtime=0.00h] | Thoi luong Bo 1 hoat dong thuc: 55.59/72.0 gio (77.2% muc tieu, 670 goi; mat ket noi/chet may ~0.00h). |
| **PASS** | Startup burst cadence (3x ~5s) | Startup burst (~5s) verified across 1 epoch(s): [5, 5] s. | 3 goi khoi dong dau cach ~5s dat chuan ([5, 5] s). |
| **PASS** | Steady cadence (~300s) | n=667, median=300.0s, mean=300.0s, min=300s, max=301s, out_of_tol=0 (0.00%) | Nhip do on dinh trung vi 300.0s (muc tieu 300s), lech nhip 0/667 lan (0.00%). |
| **PASS** | Large time / sequence gaps | Node stall gaps (> 450s)=0 (max=0s); inter-epoch dead gaps=0 (max=0s); seq skip events=0 (max streak=0 pkts); PC/GW gaps=0 (max=0s). | Khoang trong lon: treo chu ky=0 (max 0s), chet may giua cac lan reboot=0 (max 0s), nhay seq=0 lan (dai nhat 0 goi). |
| **PASS** | Node reboots / backward seq | Node backward-seq reboots=0 (SD=0, GW=N/A); Gateway reboots=0. | So lan Bo 1 tu khoi dong lai (tut seq/WDT): 0 lan; Bo 2 Gateway reset: 0 lan. |
| **PASS** | Duplicate seq check | Duplicate seq count=0 (0.00%). | Goi trung lap seq: 0 goi (0.00%). |
| **PASS** | Node SD-only TX & SD sequence continuity | SD unique packets=670, intra_skips=0, lora_ok=1 rate=100.00% (670/670). Provide --gw to verify true over-the-air Gateway PDR%. | The SD co 670 goi, thieu seq noi bo=0, ty le TX bao OK=100.00%. Can them file Gateway (--gw) de biet PDR thu that. |
| **WARN** | Digital sensor: t_water_c | min=26.75, med=29.00, max=30.19 C; NA=0/670; max_const_run=14. Issues: flat reading for 14 consecutive samples | Cam bien t_water_c co van de (flat reading for 14 consecutive samples). |
| **PASS** | Digital sensor: t_air_c | min=29.42, med=30.73, max=32.07 C; NA=0/670; max_const_run=3. | Cam bien t_air_c: min=29.42, med=30.73, max=32.07 C. |
| **PASS** | Digital sensor: rh_pct | min=29.10, med=42.75, max=54.00 %; NA=0/670; max_const_run=3. | Cam bien rh_pct: min=29.10, med=42.75, max=54.00 %. |
| **PASS** | Digital sensor: p_hpa | min=998.90, med=1002.10, max=1004.70 hPa; NA=0/670; max_const_run=10. | Cam bien p_hpa: min=998.90, med=1002.10, max=1004.70 hPa. |
| **PASS** | ADC sensor: tds_mV (SMT3251) | min=201, med=235, max=252 mV; max_const_run=9. | Cam bien TDS (mV): trung vi 235 mV. |
| **FAIL** | ADC sensor: turb_adc_mV (MJKDZ <2500 mV) | min=142, med=1520, max=1543 mV; max_const_run=26. Issues: transient low turbidity <800 mV (26x); frozen/stuck for 26 samples | Cam bien do duc (GPIO34) CANH BAO/LOI: transient low turbidity <800 mV (26x); frozen/stuck for 26 samples. |
| **WARN** | ADC sensor: ph_adc_mV (PH-4502C & ground-loop) | min=1395, med=1520, max=1628 mV, drift=20.5 mV, std=18.9 mV, max_const_run=7. Issues: drift/ground-loop risk with active TDS (drift=20.5mV, range=233mV, r=0.30) — Pha 1 has NO isolation relay: NEVER submerge pH & TDS in same cup! | Kenh pH (GPIO39): trung vi 1520 mV, troi 20.5 mV. Chu y: drift/ground-loop risk with active TDS (drift=20.5mV, range=233mV, r=0.30) — Pha 1 has NO isolation relay: NEVER submerge pH & TDS in same cup!. |
| **WARN** | Battery consistency (bat_adc_mV vs bat_V) | 1S 18650 connected (0.28..0.28 V); formula mismatches=0. Issues: battery discharged below 3.0 V (min=0.28 V); bat_adc_mV identical for 670 samples | Pin CN3791: 1S 18650 connected (0.28..0.28 V). Canh bao/Loi: battery discharged below 3.0 V (min=0.28 V); bat_adc_mV identical for 670 samples. |
