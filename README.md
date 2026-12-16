# Chicago Office HVAC Load & Transient Thermal Simulation (MATLAB)

Design-day heating and cooling loads for a 4,800 ft² single-story office in Chicago, plus a
minute-by-minute transient thermal model to study what a steady-state load calculation misses.

**Run:** open `hvac_office_model.m` in MATLAB or MATLAB Online and press Run. Figures and
`results.txt` are written to `outputs/`. All inputs are at the top of the script (IP units).

## What it does
1. **Design loads (steady state), component by component**, the way a load-calculation sheet works:
   envelope conduction (sol-air temperatures for walls and roof), window solar gain from a clear-sky
   solar model, infiltration, ASHRAE 62.1 ventilation air, people/lights/equipment, and latent
   loads from psychrometrics. Cooling is evaluated hour by hour on a 0.4% design day (92 °F DB /
   75 °F MCWB, Chicago O'Hare) to find the peak hour. Heating uses -10 °F.
2. **Transient two-node model** (indoor air + building thermal mass), stepped every minute, with
   occupancy schedules, outdoor-air dampers that close when unoccupied, and a thermostat with
   capacity-limited equipment.
3. **Night setback and optimal start:** how early warm-up has to begin on the coldest morning for
   different equipment sizes, and what the setback actually saves.
4. **Cold-climate heat pump sizing:** capacity vs. building load, balance point, and backup heat.

## Results
| Result | Value |
|---|---|
| Heating design load (-10 °F) | 106,714 Btu/h (22.2 Btu/h·ft²) |
| Cooling design load (peak 2 pm) | 125,699 Btu/h = 10.47 tons (458 ft²/ton), SHR 0.82 |
| Outdoor humidity at 92/75 °F | 106.3 gr/lb (published O'Hare value: 106) |
| Transient vs. steady-state sensible peak | 93,042 vs. 103,193 Btu/h (9.8% lower, thermal mass) |
| Setback warm-up start at 1.00 / 1.25 / 1.50x capacity | 1:30 / 3:15 / 4:45 am; saves 2.9 / 3.5 / 4.3% |
| Heat pump sized to cooling load | balance point 4.5 °F, 9.9 kW backup at -10 °F |

These numbers come from the MATLAB run (`outputs/results.txt`) and match an independent Python
implementation of the same equations (`reference/hvac_ref.py`).

## Key findings
- **Ventilation is the biggest heating load (33%)**: at -10 °F, conditioning ASHRAE 62.1 outdoor
  air costs more than the whole envelope's walls and roof combined. Energy recovery ventilation is
  the obvious next step to study.
- **Night setback barely pays on the design day** because the building's thermal mass cools
  overnight and has to be reheated; with equipment sized exactly to the design load, warm-up must
  start 5.5 hours before occupancy.
- **A heat pump sized for cooling covers heating down to about 4.5 °F**; below that it needs
  roughly 10 kW of backup heat, a common sizing decision for Chicago electrification projects.

## Figures
![Design loads](outputs/design_loads.png)
![Summer design day](outputs/summer_design_day.png)
![Winter setback and optimal start](outputs/winter_setback_recovery.png)
![Heat pump balance point](outputs/heat_pump_balance_point.png)

## Assumptions and limitations
- Envelope U-values, SHGC, internal loads, thermal mass, the 18 °F daily range and the heat pump
  performance curve are typical assumed values, not from a specific building or product.
- Simplified clear-sky solar model (Meinel), July 21; no shading, no slab-on-grade or ground losses.
- Steady-state cooling uses sol-air temperatures without conduction time lag (conservative); the
  transient model captures the lag through the lumped mass node.
- A design-day study, not an annual energy simulation.
