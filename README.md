# OrcaFEM Lite (estimator v1.1)

Single-file OrcaSlicer plugins (6 platforms) around one pure model, `model.py`. **Uncalibrated physics-based estimator, not FEM.**
Use it to rank options (nozzle temp, fan, chamber, infill) and to flag risk, not to certify a part.

Build: `python3 build.py [outdir]` -> `plugins/orcafem_plugin_<arch>.py` + zip. Tests: `python3 test_model.py && python3 test_plugin.py`.

## Model
- **Z weld**: one strand cools as a lumped body (tau = rho*c*V/A / h, h = 12 + 0.45*fan%). Time above the weld threshold `tw`
  feeds a healing law eta = 0.9*(t/12 s)^0.25. Hotter nozzle, enclosure, less fan, thicker layer -> better bond; PC/ASA/ABS need the chamber.
- **Strength**: XY = bulk printed value; Z = XY * eta (fibre filled capped at 0.4). Section = walls/skins + infill^n (n=1). Per object, mesh volume when available.
- **Warp**: eps = alpha*(Tb - T_env_eff); lift = 0.67*eps*L^2/h with thick-plate and large-deflection corrections, fitted to CalculiX layer-activation sweeps (`ref/`). It is the corner lift of a part NOT held by the bed (upper bound). Full part height h, not a saturating one.
- `beam_response()`: EI, yield force, deflection of a shell+infill beam (cantilever / 3-point), aligned to CalculiX (~1 %, hollow ~13 %).
- Outputs carry an uncertainty factor until calibrated (strength x/÷1.6, warp x/÷1.5: the CalculiX alignment covers the mechanics, not the thermal inputs or adhesion).

## Calibrate (this is what makes the numbers real)
Print 3 coupons per material in XY and Z, break them, then in the script-capability config set
`k_strength` (XY strength ratio measured/predicted), `k_z_bond` (Z/XY measured vs predicted), `k_warp` (measured lift/predicted on a 100 mm plate).
Constants in `POLYMER_DB`, `T_REF`, `Z_VOID`, `WARP_K` are literature-order guesses until then.

## Known limits
Ignores stress concentrations, infill pattern, layer time/reheating, moisture, part cooling gradients. G-code stamp uses the extruding bounding box (no mesh volume).

## CalculiX alignment (`ref/`, needs `ccx`, numpy)
`python3 ref/tension_check.py` (pipeline vs closed form), `python3 ref/test_ref.py` (layer activation vs Timoshenko bimorph, 2 %),
`python3 ref/test_align.py` (estimator vs CalculiX: bending, warp law over `sweep_warp.jsonl`).
Reference model: hex C3D8I, `*MODEL CHANGE` layer activation (needs `*STEP, NLGEOM`; `*ELSET, GENERATE` crashes ccx 2.21 with it).
Bed adhesion (`gc_bed_jm2`, off by default). Energy-release model: the part is bonded at the centre and debonds corner-first while the energy
release rate G = -dU/dA (fixed eigenstrain) exceeds the adhesion energy Gc. CalculiX gives G/G0 (G0 = E*h*eps^2) over debonded area for L/h = 5, 6, 10, 20
(`ref/sweep_debond.py`): a corner peak (1.8-3.3, mesh-singular) then a plateau of 1.1-1.4 until ~90 % of the area is released. Consequence: warping is
nearly all-or-nothing around Gc ~ 1.1-1.3 G0, so Gc matters more than any geometry factor. The table checks out of sample (L/h = 15: G within 0.10, lift
fraction within 0.04) and the plateau agrees between n=12 and n=16 meshes. Set `gc_bed_jm2` (J/m^2) from a coupon: lift a 100 mm plate, then
solve Gc so the model reproduces the measured corner lift. Assumptions: corner-first diamond debond path, released nodes slide in xy but stay
supported until the end, no creep/peel rate effects, L/h clamped to 5..20.
OrcaSlicer cross-check (`ref/orca_crosscheck.py`): Orca's per-material `thermal_length` (MaterialType.cpp) ranks with our debond drive G0 = E*h*eps^2 (Spearman +0.71, 7 materials; only +0.53 against strain alone, the gap is TPU's low E) and its auto-brim width ranks with our corner lift (+0.4..0.6, best near Gc ~ 50 J/m^2). Orca's values are round-number heuristics, so this checks order only. Note G0 is 15-1000 J/m^2 here, so a Gc of a few J/m^2 debonds everything.

## Service loads (`service_response`)
Finished part at temperature: deflection under a tip/centre load with E(T) and creep, utilisation against sigma_y(T), thermal bow for a through-depth
gradient (alpha*grad*L^2/2d), and the force/stress if both ends are held while heating. CalculiX checks the mechanics (held-end force within 2 %, thermal
bow within 3 % for shell + infill sections, ref/service_ref.py). It cannot check the material laws: E(T) is a logistic drop at Tg with a floor, strength follows
E^0.7, creep is E(t) = E(T)*(t/1 h)^-n with n growing toward Tg. All DEDOTTO: measure E and the 1 h / 100 h deflection at the service temperature on
a coupon and scale with `k_creep`. Not covered: local stress concentrations, buckling, anisotropy of infill pattern, humidity (PA), plugin UI (API only).

## License

GNU AGPL-3.0-or-later. See [LICENSE](LICENSE).
