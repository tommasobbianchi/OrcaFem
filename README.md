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
Open: bed adhesion. With a fully bonded bed the total peel force is mesh-stable (~33 kN for 100x100x10 mm, eps 7.2e-3) but concentrated at
the corners at tens of MPa, so real parts debond progressively: needs a cohesive/energy-release model and measured adhesion energy (coupons).
Also open: E(T) near Tg, creep, infill-pattern anisotropy, the T_env_eff bed heuristic (thermal input, not checkable in CalculiX).
The warp law is fitted in-sample on 14 converged cases (L 50-200 mm, h 5-40 mm); thin bonded plates did not converge (snap-through).

## License

GNU AGPL-3.0-or-later. See [LICENSE](LICENSE).
