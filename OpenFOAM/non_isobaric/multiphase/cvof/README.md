# cvof: compressible VoF + conjugate wall cases built from the Euler–Euler cases

Solver: `OpenFOAM/solvers/chtMultiRegionCompressibleInterFoam` (OpenFOAM v2506). Two regions:
- `cryogen`: compressible two-phase VoF with interfacial phase change;
- `solid`: the steel wall, coupled by conjugate heat transfer.

The same solver and numerics were validated against Seo & Jeong (2010) LN₂, in Felipe's
Applied Energy paper.

## Contents

| path | what |
|---|---|
| `build_cvof_from_ee.py` | E-E case → VoF case. It takes the geometry, mesh (scalable), fluid and wall properties, Antoine curve, U_ext per patch, T_air, initial p, T and z_int from E-E, and the numerics from `template/` |
| `template/` | validated VoF dictionaries (Seo production model P1R, numerics only; the case numbers are overwritten by the converter) |
| `tools/gate.py` | pseudo-steady criterion on the vented leg (energy budget + < 1 % in 60 s) |
| `tools/close_valve.py` | vented → sealed at the latest time, without touching the mesh |
| `tools/wall_cp_scale.py` | initialisation strategy 4.3: wall c_p × f, then restore |
| `tools/mass_check.py` | total-mass drift (VoF: inventory; E-E: fields), pass < 0.1 % |
| `paper/` | figures, numbers and tables of the interface-H2 paper (`make_paper_assets.py`) |
| `cases/` | runs. Only the dictionaries are committed; results are ignored by `.gitignore` |

## Building a case

```bash
python3 build_cvof_from_ee.py ../Kang/tank_h2/LF_95_n3_H2 cases/H2_LF95_vent --mesh-scale 0.5 --vent 0.1 --end 600
python3 build_cvof_from_ee.py ../Kang/tank_h2/LF_95_n3_H2 cases/H2_LF95_sealed --mesh-scale 0.5
cd cases/H2_LF95_vent && nohup ./run_local.sh > log.run 2>&1 &   # OpenFOAM v2506 sourced first
```

Each case gets `run_local.sh`, a plain bash run on your own computer. It uses the OpenFOAM v2506
environment already loaded in your shell (for example
`source /usr/lib/openfoam/openfoam2506/etc/bashrc`) and the solver compiled with `wmake` in
`$FOAM_USER_APPBIN`. It does the pre-processing once (blockMesh, topoSet, splitMeshRegions,
setFields, setExprFields, decomposePar, each with its `log.*`), then runs `mpirun -np N` (`--np N`;
serial when N = 1). Run it again to continue from the last write. Use `--np` ≤ your physical
cores. `submit.sh` is the same run as a batch-queue job script (`--hours` sets its wall limit).

`--vent R` opens a vent of radius R in the roof, by moving the start of `topwallCellSet` to r = R.
The `top` patch of the fluid then becomes an outlet at p₀ (`prghPressure`). The case is isobaric,
and `close_valve.py` turns it into a sealed case later on the same mesh. `--vent 0` (the default)
is sealed from t = 0, exactly like the E-E case.

## What the converter keeps from E-E, and what it changes on purpose

| item | E-E | VoF | why |
|---|---|---|---|
| mesh | blockMesh multi-grading | same file, counts × scale | grading segments stay on the wall and interface lines |
| liquid thermo | icoPolynomial ρ(T), constant c_p, μ, k | **same file** | like-for-like |
| vapour thermo | perfectGas, hConst | **same file**, `dpdt yes` | compression work belongs to the compressible phase |
| saturation | Antoine A, B, C | **same coefficients** | like-for-like |
| wall, U_ext, T_air | codedMixed per patch | template's codedMixed with the E-E U_ext | same external resistance |
| interfacial transfer | calibrated dispersed-phase closures | Fourier conduction limit, no fitted coefficient | the comparison the thesis is about |
| surface tension | (model-dependent) | σ = 0 | Bo ~ 1e6–1e7 |
| p_rgh solver | E-E settings | tolerance 1e-11, maxIter 200, 4 correctors, 1 non-orthogonal corrector | mass conservation (Kang trap 24) |

## Cost (measured, 2026-10-15 and 2026-10-19)

Measured on a compute server and given in core-hours (ranks × wall hours). On your own computer,
wall hours ≈ core-h ÷ ranks, if its cores are about as fast; measure your own rate on the first
short run (`tools/tutorial_check.py` prints it).

Smoke test: LH₂ LF 0.95, mesh × 0.25 (24.6k cells), 8 ranks, sealed, isothermal start.
- With maxDeltaT 0.02 s, a gravity wave grows at the interface at 3.8 s (trap 36), and dt then
  stays at ~2 ms (0.4 core-h per simulated second).
- With the gravity-wave cap that the converter now writes (maxDeltaT = 0.75 √(dz_min/g), 4.8 ms at
  ×0.25), the run is clean (`cases/CL1_dt005`): max |u| 0.7 mm/s at 9 s, mass drift 5e-8,
  **~0.05 core-h per simulated second**.

Each refinement multiplies the cell count by 4, while the dt cap shrinks only by √2, so the cost
grows ~5.7× per refinement:

| scale | cells | maxDeltaT | estimated core-h per simulated s | 600 s |
|---|---|---|---|---|
| 0.25 | 25k | 4.8 ms | 0.05 | ~30 |
| 0.5 | 98k | 3.4 ms | ~0.3 | ~170 |
| 1.0 (E-E mesh) | 393k | 2.4 ms | ~1.6 | ~1,000 |

These assume dt stays at the cap. Once convection develops, the Courant number may set dt instead.
Re-measure on the first production run before you plan the campaign.
