# GADGET-4 with AREPO's moving mesh: working notes

This fork ports AREPO's moving Voronoi-mesh hydrodynamics into GADGET-4 as a compile-time
alternative to SPH. Read these three files at the start of every session:

1. this file (stable rules and commands)
2. `TODO_proposed.md` (plan, milestones, progress log at the end)
3. `documentation/moving_mesh_design.md` (design; decisions and deviations from AREPO)

## Rules

- Work on branch `moving-mesh`. **Never commit to `master`**; a GitHub Action merges upstream into it nightly.
- AREPO reference source: `/home/weiguang/github/arepo` (public version, commit `351aa81`). Read-only.
  Do not use any other AREPO variant on this machine (e.g. `~/github/arepo-TNG`).
- One milestone per session. A milestone's gate must pass before the next one starts.
- Keep edits to existing GADGET-4 files minimal and behind `#ifdef VORONOI`. New code goes into
  `src/mesh/` and `src/hydro/`. With the switch off, output must equal the SPH baseline bit for bit.
- `VORONOI` and SPH exclude each other: with `VORONOI`, no SPH density/force code is compiled.
  Quantities that exist in both keep their SPH names; physics modules use accessors (design, section 13.1).
- Not ported (user decisions): reflective/inflow boundaries (`REFLECTIVE_X/Y/Z`), AREPO's star-formation
  examples as tests. Tests use adiabatic gas only; MHD is milestone M11b, with AREPO's `alfven_wave_1d` and
  `current_sheet_2d` as gates (decision 31).
- Ported files keep AREPO's GPLv3 header and name their AREPO source file and commit.
  Keep AREPO's function names.
- GADGET-4 conventions: classes holding an MPI communicator (never `MPI_COMM_WORLD`),
  `Mem.mymalloc*`, `Terminate()`, `mpi_printf()`, `TIMER_START/STOP`, `.clang-format`.
- Never loosen a tolerance, edit a checker or change reference outputs to make a test pass. Ask.
- Ask when a physics or algorithm choice is ambiguous. Log every intentional deviation from AREPO
  in the design document (section 16).
- Commit only states that build with plain `make` (never `make build`, which skips the checks).
- `.gitignore` ignores `*.sh` and `*.hdf5`: `git add -f` new `examples/*/Config.sh`; write test
  drivers in Python; never commit HDF5 files.
- Update documentation with every milestone: `documentation/04_config-options.md` and
  `05_parameterfile.md` (the build enforces them), mirrored into `docs/`.

## Build

`Makefile.systype` (git-ignored) selects the system. On this machine it contains:

    SYSTYPE="Ubuntu"

Build an example (there is no `python` on this machine, only `python3`):

    make -j 8 PYTHON=python3 DIR=examples/G2-gassphere

`make` fails unless
- the first `#include` of every source file is `gadgetconfig.h`,
- every macro used in code is listed in `Template-Config.sh` or `defines_extra`,
- every option in `Template-Config.sh` is documented in `documentation/04_config-options.md`,
- every `add_param` parameter is documented in `documentation/05_parameterfile.md`.

`constants.h` stops the build for mesh options whose code is not ported yet. Take an option off that
list in the milestone that ports it. `clang-format` is not installed on this machine: format by hand
in the style of `.clang-format`.

Mesh builds need `VORONOI`, `PERIODIC` and `DOUBLEPRECISION=1` in `Config.sh`. For a build outside the
examples, `DIR` may be any directory that holds a `Config.sh` (the build goes to `DIR/build`).

## Reference data (outside the repository): `~/mm-reference/`

| Path | Content |
|------|---------|
| `arepo-351aa81/arepo/` | clone of AREPO with `Makefile.systype` and NumPy-2 fixes in `examples/*/*.py` |
| `arepo-351aa81/arepo/run/examples/<test>/` | AREPO reference run of each example (snapshots, logs) |
| `arepo-351aa81/results.json` | pass/fail and timings of the AREPO reference runs |
| `run_arepo_examples.py` | driver: `create.py` → `make` → run → `check.py` for AREPO; `--check-only` re-checks |
| `extra-examples/<test>/` | tests that AREPO does not ship, same layout; the driver finds them (`cosmo_zoom_adiabatic_3d`: full run (z = 50 to 0) made by the user on a server with 32 ranks per code; its outputs and logs are in `m12/zoomfull/{g4,arepo}/` (they replaced the snapshots of the first part, which ran here to z = 20 on 6 ranks), the analysis in `m12/zoomfull/analysis_z0/` (design document, 30.5); create.py's default ICs do not exist, use `ZOOM_ICS=ics_zoom_l8` or `ics_zoom_l9`; run without the high-resolution PM grid in both codes (decision 40: GADGET-4 refuses `PLACEHIGHRESREGION` when the region spans 1/8 of the box or more, here 0.21; the grid is tested with ICs made by `examples/cosmo_zoom_adiabatic_3d/make_region_ics.py`, runs in `m12/zoomhr/`); `shocktube_double_1d`: M3 replacement test; `sedov_3d`: M5 replacement test; `evrard_3d`, `polytrope_3d`: M6; `sedov_refine_3d`: M7; `zeldovich_3d`: M8; `scalar_advection_2d`, `scalar_refine_3d`: M9; `cooling_box_3d`, `sfr_box_3d`: M9, SPH against mesh within GADGET-4, run with their own `run.py`; `evrard_open_3d`: M9, open gravity; `cosmo_box_adiabatic_3d`: M10, FoF/SUBFIND against AREPO, with AREPO's 6-rank run in `arepo-351aa81/arepo/run/scatter/` as the scatter reference (comparisons use AREPO with `RCUT=7`: `run/variants/<test>_rcut7`, `run/scatter/cosmo_box_adiabatic_3d_rcut7_np6`, and `run/variants/cosmo_box_adiabatic_3d_rcut7_rand` with AREPO's random shift), plus `compare_fields.py` (power spectra, density distributions, images, mass functions; after M12); `lightcone_3d`, `mergertree_box_3d`: M10, mesh against SPH (and dark matter only), run with their own `run.py`; `sedov_highres_3d`: M11, `REFINEMENT_HIGH_RES_GAS`; MHD (M11b) uses AREPO's `alfven_wave_1d` and `current_sheet_2d`, with AREPO's 8-rank run of the latter in `arepo-351aa81/arepo/run/scatter/` as the scatter reference) |
| `gadget4-runs/<test>/` | GADGET-4 runs of the tests (`run_gadget4_examples.py`), with `results.json` |
| `m12/box128/` | 2 x 128^3 cosmological box (12.5 Mpc/h), GADGET-4 against AREPO (design document, 30.7): ICs (`icgen/`, `create_box128.py`), `g4/`, `arepo/`, server package `server_box128.tar.gz`, the user's full server run in `server_runs/` (its `ics.hdf5` links are broken: use `g4/ics.hdf5`), first-step analysis in `analysis_local/`, full-run analysis in `analysis_server/` (+ `verify_*`), force tests restarted at z = 31/15 in `forcetest/` (GADGET-4 binary with `OUTPUT_ACCELERATION` in `forcetest/g4build/`), floor check in `floorheat/` |
| `m13/` | M13 (connectivity repair): baseline of commit `1c3e4d5` (`src_pre/`, runs `pre/` and `gadget4-runs/<test>_pre13*`), drivers `variant.py` (rerun a run directory with extra options, check, compare) and `batch.py`, runs and `results.jsonl` in `runs/`, `stage3.py`/`stage3.out`, timing pairs `timepair.py` and `timing/`; the test drivers accept `G4_SOURCE` (another source tree) and, for `lightcone_3d`/`mergertree_box_3d`, `G4_CONFIG_ADD` (extra options of the mesh run) |
| `music-src/` | MUSIC and the zoom ICs made with it by the user (the AI may not compile or run MUSIC) |
| `gadget4-example-ics/` | IC package of the GADGET-4 examples |
| `compare_snapshots.py` | compares two snapshot directories dataset by dataset, matched by particle ID |
| `gadget4-sph-baseline/G2-gassphere/output_A` | SPH regression baseline (4 MPI ranks) |
| `local/tex/` | TeX files the checkers' plots need (`type1cm.sty`, `type1ec.sty`, cm-super fonts); the driver sets `TEXMFHOME` etc. |
| `local/bin/python` | link to `python3`, put first in `PATH` by the driver |
| `local/healpix-prefix/` | chealpix and cfitsio (Ubuntu packages unpacked with `dpkg -x`) for light-cone builds: `make HEALPIX_DIR=$HOME/mm-reference/local/healpix-prefix ...` |

## Tests

AREPO reference suite (each `check.py` writes its plots to `<run directory>/plots/`; `--no-plots` turns them off):

    python3 ~/mm-reference/run_arepo_examples.py [test ...]
    python3 ~/mm-reference/run_arepo_examples.py --check-only

GADGET-4 mesh tests (same logic, AREPO's checkers; run directories and `results.json` in `~/mm-reference/gadget4-runs/`).
Settings come from `examples/<test>/` if present, else AREPO's are translated with `tools/arepo_to_gadget4.py`:

    python3 ~/mm-reference/run_gadget4_examples.py [--no-plots] [--ncells N] [--tag T --config-add OPT ...] [test ...]
    python3 ~/mm-reference/run_gadget4_examples.py --ic-from <AREPO run dir> <test>   # on AREPO's ICs (yee_2d, gresho_2d: create.py is random)
    python3 ~/mm-reference/run_variant_both.py <test> <tag> OPT [OPT ...]    # extra options in both codes, then compared
    python3 ~/mm-reference/compare_runs_l1.py <run dir A> <run dir B>         # L1 difference, snapshot by snapshot
    python3 ~/mm-reference/galilean_test.py <test> <vx> <vy> <vz> [--arepo]   # boosted against unboosted run
    python3 ~/mm-reference/restart_test.py <run dir> <ntask> <TimeLimitCPU>   # interrupted against uninterrupted run, bitwise

Side-by-side comparisons need identical output times: GADGET-4 rounds output times to multiples of the largest
power-of-two step <= MaxSizeTimestep (the translator warns). GADGET-4 returns 0 after a parameter-file error, so
check that a run reached its final time (the driver does).

SPH regression (must stay bitwise identical with the mesh switch off):

    make -j 8 PYTHON=python3 DIR=examples/G2-gassphere
    cd ~/mm-reference/gadget4-sph-baseline/G2-gassphere
    cp /home/weiguang/github/Gadget4/examples/G2-gassphere/Gadget4 . && rm -rf output
    mpiexec -np 4 ./Gadget4 param.txt > log_test.txt
    python3 ../../compare_snapshots.py output_A output      # expects "bitwise identical"

Limits: at most 30 minutes per test (`cosmo_box_star_formation_3d`: 1 hour, granted by the user; for `cosmo_zoom_adiabatic_3d` the user granted a few hours on 2026-12-05 for the first part of the full run, used; more needs the user's approval). The machine has 12 cores of three speeds (14 hardware threads);
use at most 8 MPI ranks for timing-critical runs (12 ranks were slower than 8 for the cosmological box).
AREPO's 1D mesh code runs on one MPI rank only.

Things that cost time before:
- Flows amplify round-off: `sedov_3d` differs by 3e-8 at the end between rank counts in AREPO itself. Compare early
  snapshots, or AREPO against AREPO, before suspecting a bug.
- AREPO's tree-based timestep walk can miss the limiting cell (design document, section 9); GADGET-4's is exact.
- Mesh arrays are movable `Mem` blocks: no fixed block may be allocated while one of them has to grow
  (`generic_comm` allocates fixed blocks).
- `mpiexec` logs start with lines of `btl_tcp` warnings; use `grep -a` on logs.
- AREPO with `SELFGRAVITY` shifts the box randomly and writes a wrong `CenterOfMass`: compare gravity runs with AREPO
  run as `run_variant_both.py --arepo-only <test> norand DO_NOT_RANDOMIZE_DOMAINCENTER`.
- `pkill -f "Gadget4 param.txt"` kills the shell that runs it (the pattern is in its command line): use `pkill -x Gadget4`.
- `RANDOMIZE_DOMAINCENTER` changes results far beyond round-off (new force errors at every decomposition): compare a shifted
  run with AREPO's shifted run (`run/variants/cosmo_box_adiabatic_3d_rcut7_rand`), not with the rank-count scatter.
- AREPO refuses a comoving run whose `TimeMax - TimeBegin` (in a, not ln a) is below `MaxSizeTimestep`: for short comoving
  comparisons keep `TimeMax` 1 in both codes (same time line), put the output on GADGET-4's power-of-two grid and stop the
  runs with a file `stop` in the output directory.
- Initial conditions on an exact lattice that stays a lattice make the Delaunay construction ten times slower
  (degenerate tests in GMP arithmetic): add random offsets of 1e-3 cell sizes.
