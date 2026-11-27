# GADGET-4 configuration translated from arepo_settings/Config.sh by tools/arepo_to_gadget4.py

VORONOI                                  # moving-mesh hydrodynamics (added by arepo_to_gadget4.py)
PERIODIC                                 # periodic box (AREPO's default; required by VORONOI)
ONEDIMS                                  # 1d simulation
ONEDIMS_SPHERICAL                        # 1d spherically symmetric simulation
GAMMA=2                                  # Adiabatic index of gas
VORONOI_STATIC_MESH                      # static mesh
SELFGRAVITY                              # gravitational intraction between simulation particles/cells
FORCE_EQUAL_TIMESTEPS                    # variable but global timestep
DOUBLEPRECISION=1                        # Mode of double precision: not defined: single; 1: full double precision 2: mixed, 3: mixed, fewer single precisions; unless short of memory, use 1.
OUTPUT_IN_DOUBLEPRECISION                # snapshot files will be written in double precision
READ_MASS_AS_DENSITY_IN_INPUT            # Reads the mass field in the IC as density
OUTPUT_ACCELERATION                      # output gravitational acceleration
OUTPUT_PRESSURE_GRADIENT                 # output pressure gradient
