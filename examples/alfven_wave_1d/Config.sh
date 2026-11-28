# GADGET-4 configuration translated from alfven_wave_1d/Config.sh by tools/arepo_to_gadget4.py

VORONOI                                  # moving-mesh hydrodynamics (added by arepo_to_gadget4.py)
PERIODIC                                 # periodic box (AREPO's default; required by VORONOI)
ONEDIMS                                  # 1d simulation
MHD                                      # Master switch for magnetohydrodynamics
MHD_POWELL                               # Powell div(B) cleaning scheme for magnetohydrodynamics
MHD_POWELL_LIMIT_TIMESTEP                # Timestep constraint due to Powell cleaning scheme
RIEMANN_HLLD                             # HLLD approximate Riemann solver (required to use for MHD)
REGULARIZE_MESH_CM_DRIFT                 # Mesh regularization; Move mesh generating point towards center of mass to make cells rounder.
REGULARIZE_MESH_FACE_ANGLE               # Use maximum face angle as roundness criterion in mesh regularization
FORCE_EQUAL_TIMESTEPS                    # variable but global timestep
DOUBLEPRECISION=1                        # Mode of double precision: not defined: single; 1: full double precision 2: mixed, 3: mixed, fewer single precisions; unless short of memory, use 1.
OUTPUT_CENTER_OF_MASS                    # output centers of cells
