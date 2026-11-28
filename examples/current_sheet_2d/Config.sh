# GADGET-4 configuration translated from current_sheet_2d/Config.sh by tools/arepo_to_gadget4.py

VORONOI                                  # moving-mesh hydrodynamics (added by arepo_to_gadget4.py)
PERIODIC                                 # periodic box (AREPO's default; required by VORONOI)
TWODIMS                                  # 2d simulation
MHD                                      # Master switch for magnetohydrodynamics
MHD_POWELL                               # Powell div(B) cleaning scheme for magnetohydrodynamics
MHD_POWELL_LIMIT_TIMESTEP                # Timestep constraint due to Powell cleaning scheme
RIEMANN_HLLD                             # HLLD approximate Riemann solver (required to use for MHD)
REGULARIZE_MESH_CM_DRIFT                 # Mesh regularization; Move mesh generating point towards center of mass to make cells rounder.
REGULARIZE_MESH_CM_DRIFT_USE_SOUNDSPEED  # Limit mesh regularization speed by local sound speed
REGULARIZE_MESH_FACE_ANGLE               # Use maximum face angle as roundness criterion in mesh regularization
TREE_BASED_TIMESTEPS                     # non-local timestep criterion (take 'signal speed' into account)
DOUBLEPRECISION=1                        # Mode of double precision: not defined: single; 1: full double precision 2: mixed, 3: mixed, fewer single precisions; unless short of memory, use 1.
OUTPUT_BFIELD_GRADIENT                   # gradient estimates of B-field
