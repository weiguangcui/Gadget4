# GADGET-4 configuration translated from arepo_settings/Config.sh by tools/arepo_to_gadget4.py

VORONOI                                  # moving-mesh hydrodynamics (added by arepo_to_gadget4.py)
VORONOI_REPAIR_CONNECTIVITY              # repair the list of neighbours at domain decompositions (M13; faster in 3D)
PERIODIC                                 # periodic box (AREPO's default; required by VORONOI)
GAMMA=2                                  # Adiabatic index of gas; 5/3 if not set
READ_MASS_AS_DENSITY_IN_INPUT            # Reads the mass field in the IC as density
REGULARIZE_MESH_CM_DRIFT                 # Mesh regularization; Move mesh generating point towards center of mass to make cells rounder.
REGULARIZE_MESH_CM_DRIFT_USE_SOUNDSPEED  # Limit mesh regularization speed by local sound speed
REGULARIZE_MESH_FACE_ANGLE               # Use maximum face angle as roundness criterion in mesh regularization
TREE_BASED_TIMESTEPS                     # non-local timestep criterion (take 'signal speed' into account)
SELFGRAVITY                              # gravitational intraction between simulation particles/cells
EVALPOTENTIAL                            # computes gravitational potential
DOUBLEPRECISION=1                        # Mode of double precision: not defined: single; 1: full double precision 2: mixed, 3: mixed, fewer single precisions; unless short of memory, use 1.
OUTPUT_IN_DOUBLEPRECISION                # snapshot files will be written in double precision
OUTPUT_CENTER_OF_MASS                    # output centers of cells
OUTPUT_VOLUME                            # output volume of cells
OUTPUT_POTENTIAL                         # output potential at each particle/cell
