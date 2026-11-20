# GADGET-4 configuration translated from arepo_settings/Config.sh by tools/arepo_to_gadget4.py

VORONOI                                  # moving-mesh hydrodynamics (added by arepo_to_gadget4.py)
PERIODIC                                 # periodic box (AREPO's default; required by VORONOI)
TWODIMS                                  # 2d simulation
READ_MASS_AS_DENSITY_IN_INPUT            # Reads the mass field in the IC as density
PASSIVE_SCALARS=2                        # two passive scalars
REGULARIZE_MESH_CM_DRIFT
REGULARIZE_MESH_CM_DRIFT_USE_SOUNDSPEED
REGULARIZE_MESH_FACE_ANGLE
TREE_BASED_TIMESTEPS
DOUBLEPRECISION=1
OUTPUT_IN_DOUBLEPRECISION
OUTPUT_CENTER_OF_MASS
