# GADGET-4 configuration translated from arepo_settings/Config.sh by tools/arepo_to_gadget4.py

VORONOI                                  # moving-mesh hydrodynamics (added by arepo_to_gadget4.py)
PERIODIC                                 # periodic box (AREPO's default; required by VORONOI)
REGULARIZE_MESH_CM_DRIFT                 # Mesh regularization; Move mesh generating point towards center of mass to make cells rounder.
REGULARIZE_MESH_CM_DRIFT_USE_SOUNDSPEED  # Limit mesh regularization speed by local sound speed
REGULARIZE_MESH_FACE_ANGLE               # Use maximum face angle as roundness criterion in mesh regularization
REFINEMENT_SPLIT_CELLS                   # Refinement
REFINEMENT_MERGE_CELLS                   # Derefinement
TREE_BASED_TIMESTEPS                     # non-local timestep criterion (take 'signal speed' into account)
SELFGRAVITY                              # gravitational intraction between simulation particles/cells
NSOFTCLASSES=2                           # Number of different softening values to which particle types can be mapped.
PMGRID=64                                # Enables particle mesh; number of cells used for grid in each dimension
RCUT=4.5                                 # AREPO's short-range cut-off of the TreePM force split (added by arepo_to_gadget4.py)
DOUBLEPRECISION=1                        # Mode of double precision
OUTPUT_IN_DOUBLEPRECISION                # snapshot files will be written in double precision
FOF                                      # enable FoF output
FOF_PRIMARY_LINK_TYPES=2                 # 2^type for the primary dark matter type
FOF_SECONDARY_LINK_TYPES=1               # 2^type for the types linked to nearest primaries
SUBFIND                                  # enables substructure finder
