# GADGET-4 configuration translated from cosmo_zoom_adiabatic_3d/Config.sh by tools/arepo_to_gadget4.py

VORONOI                                  # moving-mesh hydrodynamics (added by arepo_to_gadget4.py)
VORONOI_REPAIR_CONNECTIVITY              # repair the list of neighbours at domain decompositions (M13; faster in 3D)
PERIODIC                                 # periodic box (AREPO's default; required by VORONOI)
SELFGRAVITY                              # gravitational intraction between simulation particles/cells
HIERARCHICAL_GRAVITY                     # use hierarchical splitting of the time integration of the gravity
ALLOW_DIRECT_SUMMATION                   # Performed direct summation instead of tree-based gravity if number of active particles < DIRECT_SUMMATION_THRESHOLD (= 3000 unless specified differently here)
DIRECT_SUMMATION_THRESHOLD=1024          # Overrides maximum number of active particles for which direct summation is performed instead of tree based calculation
EVALPOTENTIAL                            # computes gravitational potential
PMGRID=256                               # Enables particle mesh; number of cells used for grid in each dimension
RCUT=5.5                                 # This can be used to override the maximum radius in which the short-range tree-force is evaluated (in case the TreePM algorithm is used). The default value is 4.5, given in mesh-cells.
PM_ZOOM_OPTIMIZED                        # Particle-mesh calculation that is optimized for cosmological zoom simulations; disable for cosmological volume simulations.
INDIVIDUAL_GRAVITY_SOFTENING=4+8+16+32   # bitmask with particle types where the softenig type should be chosen with that of parttype 1 as a reference type
TREE_BASED_TIMESTEPS                     # non-local timestep criterion (take 'signal speed' into account)
DOUBLEPRECISION=1                        # Mode of double precision: not defined: single; 1: full double precision 2: mixed, 3: mixed, fewer single precisions; unless short of memory, use 1.
DOUBLEPRECISION_FFTW                     # FFTW calculation in double precision
FOF                                      # enable FoF output
FOF_PRIMARY_LINK_TYPES=2                 # 2^type for the primary dark matter type
FOF_SECONDARY_LINK_TYPES=1+16+32         # 2^type for the types linked to nearest primaries
SUBFIND                                  # enables substructure finder
OUTPUT_POTENTIAL                         # output potential at particle position
REGULARIZE_MESH_CM_DRIFT                 # Mesh regularization; Move mesh generating point towards center of mass to make cells rounder.
REGULARIZE_MESH_CM_DRIFT_USE_SOUNDSPEED  # Limit mesh regularization speed by local sound speed
REGULARIZE_MESH_FACE_ANGLE               # Use maximum face angle as roundness criterion in mesh regularization
REFINEMENT_SPLIT_CELLS                   # Refinement
REFINEMENT_MERGE_CELLS                   # Derefinement
REFINEMENT_HIGH_RES_GAS                  # Refinement criterion for high-resolution region in zoom simulation
GENERATE_GAS_IN_ICS                      # Generates gas from dark matter only ICs.
SPLIT_PARTICLE_TYPE=2+4                  # Overrides splitting particle type 1 in GENERATE_GAS_IN_ICS use sum(2^type)
ADAPTIVE_HYDRO_SOFTENING                 # Adaptive softening of gas cells depending on their size
OUTPUT_IN_DOUBLEPRECISION                # will always output coordinates in double precision
TREEPM_NOTIMESPLIT                       # required by HIERARCHICAL_GRAVITY with PMGRID in GADGET-4 (added by arepo_to_gadget4.py)
GADGET2_HEADER                           # ICFormat 1: GADGET-2 header (added by arepo_to_gadget4.py)
