/*******************************************************************************
 * \copyright   This file is part of the GADGET4 N-body/SPH code developed
 * \copyright   by Volker Springel. Copyright (C) 2014-2020 by Volker Springel
 * \copyright   (vspringel@mpa-garching.mpg.de) and all contributing authors.
 *******************************************************************************/

/*! \file constants.h
 *
 *  \brief declares global constants and checks plausibility of configuration
 */

#ifndef CONSTANTS_H
#define CONSTANTS_H

#define GADGET_VERSION "4.0" /* code version string */

#define FILEFORMAT_LEGACY1 1
#define FILEFORMAT_LEGACY2 2
#define FILEFORMAT_HDF5 3

#define MODE_LOCAL_PARTICLES 0
#define MODE_IMPORTED_PARTICLES 1
#define MODE_DEFAULT 2
#define MODE_LOCAL_NO_EXPORT 3

#define FIRST_HALF_STEP 0
#define SECOND_HALF_STEP 1

#define FLAG_OUTSIDE 0
#define FLAG_INSIDE 1
#define FLAG_BOUNDARYOVERLAP 2

#define LOW_MESH 0  /* low-res  mesh selector */
#define HIGH_MESH 1 /* high-res mesh selector */

#define MAX_THREADS 128

#ifndef DIRECT_SUMMATION_THRESHOLD
#define DIRECT_SUMMATION_THRESHOLD 500
#endif

#define NUMBER_OF_MEASUREMENTS_TO_RECORD 6

#define MAX_FIRST_ELEMENTS_CONSIDERED \
  5 /* This sets the number of lowest loaded tasks to be considered for assignment of next domain patch */

#define COMMBUFFERSIZE (32 * 1024LL * 1024LL)

#ifndef MPI_MESSAGE_SIZELIMIT_IN_MB
#define MPI_MESSAGE_SIZELIMIT_IN_MB 200
#endif

#define MPI_MESSAGE_SIZELIMIT_IN_BYTES ((MPI_MESSAGE_SIZELIMIT_IN_MB)*1024LL * 1024LL)

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define TO_MBYTE_FAC (1.0 / (1024.0 * 1024.0))

#ifndef LIGHTCONE_ALLOC_FAC
#define LIGHTCONE_ALLOC_FAC 0.1
#endif

#ifndef LIGHTCONE_MASSMAP_ALLOC_FAC
#define LIGHTCONE_MASSMAP_ALLOC_FAC 1.0
#endif

#ifndef LIGHTCONE_MAX_FILLFACTOR
#define LIGHTCONE_MAX_FILLFACTOR 0.9
#endif

#ifndef ALLOC_TOLERANCE
#define ALLOC_TOLERANCE 0.2
#endif

#define ALLOC_STARBH_ROOM 0.02

#define MAX_FLOAT_NUMBER 1e37
#define MIN_FLOAT_NUMBER 1e-37
#define MAX_DOUBLE_NUMBER 1e306
#define MIN_DOUBLE_NUMBER 1e-306
#define SMALLNUM 1e-60

#ifdef DOUBLEPRECISION
#if(DOUBLEPRECISION == 2)
#define MAX_REAL_NUMBER MAX_FLOAT_NUMBER
#define MIN_REAL_NUMBER MIN_FLOAT_NUMBER
#else
#define MAX_REAL_NUMBER MAX_DOUBLE_NUMBER
#define MIN_REAL_NUMBER MIN_DOUBLE_NUMBER
#endif
#else
#define MAX_REAL_NUMBER MAX_FLOAT_NUMBER
#define MIN_REAL_NUMBER MIN_FLOAT_NUMBER
#endif

#if !defined(GAMMA) && !defined(ISOTHERM_EQS)
#define GAMMA (5.0 / 3) /**< adiabatic index of simulated gas */
#endif

#ifdef ISOTHERM_EQS
#if defined(GAMMA)
#error "ISOTHERM_EQS overwrites your definition of GAMMA"
#endif
#undef GAMMA
#define GAMMA 1.0
#endif

#define GAMMA_MINUS1 (GAMMA - 1)

#define HYDROGEN_MASSFRAC 0.76 /**< mass fraction of hydrogen, relevant only for radiative cooling */

#define METAL_YIELD 0.02 /**< effective metal yield for star formation */

/* ... often used physical constants (cgs units; NIST 2010) */

#define GRAVITY 6.6738e-8
#define SOLAR_MASS 1.989e33
#define BOLTZMANN 1.38065e-16
#define CLIGHT 2.99792458e10

#define PARSEC 3.085678e18
#define PROTONMASS 1.67262178e-24
#define HUBBLE 3.2407789e-18 /* in h/sec */

#define SEC_PER_MEGAYEAR 3.15576e13
#define SEC_PER_YEAR 3.15576e7

#ifndef FOF_PRIMARY_LINK_TYPES
#define FOF_PRIMARY_LINK_TYPES 2
#endif

#ifndef FOF_SECONDARY_LINK_TYPES
#define FOF_SECONDARY_LINK_TYPES 0
#endif

#ifndef FOF_LINKLENGTH
#define FOF_LINKLENGTH 0.2
#endif

#ifndef FOF_GROUP_MIN_LEN
#define FOF_GROUP_MIN_LEN 32
#endif

#if defined(PMGRID) && !defined(HRPMGRID)
#define HRPMGRID PMGRID
#endif

#if !defined(RANDOMIZE_DOMAINCENTER_TYPES) && defined(PLACEHIGHRESREGION)
#define RANDOMIZE_DOMAINCENTER_TYPES PLACEHIGHRESREGION
#endif

#if defined(SUBFIND) && !defined(SELFGRAVITY)
#error "Running SUBFIND without SELFGRAVITY enabled does not make sense."
#endif

#if defined(SUBFIND) && !defined(FOF)
#error "Running SUBFIND without FOF is not possible."
#endif

#if defined(TILING) && !defined(RECREATE_UNIQUE_IDS)
#error "Running with TILING requires RECREATE_UNIQUE_IDS"
#endif

#if defined(MULTIPOLE_ORDER)
#if(MULTIPOLE_ORDER < 1) || (MULTIPOLE_ORDER > 5)
#error "MULTIPOLE_ORDER must be either 1, 2, 3, 4, or 5"
#endif
#else
#define MULTIPOLE_ORDER 1
#endif

#if defined(FORCETEST) && !defined(EVALPOTENTIAL)
#error "Running with FORCETEST requires EVALPOTENTIAL."
#endif

#if defined(DEBUG_ENABLE_FPU_EXCEPTIONS) && !defined(__linux__)
#warning "DEBUG_ENABLE_FPU_EXCEPTIONS only works under Linux."
#undef DEBUG_ENABLE_FPU_EXCEPTIONS
#endif

#if !defined(__linux__) && !defined(OLDSTYLE_SHARED_MEMORY_ALLOCATION)
#define OLDSTYLE_SHARED_MEMORY_ALLOCATION
#endif

#if defined(HOST_MEMORY_REPORTING) && !defined(__linux__)
#warning "HOST_MEMORY_REPORTING only works under Linux."
#undef HOST_MEMORY_REPORTING
#endif

#if !defined(HOST_MEMORY_REPORTING) && defined(__linux__)
#define HOST_MEMORY_REPORTING  // let's switch it always on under Linux
#endif

#if defined(STARFORMATION) && !defined(COOLING)
#error "STARFORMATION requires COOLING"
#endif

#if defined(FORCE_EQUAL_TIMESTEPS) && defined(HIERARCHICAL_GRAVITY)
#error "FORCE_EQUAL_TIMESTEPS cannot be used together with HIERARCHICAL_GRAVITY"
#endif

#if defined(EXTRAPOTTERM) && !defined(EVALPOTENTIAL)
#error "EXTRAPOTTERM makes only sense for EVALPOTENTIAL"
#endif

#if defined(MERGERTREE) && !defined(SUBFIND)
#error "MERGERTREE requires SUBFIND."
#endif

#if defined(POWERSPEC_ON_OUTPUT) && !(defined(PERIODIC) && defined(PMGRID))
#error "The option POWERSPEC_ON_OUTPUT requires PMGRID and PERIODIC."
#endif

#if defined(CREATE_GRID) && !defined(NGENIC)
#error "CREATE_GRID only makes sense with NGENIC"
#endif

#if defined(OUTPUT_COORDINATES_AS_INTEGERS) && !defined(PERIODIC)
#error "The OUTPUT_COORDINATES_AS_INTEGERS option is only allowed when PERIODIC is on"
#endif

#if defined(ALLOW_DIRECT_SUMMATION) && !defined(HIERARCHICAL_GRAVITY)
#error "The option ALLOW_DIRECT_SUMMATION is only availble when HIERARCHICAL_GRAVITY is used"
#endif

#if defined(PMGRID) && !defined(PERIODIC) && !defined(TREEPM_NOTIMESPLIT)
#error "If PMGRID is used without PERIODIC, TREEPM_NOTIMESPLIT needs to be activated"
#endif

#if defined(PMGRID) && defined(HIERARCHICAL_GRAVITY) && !defined(TREEPM_NOTIMESPLIT)
#error "If PMGRID is used together with HIERARCHICAL_GRAVITY, you also need to use TREEPM_NOTIMESPLIT"
#endif

#if defined(OUTPUT_NON_SYNCHRONIZED_ALLOWED) && defined(FOF)
#error "if OUTPUT_NON_SYNCHRONIZED_ALLOWED is activated, FOF is currently not supported"
#endif

#if defined(PLACEHIGHRESREGION) && !defined(RANDOMIZE_DOMAINCENTER)
#error "PLACEHIGHRESREGION requires RANDOMIZE_DOMAINCENTER."
#endif

#if defined(PLACEHIGHRESREGION) && !defined(PMGRID)
#error "PLACEHIGHRESREGION requires PMGRID."
#endif

#if defined(TREEPM_NOTIMESPLIT) && !defined(PMGRID)
#error "The option TREEPM_NOTIMESPLIT requires PMGRID."
#endif

#if defined(HRPMGRID) && !defined(PMGRID)
#error "It doesn't make sense to set HRPMGRID without having PMGRID."
#endif

#if defined(POSITIONS_IN_64BIT) && defined(POSITIONS_IN_128BIT)
#error "The options POSITIONS_IN_64BIT and POSITIONS_IN_128BIT should not be activated together."
#endif

#if !defined(EVALPOTENTIAL) && defined(FORCETEST)
#error "When you enable FORCETEST you should also switch on EVALPOTENTIAL"
#endif

#if(defined(LONG_X_BITS) || defined(LONG_Y_BITS) || defined(LONG_Z_BITS)) && !defined(PERIODIC)
#error "LONG_X/Y/Z_BITS requires the PERIODIC option"
#endif

#if defined(LIGHTCONE_PARTICLES) && !defined(LIGHTCONE)
#error "The option LIGHTCONE_PARTICLES requires LIGHTCONE"
#endif

#if defined(LIGHTCONE_MASSMAPS) && !defined(LIGHTCONE)
#error "The option LIGHTCONE_MASSMAPS requires LIGHTCONE"
#endif

#if defined(LIGHTCONE) && !defined(LIGHTCONE_PARTICLES) && !defined(LIGHTCONE_MASSMAPS)
#error "The option LIGHTCONE requires selection of at least one of LIGHTCONE_PARTICLES or LIGHTCONE_MASSMAPS"
#endif

#if defined(SUBFIND_HBT) && !defined(MERGERTREE)
#error "The option SUBFIND_HBT requires MERGERTREE"
#endif

#if defined(LIGHTCONE_PARTICLES) && defined(LIGHTCONE_OUTPUT_ACCELERATIONS) && defined(PMGRID) && \
    (!defined(TREEPM_NOTIMESPLIT) || defined(HIERARCHICAL_GRAVITY))
#error "LIGHTCONE_OUTPUT_ACCELERATIONS only works with PMGRID if TREEPM_NOTIMESPLIT is used and HIERARCHICAL_GRAVITY is not used"
#endif

#if defined(EXTERNALGRAVITY_STATICHQ) && !defined(EXTERNALGRAVITY)
#error "EXTERNALGRAVITY_STATICHQ only works when EXTERNALGRAVITY is activated"
#endif

#if defined(LIGHTCONE_MULTIPLE_ORIGINS) && defined(LIGHTCONE_PARTICLES_GROUPS)
#error "Presently, the option LIGHTCONE_MULTIPLE_ORIGINS cannot be used yet together with LIGHTCONE_PARTICLES_GROUPS"
#endif

#if defined(LIGHTCONE_MULTIPLE_ORIGINS) && defined(LIGHTCONE_MASSMAPS)
#error "Presently, the option LIGHTCONE_MULTIPLE_ORIGINS cannot be used yet together with LIGHTCONE_MASSMAPS"
#endif

#ifdef VORONOI /* moving-mesh hydrodynamics: consistency checks of the configuration */

#if !defined(PERIODIC)
#error "VORONOI requires PERIODIC: the periodic box bounds the mesh"
#endif

#if !defined(DOUBLEPRECISION) || (DOUBLEPRECISION != 1)
#error "VORONOI requires DOUBLEPRECISION=1"
#endif

#if defined(POSITIONS_IN_32BIT)
#error "VORONOI requires integer positions with at least 64 bits"
#endif

#if defined(LEAN)
#error "VORONOI cannot be used together with LEAN"
#endif

/* the random shift of the box (needed by PLACEHIGHRESREGION; user decision of 2026-12-03) works with cells: the mesh code takes
 * positions without the shift (intpos_to_pos()), and the connectivity list is dropped at each domain decomposition, where the
 * shift changes (with VORONOI_REPAIR_CONNECTIVITY it is repaired there; the periodic images of the neighbours are determined
 * from the present positions when the list is used, not taken from the list). Not with the 1D mesh, which orders the cells by
 * their integer coordinates, and not with open gravity in the periodic box, whose distances are those inside the unshifted box. */
#if defined(RANDOMIZE_DOMAINCENTER) && defined(ONEDIMS)
#error "VORONOI: RANDOMIZE_DOMAINCENTER is not available in 1D (ONEDIMS)"
#endif

#if defined(RANDOMIZE_DOMAINCENTER) && defined(GRAVITY_NOT_PERIODIC)
#error "VORONOI: RANDOMIZE_DOMAINCENTER cannot be combined with GRAVITY_NOT_PERIODIC"
#endif

/* VORONOI and SPH exclude each other: none of the SPH options may be set */
#if defined(PRESSURE_ENTROPY_SPH) || defined(IMPROVED_VELOCITY_GRADIENTS) || defined(REUSE_HYDRO_ACCELERATIONS_FROM_PREVIOUS_STEP) || \
    defined(VISCOSITY_LIMITER_FOR_LARGE_TIMESTEPS)
#error "VORONOI replaces SPH: the options of the SPH formulation cannot be used together with it"
#endif

#if defined(CUBIC_SPLINE_KERNEL) || defined(WENDLAND_C2_KERNEL) || defined(WENDLAND_C4_KERNEL) || defined(WENDLAND_C6_KERNEL) || \
    defined(WENDLAND_BIAS_CORRECTION)
#error "VORONOI replaces SPH: the SPH kernel options cannot be used together with it"
#endif

#if defined(TIMEDEP_ART_VISC) || defined(HIGH_ART_VISC_START) || defined(NO_SHEAR_VISCOSITY_LIMITER)
#error "VORONOI replaces SPH: the SPH viscosity options cannot be used together with it"
#endif

#if defined(INITIAL_CONDITIONS_CONTAIN_ENTROPY)
#error "VORONOI cannot be used together with INITIAL_CONDITIONS_CONTAIN_ENTROPY: cells are initialized from the thermal energy"
#endif

#if defined(OUTPUT_ENTROPY) || defined(OUTPUT_CHANGEOFENTROPY) || defined(OUTPUT_VISCOSITY_PARAMETER) || \
    defined(OUTPUT_PRESSURE_SPH_DENSITY)
#error "VORONOI replaces SPH: the SPH-only output options cannot be used together with it"
#endif

/* combinations that are not available yet; each check is removed in the milestone that ports the coupling */
#if defined(ISOTHERM_EQS)
#error "VORONOI cannot be used together with ISOTHERM_EQS yet"
#endif

#if defined(LONG_X_BITS) || defined(LONG_Y_BITS) || defined(LONG_Z_BITS)
#error "VORONOI cannot be used together with stretched boxes (LONG_X_BITS, LONG_Y_BITS, LONG_Z_BITS) yet"
#endif

/* as in AREPO, the refinement works in 2D and 3D only */
#if defined(ONEDIMS) && (defined(REFINEMENT_SPLIT_CELLS) || defined(REFINEMENT_MERGE_CELLS))
#error "VORONOI: refinement and derefinement are not available in 1D (ONEDIMS)"
#endif

#if defined(JEANS_REFINEMENT) && !defined(SELFGRAVITY)
#error "JEANS_REFINEMENT requires SELFGRAVITY"
#endif

/* the 1D mesh holds all cells at every synchronization point (as in AREPO, whose 1D examples all use this option) */
#if defined(ONEDIMS) && !defined(FORCE_EQUAL_TIMESTEPS)
#error "VORONOI with ONEDIMS requires FORCE_EQUAL_TIMESTEPS"
#endif

/* the repair of the list of connections at domain decompositions (M13; AREPO: domain/domain_DC_update.c): the 1D mesh has no
 * list. DEBUG_VORONOI_CONNECTIVITY checks the repair; with value 2 it builds a second mesh at the same synchronization point,
 * whose particle drifts would record light-cone crossings twice. */
#if defined(VORONOI_REPAIR_CONNECTIVITY) && defined(ONEDIMS)
#error "VORONOI_REPAIR_CONNECTIVITY is not available in 1D (ONEDIMS), where the mesh has no list of connections"
#endif

#if defined(DEBUG_VORONOI_CONNECTIVITY) && !defined(VORONOI_REPAIR_CONNECTIVITY)
#error "DEBUG_VORONOI_CONNECTIVITY requires VORONOI_REPAIR_CONNECTIVITY"
#endif

#if defined(DEBUG_VORONOI_CONNECTIVITY) && (DEBUG_VORONOI_CONNECTIVITY != 1) && (DEBUG_VORONOI_CONNECTIVITY != 2)
#error "DEBUG_VORONOI_CONNECTIVITY must be set to 1 or 2"
#endif

#if defined(DEBUG_VORONOI_CONNECTIVITY) && (DEBUG_VORONOI_CONNECTIVITY >= 2) && defined(LIGHTCONE)
#error "DEBUG_VORONOI_CONNECTIVITY=2 cannot be combined with LIGHTCONE (use the value 1)"
#endif

/* GADGET-4's second-order correction of the initial conditions rebuilds the neighbour tree and the domain inside the gravity of
 * the first step, while the first mesh exists, which then cannot be freed; with HDF5 initial conditions it reads neither the flag
 * nor the scale factor of second-order initial conditions (user decision 46 of 2026-12-16: refused with cells) */
#if defined(VORONOI) && defined(SECOND_ORDER_LPT_ICS)
#error "SECOND_ORDER_LPT_ICS is not available with VORONOI: use initial conditions that contain the second-order displacements"
#endif

/* the 1D mesh requires that all particles in the gas part of the particle array are cells */
#if defined(ONEDIMS) && defined(STARFORMATION)
#error "VORONOI: star formation is not available in 1D (ONEDIMS)"
#endif

/* the 1D ordering of the domain decomposition exists for the simulation particles only, not for light-cone particles */
#if defined(ONEDIMS) && defined(LIGHTCONE)
#error "VORONOI: light-cones are not available in 1D (ONEDIMS)"
#endif

/* as in AREPO, snapshots are written at synchronization points only: the mesh (and with it the state of the cells) exists
 * only there */
#if defined(OUTPUT_NON_SYNCHRONIZED_ALLOWED)
#error "VORONOI cannot be used together with OUTPUT_NON_SYNCHRONIZED_ALLOWED"
#endif

/* GRAVITY_TALLBOX makes the integer distance function non-periodic in one dimension, also for the mesh code */
#if defined(GRAVITY_TALLBOX)
#error "VORONOI cannot be used together with GRAVITY_TALLBOX"
#endif

/* open gravity in the periodic box of the cells (AREPO's GRAVITY_NOT_PERIODIC): only the tree and direct summation are
 * ported; the periodic PM and the FMM need their own changes */
#if defined(GRAVITY_NOT_PERIODIC) && (defined(PMGRID) || defined(FMM))
#error "GRAVITY_NOT_PERIODIC cannot be combined with PMGRID or FMM yet"
#endif

/* a static mesh is kept from one synchronization point to the next: a cell turned into a star would stay in it */
#if defined(VORONOI_STATIC_MESH) && defined(STARFORMATION)
#error "VORONOI: star formation cannot be combined with VORONOI_STATIC_MESH"
#endif

/* as in AREPO, whose 2D mesh code reads the mapped coordinates that OPTIMIZE_MEMORY_USAGE removes from the points */
#if defined(OPTIMIZE_MEMORY_USAGE) && defined(TWODIMS)
#error "OPTIMIZE_MEMORY_USAGE is not available in 2D (TWODIMS)"
#endif

/* the spherically symmetric 1D mesh (AREPO's ONEDIMS_SPHERICAL); its self-gravity is the monopole of the cells */
#if defined(ONEDIMS_SPHERICAL) && !defined(ONEDIMS)
#error "ONEDIMS_SPHERICAL requires ONEDIMS"
#endif

/* AREPO's spherical 1D mesh works only as a static mesh (its example uses VORONOI_STATIC_MESH): with a moving mesh, AREPO and the
 * port both stop with a negative timestep in the first step (checked after M12, design document section 30) */
#if defined(ONEDIMS_SPHERICAL) && !defined(VORONOI_STATIC_MESH)
#error "ONEDIMS_SPHERICAL requires VORONOI_STATIC_MESH (as in AREPO, the spherical 1D mesh does not work as a moving mesh)"
#endif

#if defined(ONEDIMS_SPHERICAL) && (defined(PMGRID) || defined(FMM) || defined(GRAVITY_NOT_PERIODIC))
#error "ONEDIMS_SPHERICAL: the gravity of the cells is a monopole; PMGRID, FMM and GRAVITY_NOT_PERIODIC cannot be used"
#endif

/* the monopole replaces the tree and the direct summation (AREPO's direct summation would be used for few active cells, but
 * misses the gravitational constant), and the force test needs the Ewald tables, which are not set up */
#if defined(ONEDIMS_SPHERICAL) && (defined(ALLOW_DIRECT_SUMMATION) || defined(FORCETEST))
#error "ONEDIMS_SPHERICAL cannot be combined with ALLOW_DIRECT_SUMMATION or FORCETEST"
#endif

/* MHD (AREPO's option): as in AREPO, the magnetic field needs the HLLD Riemann solver (main/allvars.h), and the HLLC and
 * HLLD solvers exclude each other (hydro/riemann_hllc.c). New, with a clearer message: RIEMANN_HLLD requires MHD (AREPO's
 * HLLD solver reads the magnetic field of the states and does not compile without it) */
#if defined(MHD) && !defined(RIEMANN_HLLD)
#error "MHD requires RIEMANN_HLLD"
#endif

#if defined(RIEMANN_HLLD) && !defined(MHD)
#error "RIEMANN_HLLD requires MHD"
#endif

#if defined(RIEMANN_HLLD) && defined(RIEMANN_HLLC)
#error "RIEMANN_HLLC and RIEMANN_HLLD exclude each other"
#endif

#if !defined(MHD) && (defined(MHD_POWELL) || defined(MHD_POWELL_LIMIT_TIMESTEP) || defined(MHD_SEEDFIELD) || \
                      defined(OUTPUT_BFIELD_GRADIENT))
#error "MHD_POWELL, MHD_POWELL_LIMIT_TIMESTEP, MHD_SEEDFIELD and OUTPUT_BFIELD_GRADIENT require MHD"
#endif

/* as in AREPO (main/allvars.h): if gradients are written to snapshots, they are computed anew right before the output,
 * so that they belong to the state that is written */
#if defined(OUTPUT_PRESSURE_GRADIENT) || defined(OUTPUT_DENSITY_GRADIENT) || defined(OUTPUT_VELOCITY_GRADIENT) || \
    defined(OUTPUT_DIVVEL) || defined(OUTPUT_CURLVEL) || defined(OUTPUT_BFIELD_GRADIENT)
#define UPDATE_GRADIENTS_FOR_OUTPUT
#endif

/* as in AREPO: REFINEMENT stands for refinement or derefinement being enabled */
#if defined(REFINEMENT_SPLIT_CELLS) || defined(REFINEMENT_MERGE_CELLS)
#define REFINEMENT
#endif

#else /* #ifdef VORONOI */

#if defined(VORONOI_STATIC_MESH) || defined(RIEMANN_HLLC) || defined(REGULARIZE_MESH_CM_DRIFT) ||                                 \
    defined(REGULARIZE_MESH_CM_DRIFT_USE_SOUNDSPEED) || defined(REGULARIZE_MESH_FACE_ANGLE) || defined(TREE_BASED_TIMESTEPS) ||   \
    defined(REFINEMENT_SPLIT_CELLS) || defined(REFINEMENT_MERGE_CELLS) || defined(REFINEMENT_VOLUME_LIMIT) ||                     \
    defined(JEANS_REFINEMENT) || defined(READ_MASS_AS_DENSITY_IN_INPUT) || defined(OUTPUT_CENTER_OF_MASS) ||                      \
    defined(OUTPUT_VOLUME) || defined(OUTPUT_PRESSURE_GRADIENT) || defined(OUTPUT_DENSITY_GRADIENT) ||                            \
    defined(OUTPUT_VERTEX_VELOCITY) || defined(OUTPUT_SURFACE_AREA) || defined(OUTPUT_MESH_FACE_ANGLE) || defined(OUTPUT_CSND) || \
    defined(PASSIVE_SCALARS) || defined(GRAVITY_NOT_PERIODIC) || defined(ONEDIMS_SPHERICAL) || defined(OPTIMIZE_MEMORY_USAGE) || \
    defined(REFINEMENT_HIGH_RES_GAS) || defined(MHD) || defined(MHD_POWELL) || defined(MHD_POWELL_LIMIT_TIMESTEP) ||              \
    defined(MHD_SEEDFIELD) || defined(RIEMANN_HLLD) || defined(OUTPUT_BFIELD_GRADIENT) ||                                         \
    defined(VORONOI_REPAIR_CONNECTIVITY) || defined(DEBUG_VORONOI_CONNECTIVITY)
#error "The moving-mesh options require VORONOI"
#endif

#endif /* #ifdef VORONOI #else */

#ifndef ASMTH
/** ASMTH gives the scale of the short-range/long-range force split in units of FFT-mesh cells */
#define ASMTH 1.25
#endif
#ifndef RCUT
/** RCUT gives the maximum distance (in units of the scale used for the force split) out to which short-range
 * forces are evaluated in the short-range tree walk.
 */
#define RCUT 7.0
#endif

#ifndef MAXLEN_OUTPUTLIST
#define MAXLEN_OUTPUTLIST 1100 /**< maxmimum number of entries in output list */
#endif

#define MAXLEN_PATH 512        /**< maximum length of various filenames (full path) */
#define MAXLEN_PATH_EXTRA 2048 /**< maximum length of various filenames, plus extra space */

#define BASENUMBER 100

#define MAXITER 10000

#ifndef NTYPES
#define NTYPES 6
#endif

#ifndef NSOFTCLASSES
#define NSOFTCLASSES NTYPES
#endif

#ifdef ADAPTIVE_HYDRO_SOFTENING
#ifndef NSOFTCLASSES_HYDRO
#define NSOFTCLASSES_HYDRO 64
#endif
#else
#undef NSOFTCLASSES_HYDRO
#define NSOFTCLASSES_HYDRO 0
#endif

#ifdef ENLARGE_DYNAMIC_RANGE_IN_TIME
typedef long long integertime;
#define TIMEBINS 60
#define TIMEBASE                                                                                           \
  (((long long)1) << TIMEBINS) /* The simulated timespan is mapped onto the integer interval [0,TIMESPAN], \
                                *  where TIMESPAN needs to be a power of 2. */
#else
typedef int integertime;
#define TIMEBINS 29
#define TIMEBASE (1 << TIMEBINS)
#endif

#if(NSOFTCLASSES + NSOFTCLASSES_HYDRO) >= 128
#error "(NSOFTCLASSES + NSOFTCLASSES_HYDRO) must be smaller than 128"
#endif

#if NSOFTCLASSES < 1
#error "NSOFTCLASSES must be at least 1"
#endif

#ifdef GADGET2_HEADER
#if NTYPES > 6
#error "NTYPES may not be larger than 6 if GADGET2_HEADER is set"
#endif
#endif

#ifndef STAR_TYPE
#define STAR_TYPE 4
#endif

#if defined(STARFORMATION) && (STAR_TYPE >= NTYPES)
#error "STAR_TYPE must be an available type according to the set NTYPES"
#endif

#ifdef ONEDIMS
#define NUMDIMS 1
#define KERNEL_COEFF_1 (4.0 / 3)
#define KERNEL_COEFF_2 (8.0)
#define KERNEL_COEFF_3 (24.0)
#define KERNEL_COEFF_4 (16.0)
#define KERNEL_COEFF_5 (8.0 / 3)
#define KERNEL_COEFF_6 (-8.0)
#define NORM_COEFF 2.0
#else
#ifndef TWODIMS
#define NUMDIMS 3                     /**< For 3D-normalized kernel */
#define KERNEL_COEFF_1 2.546479089470 /**< Coefficients for SPH spline kernel and its derivative */
#define KERNEL_COEFF_2 15.278874536822
#define KERNEL_COEFF_3 45.836623610466
#define KERNEL_COEFF_4 30.557749073644
#define KERNEL_COEFF_5 5.092958178941
#define KERNEL_COEFF_6 (-15.278874536822)
#define NORM_COEFF 4.188790204786 /**< Coefficient for kernel normalization. Note:  4.0/3 * PI = 4.188790204786 */
#else
#define NUMDIMS 2                                 /**< For 2D-normalized kernel */
#define KERNEL_COEFF_1 (5.0 / 7 * 2.546479089470) /**< Coefficients for SPH spline kernel and its derivative */
#define KERNEL_COEFF_2 (5.0 / 7 * 15.278874536822)
#define KERNEL_COEFF_3 (5.0 / 7 * 45.836623610466)
#define KERNEL_COEFF_4 (5.0 / 7 * 30.557749073644)
#define KERNEL_COEFF_5 (5.0 / 7 * 5.092958178941)
#define KERNEL_COEFF_6 (5.0 / 7 * (-15.278874536822))
#define NORM_COEFF M_PI /**< Coefficient for kernel normalization. */
#endif
#endif /* ONEDIMS */

#define SOFTFAC1 (32.0 / 3) /**< Coefficients for gravitational softening */
#define SOFTFAC2 32.0
#define SOFTFAC3 (-38.4)
#define SOFTFAC4 (-2.8)
#define SOFTFAC5 (16.0 / 3)
#define SOFTFAC6 6.4
#define SOFTFAC7 (-9.6)
#define SOFTFAC8 (64.0 / 3)
#define SOFTFAC9 (-48.0)
#define SOFTFAC10 38.4
#define SOFTFAC11 (-32.0 / 3)
#define SOFTFAC12 (-1.0 / 15)
#define SOFTFAC13 (-3.2)
#define SOFTFAC14 (1.0 / 15)
#define SOFTFAC15 (-16.0)
#define SOFTFAC16 9.6
#define SOFTFAC17 (-64.0 / 30)
#define SOFTFAC18 128.0
#define SOFTFAC19 (-115.2)
#define SOFTFAC20 (64.0 / 3)
#define SOFTFAC21 (-96.0)
#define SOFTFAC22 115.2
#define SOFTFAC23 (-128.0 / 3)
#define SOFTFAC24 (4.0 / 30)

#define SOFTFAC30 (32.0 / 3)
#define SOFTFAC31 (-576.0 / 5)
#define SOFTFAC32 (128.0)
#define SOFTFAC33 (-1152.0 / 5)
#define SOFTFAC34 (384.0)
#define SOFTFAC35 (2.0 * 384.0)

#define SOFTFAC40 (64.0 / 3)
#define SOFTFAC41 (2.0 / 15)
#define SOFTFAC42 (-96.0)
#define SOFTFAC43 (576.0 / 5)
#define SOFTFAC44 (-128.0 / 3)
#define SOFTFAC45 (-96.0)
#define SOFTFAC46 (-2.0 / 5)
#define SOFTFAC47 (1152.0 / 5)
#define SOFTFAC48 (-128.0)
#define SOFTFAC49 (8.0 / 5)
#define SOFTFAC50 (-256.0)
#define SOFTFAC51 (-8.0)

#define SQRT_PI 1.772453850906           /* sqrt(M_PI) */
#define FACT1 0.366025403785             /* FACT1 = 0.5 * (sqrt(3)-1) */
#define FACTSQRT3HALF 0.866025403785     /* sqrt(3)/2 */
#define FACTSQRT3 (2.0 * 0.866025403785) /* sqrt(3) */
#endif
