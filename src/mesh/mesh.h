/*!
 * \copyright   This file is part of the public version of the AREPO code.
 * \copyright   Copyright (C) 2009-2019, Max-Planck Institute for Astrophysics
 * \copyright   Developed by Volker Springel (vspringel@MPA-Garching.MPG.DE) and
 *              contributing authors.
 * \copyright   Arepo is free software: you can redistribute it and/or modify
 *              it under the terms of the GNU General Public License as published by
 *              the Free Software Foundation, either version 3 of the License, or
 *              (at your option) any later version.
 *
 *              Arepo is distributed in the hope that it will be useful,
 *              but WITHOUT ANY WARRANTY; without even the implied warranty of
 *              MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *              GNU General Public License for more details.
 *
 *              A copy of the GNU General Public License is available under
 *              LICENSE as part of this program.  See also
 *              <https://www.gnu.org/licenses/>.
 *
 * \file        src/mesh/mesh.h
 * \date        05/2018
 * \brief       Header for mesh structures, and declaration of the moving-mesh solver class.
 * \details     Ported to GADGET-4 from AREPO (public version, commit 351aa81), file src/mesh/mesh.h.
 *
 *              The data types are AREPO's. New in GADGET-4 is class voronoi, the moving-mesh solver: it
 *              takes the place of class sph as the simulation's NgbTree object when the code is compiled
 *              with VORONOI, and AREPO's global mesh variables and mesh functions become its members
 *              (documentation/moving_mesh_design.md, sections 3.3 and 3.4). The functions keep their
 *              AREPO names.
 *
 *              The scalar tables (SCALAR_TYPE_*, scalar_elements) are in data/cell_data.h. Left out: the flags of
 *              the reflective and outflow boundaries (not ported), and
 *              the struct members of AREPO's GODUNOV_STATS, VORONOI_BACKUP_RESTORE_FACE_AREAS and
 *              TETRA_INDEX_IN_FACE options. Those of ONEDIMS_SPHERICAL and OPTIMIZE_MEMORY_USAGE are ported (M11), those of
 *              MHD in M11b, except CurlB in struct primexch and struct state, which AREPO neither sets nor reads.
 *
 * \par Major modifications and contributions:
 *
 * - DD.MM.YYYY Description
 * - 29.05.2018 Prepared file for public release -- Rainer Weinberger
 */

#ifndef MESH_H
#define MESH_H

#include "gadgetconfig.h"

#ifdef VORONOI

#include <utility> /* std::swap */

#include "../data/cell_data.h"
#include "../data/constants.h"
#include "../data/dtypes.h"
#include "../data/particle_data.h"
#include "../sph/sph.h"

#define GRADIENT_TYPE_NORMAL 0
#define GRADIENT_TYPE_VELX 1
#define GRADIENT_TYPE_VELY 2
#define GRADIENT_TYPE_VELZ 3
#define GRADIENT_TYPE_DENSITY 4
#define GRADIENT_TYPE_PRESSURE 5
#define GRADIENT_TYPE_UTHERM 6
#define GRADIENT_TYPE_AX 7
#define GRADIENT_TYPE_AY 8
#define GRADIENT_TYPE_AZ 9
#define GRADIENT_TYPE_FLD 10
#define GRADIENT_TYPE_RTF 11

/* number of gradients to be calculated: density, three velocity components, pressure, the three components of the magnetic
 * field (MHD), and the scalars (AREPO: allvars.h) */
#ifdef MHD
#define COUNT_GRAD_MHD 3
#else
#define COUNT_GRAD_MHD 0
#endif
#ifdef MAXSCALARS
#define MAXGRADIENTS (5 + COUNT_GRAD_MHD + MAXSCALARS)
#else
#define MAXGRADIENTS (5 + COUNT_GRAD_MHD)
#endif

struct grad_elements
{
  int type;           /*!< gradient type, ensures special treatment for velocities and speed of sound */
  size_t offset;      /*!< offset of the quantity in the SphP struct */
  size_t offset_exch; /*!< offset of the quantity in the PrimExch struct */
  size_t offset_grad; /*!< offset in the grad_data struct */
  double *min_value, *max_value;
  double value0, value1;
};

/* struct grad_data is defined in data/cell_data.h, because the cell structure contains it */

struct primexch
{
  double Volume;
  MyFloat Density;

  MyFloat VelGas[3];
  MyFloat VelVertex[3];

#ifdef MHD
  MyFloat B[3];

#ifdef MHD_POWELL
  MyFloat DivB;
#endif /* #ifdef MHD_POWELL */
#endif /* #ifdef MHD */

  MyFloat Pressure;

#ifdef MAXSCALARS
  MyFloat Scalars[MAXSCALARS];
#endif /* #ifdef MAXSCALARS */

  double TimeLastPrimUpdate;

  MyDouble Center[3];
  MyFloat OldMass;
  MySingle Csnd;
  MySingle SurfaceArea;
  MySingle ActiveArea;
  /*  int task, index; */
  short int TimeBinHydro;
};

#ifdef REFINEMENT
struct refdata
{
#ifdef REFINEMENT_VOLUME_LIMIT
  double Volume;
#endif /* #ifdef REFINEMENT_VOLUME_LIMIT */
  short int TimeBinHydro;
};
#endif /* #ifdef REFINEMENT */

typedef struct face_data
{
  int p1, p2;
#ifdef REFINEMENT_MERGE_CELLS
  int t, nr; /* delaunay tetra and edge number that generated this face */
#endif       /* #ifdef REFINEMENT_MERGE_CELLS */

#ifdef OPTIMIZE_MEMORY_USAGE
  MyFloat area;
  MyFloat cx, cy, cz; /* center-of-mass of face */
#else                 /* #ifdef OPTIMIZE_MEMORY_USAGE */
  double area;
  double cx, cy, cz; /* center-of-mass of face */
#endif                /* #ifdef OPTIMIZE_MEMORY_USAGE #else */
} face;

/*! left or right state of a face */
struct state
{
  double dx, dy, dz;
  double dt_half;
  short int timeBin;

  double rho;
  double velx, vely, velz;
  double press;
  double oldmass;
  double surfacearea;
  double activearea;
  double volume;

  MyFloat velGas[3];
  MyFloat velVertex[3];
  struct grad_data *grad;

  double csnd;
  double Energy;
#ifdef MHD
  double Bx, By, Bz;
#ifdef MHD_POWELL
  double divB;
#endif /* #ifdef MHD_POWELL */
#endif /* #ifdef MHD */

#ifdef MAXSCALARS
  double scalars[MAXSCALARS];
#endif /* #ifdef MAXSCALARS */
  MyIDType ID;

#ifdef ONEDIMS_SPHERICAL
  double radius;
#endif /* #ifdef ONEDIMS_SPHERICAL */

  double dtExtrapolation;
};

/*! state on a face determined by riemann solver */
struct state_face
{
  double rho;
  double velx, vely, velz;
  double press;
#ifdef MHD
  double Bx, By, Bz;
#endif /* #ifdef MHD */

#ifdef MAXSCALARS
  double *scalars;
#endif /* #ifdef MAXSCALARS */
};

/*! flux through a face */
struct fluxes
{
  double mass;
  double momentum[3];
  double energy;

#ifdef MHD
  double B[3];
#endif /* #ifdef MHD */

#ifdef MAXSCALARS
  double scalars[MAXSCALARS];
#endif /* #ifdef MAXSCALARS */
};

struct geometry
{
  double nn;
  double nx, ny, nz;
  double mx, my, mz;
  double px, py, pz;
  double cx, cy, cz;
};

struct pv_update_data
{
  double atime;
  double hubble_a;
  double a3inv;
};

struct fvs_stat
{
  int count_disable_extrapolation;
};

/* the Delaunay/Voronoi data types need the face type defined above */
#include "../mesh/voronoi/voronoi.h"

/*! \brief The moving-mesh solver.
 *
 *  The class derives from class sph, which under VORONOI contains no SPH physics and is only the
 *  neighbour tree. In this way the object keeps the tree interface (treeallocate, treebuild,
 *  update_velocities, ...) that the rest of GADGET-4 uses through sim::NgbTree.
 *
 *  AREPO's global variables of the mesh and of the finite-volume solver are members of this class, and
 *  so are its functions, which keep their AREPO names.
 *
 *  State of the port (milestones M4 and M5): the finite-volume solver (fluxes, Riemann solvers, update of
 *  the primitive variables, vertex velocities), the mesh construction in 1D, 2D and 3D with its gradients,
 *  the tree-based timestep criterion, the coupling to gravity, and refinement and derefinement.
 */
class voronoi : public sph
{
 public:
  /* AREPO's global mesh variables (mesh/voronoi/voronoi.c) */
  tessellation Mesh, DeRefMesh;

  int Nvc                   = 0;    /* number of connections */
  int MaxNvc                = 0;    /* maximum number of connections */
  int Largest_Nvc           = 0;
  connection *DC            = NULL; /* Connections */
  int FirstUnusedConnection = 0;

#if defined(VORONOI_REPAIR_CONNECTIVITY)
  /* repair of the list at a domain decomposition (AREPO: domain/domain_DC_update.c; mesh/voronoi/voronoi_dc_update.cc).
   * Not stored in restart files. AREPO's trans_data holds ID, new_task, new_index and wrapped. */
  struct trans_data
  {
    int first, last;          /*!< the cell's chain in DC before the decomposition (copied from SphP at the mark) */
    int new_task, new_index;  /*!< where the cell is after the decomposition; -1 if it has gone (star, dissolved cell) */
  };
  int N_trans               = 0;    /* number of cells at the mark (AREPO: N_trans) */
  trans_data *trans_table   = NULL; /* one entry per cell before the decomposition (AREPO: trans_table) */
  int DCMarked              = 0;    /* set between the mark and the repair; create_mesh() must not run then */
  connection *DCAbandoned   = NULL; /* old block of DC after a move to the top of the memory stack, freed at treefree() */
  int CountDCMoves          = 0;    /* moves of DC since the last repair (reported by it) */
  long long CountDCDropped  = 0;    /* entries dropped by the last repair (global; checked by DEBUG_VORONOI_CONNECTIVITY) */
#if defined(DEBUG_VORONOI_CONNECTIVITY)
  unsigned long long DCCheckHashPre = 0; /* completeness hash of the list before the repair (global) */
  long long DCCheckCountPre         = 0; /* entries expected to be kept */
  long long DCCheckDropPre          = 0; /* entries expected to be dropped */
#if defined(DEBUG_VORONOI_CONNECTIVITY) && (DEBUG_VORONOI_CONNECTIVITY >= 2)
  /* face of an active local cell, recorded for the comparison of a mesh with the mesh built from scratch */
  struct dc_check_face
  {
    MyIDType owner, nbr; /*!< ID of the cell and of the neighbour */
    int image;           /*!< periodic image of the neighbour (image flags of its Delaunay point) */
    int index;           /*!< local index of the cell */
    double area, cx, cy, cz;
  };
  int DCCheckPending           = 0;    /* set by treeallocate() if the list exists: the next mesh is compared */
  int MeshFromScratch          = 0;    /* the mesh being built is the reference mesh, built without the list */
  int DCCheckCompare           = 0;    /* the reference exists: the mesh being built is compared with it */
  int DCCheckNfaces            = 0;
  dc_check_face *DCCheckFaces  = NULL; /* faces of the reference mesh */
  double *DCCheckCell          = NULL; /* volume, surface area and centre of each local cell in the reference mesh */
#endif
#endif
#endif

  struct list_export_data *ListExports = NULL;
  struct list_P_data *List_P           = NULL;
  int NumGasInMesh                     = 0;
  int *List_InMesh                     = NULL;
  int Ninlist = 0, MaxNinlist = 0;

  int CountInSphereTests = 0, CountInSphereTestsExact = 0;
  int CountConvexEdgeTest = 0, CountConvexEdgeTestExact = 0;
  int CountFlips = 0, Count_1_to_3_Flips2d = 0, Count_2_to_4_Flips2d = 0;
  int Count_1_to_4_Flips = 0, Count_2_to_3_Flips = 0, Count_3_to_2_Flips = 0, Count_4_to_4_Flips = 0;
  int Count_EdgeSplits = 0, Count_FaceSplits = 0;
  int Count_InTetra = 0, Count_InTetraExact = 0;
  int Largest_N_DP_Buffer = 0;

  /* AREPO: mesh/voronoi/voronoi_ghost_search.c */
  point *DP_Buffer    = NULL;
  int MaxN_DP_Buffer = 0, N_DP_Buffer = 0;
  int NadditionalPoints = 0;
  int *send_count_new   = NULL;

  /* new in GADGET-4: list of the tree nodes of other ranks in which a ghost search has to be continued */
  struct ghost_search_export_data
  {
    int Task;  /*!< rank that stores the node */
    int Index; /*!< index of the Delaunay tetrahedron that is tested */
    int Node;  /*!< top-level node to be opened */
    int Seq;   /*!< position in the list, makes the order of the sorted list unique */
  };
  ghost_search_export_data *GhostExports = NULL;
  int NGhostExports = 0, MaxNGhostExports = 0;

  unsigned char *Edge_visited   = NULL;
  struct area_list_data *AreaList = NULL;
  int Narea = 0, MaxNarea = 0;

  /* AREPO: mesh/voronoi/voronoi.h, voronoi_2d.c, voronoi_3d.c */
  int DPinfinity        = 0;
  double CentralOffsetX = 0, CentralOffsetY = 0, CentralOffsetZ = 0, ConversionFac = 0;

  /* AREPO: allvars.h (communication of the mesh), ngbtree.h */
  int *Mesh_Send_count  = NULL;
  int *Mesh_Send_offset = NULL;
  int *Mesh_Recv_count  = NULL;
  int *Mesh_Recv_offset = NULL;
  int Mesh_nimport = 0, Mesh_nexport = 0;

  int *Ngb_Marker     = NULL;
  int Ngb_MarkerValue = 0;

  /* AREPO: hydro/finite_volume_solver.c */
  struct primexch *PrimExch  = NULL;
  struct grad_data *GradExch = NULL;

  /* AREPO: hydro/gradients.c */
  int N_Grad = 0;
  struct grad_elements grad_elements[MAXGRADIENTS];
  struct grad_elements *GDensity = NULL, *GVelx = NULL, *GVely = NULL, *GVelz = NULL, *GPressure = NULL, *GUtherm = NULL;

  /* AREPO: allvars.h */
  double EgyInjection = 0;
  double boxSize_X = 0, boxHalf_X = 0;
  double boxSize_Y = 0, boxHalf_Y = 0;
  double boxSize_Z = 0, boxHalf_Z = 0;

  /* new in GADGET-4 */
  int MeshPrepared = 0; /*!< set once mesh_prepare() has been called */
  int MeshExists   = 0; /*!< tells whether a mesh is allocated at present */

  /* start-up; these functions have no direct counterpart in AREPO, where their content is part of begrun() and init() */
  void mesh_init(void);
  void mesh_prepare(void);
  void set_minimum_specific_energy(void);
#ifdef STARFORMATION
  void remove_cells_converted_into_stars(void);
#endif
#ifdef VORONOI_STATIC_MESH
  void create_static_mesh(void);
#endif

  /* mesh/voronoi/voronoi.c */
  void create_mesh(void);
  int voronoi_get_local_particles(void);
  void free_mesh(void);
  int compute_max_delaunay_radius(void);
  void compute_voronoi_faces_and_volumes(void);
#ifndef ONEDIMS
  void apply_area_list(void);
  void derefine_refine_compute_volumes(double *vol);
#endif
  /* nearest periodic distance in x, y, z (AREPO: mesh/voronoi/voronoi.c); defined here, so that they can be inlined in the
   * loops of limit_gradients() (AREPO uses the macros NEAREST_X etc. there) (M12) */
  inline double nearest_x(double d)
  {
    if(d < -boxHalf_X)
      d += boxSize_X;
    if(d > boxHalf_X)
      d -= boxSize_X;
    return d;
  }
  inline double nearest_y(double d)
  {
    if(d < -boxHalf_Y)
      d += boxSize_Y;
    if(d > boxHalf_Y)
      d -= boxSize_Y;
    return d;
  }
  inline double nearest_z(double d)
  {
    if(d < -boxHalf_Z)
      d += boxSize_Z;
    if(d > boxHalf_Z)
      d -= boxSize_Z;
    return d;
  }
  double get_cell_radius(int i);
  int face_get_normals(tessellation *T, int i, struct geometry *geom);

  /* mesh/voronoi/voronoi_1d.c, voronoi_2d.c, voronoi_3d.c */
  void initialize_and_create_first_tetra(tessellation *T);
  void compute_circumcircles(tessellation *T);
  void set_integers_for_point(tessellation *T, int pp);
  int insert_point(tessellation *T, int pp, int ttstart);
  int voronoi_ghost_search(tessellation *T);
  int count_undecided_tetras(tessellation *T);
#ifdef ONEDIMS
  int voronoi_ghost_search_alternative(tessellation *T);
#ifdef ONEDIMS_SPHERICAL
  /* mesh/voronoi/voronoi_1d_spherical.c, gravity/grav_external.c, mesh/set_vertex_velocities.c, hydro/finite_volume_solver.c */
  void gravity_monopole_1d_spherical(void);
  void validate_vertex_velocities_1d(void);
  void apply_spherical_source_terms(void);
  void face_boundary_check_vertex(tessellation *T, int p, MyFloat *velx, MyFloat *vely, MyFloat *velz);
  void face_boundary_check(point *p, double *velx, double *vely, double *velz);
#endif
#else
#ifdef OPTIMIZE_MEMORY_USAGE
  /* (AREPO: inline function in mesh/voronoi/voronoi.h) the mapped coordinates of a point, computed when needed */
  void get_integers_for_point(point *p, IntegerMapType ixyz[], double xyz[]);
#else  /* #ifdef OPTIMIZE_MEMORY_USAGE */
  void set_integers_for_pointer(point *p);
#endif /* #ifdef OPTIMIZE_MEMORY_USAGE #else */
  void update_circumcircle(tessellation *T, int tt);
  void process_edge_faces_and_volumes(tessellation *T, int tt, int nr);
  int derefine_refine_get_triangles(tessellation *T, int tt, int nr, point *dtip, triangle *trilist, int ntri, int max_n_tri);
  double get_tri_volume(int i, triangle *trilist);
  int derefine_add_point_and_split_tri(int q, triangle *trilist, int ntri, int max_ntri, double vol);
  void derefine_refine_process_edge(tessellation *T, double *vol, int tt, int nr);
#ifdef TWODIMS
  /* mesh/voronoi/voronoi_2d.c */
  void make_a_2_to_4_flip(tessellation *T, int pp, int tt0, int tt1, int tt2, int tt3, int i0, int j0);
  void make_a_1_to_3_flip(tessellation *T, int pp, int tt0, int tt1, int tt2);
  void check_edge_and_flip_if_needed(tessellation *T, int ip, int it);
  int get_triangle(tessellation *T, int pp, int *moves, int *degenerate_flag, int ttstart);
  int solve_linear_equations_2d(double *m, double *res);
  int FindTriangle(tessellation *T, int tt, int pp, int *degnerate_flag, int *nexttetra);
  int InCircle_Quick(tessellation *T, int pp0, int pp1, int pp2, int pp);
  int InCircle_Errorbound(tessellation *T, int pp0, int pp1, int pp2, int pp);
  int InCircle_Exact(tessellation *T, int pp0, int pp1, int pp2, int pp);
  double test_triangle_orientation(tessellation *T, int pp0, int pp1, int pp2);
  int Orient2d_Quick(tessellation *T, int pp0, int pp1, int pp2);
  int Orient2d_Exact(tessellation *T, int pp0, int pp1, int pp2);
#else
  /* mesh/voronoi/voronoi_3d.c */
  int convex_edge_test(tessellation *T, int tt, int tip, int *edgenr);
  void make_a_face_split(tessellation *T, int tt0, int face_nr, int pp, int tt1, int tt2, int qq1, int qq2);
  void make_an_edge_split(tessellation *T, int tt0, int edge_nr, int count, int pp, int *ttlist);
  void make_a_4_to_4_flip(tessellation *T, int tt, int tip_index, int edge_nr);
  void make_a_1_to_4_flip(tessellation *T, int pp, int tt0, int tt1, int tt2, int tt3);
  void make_a_3_to_2_flip(tessellation *T, int tt0, int tt1, int tt2, int tip, int edge, int bottom);
  void make_a_2_to_3_flip(tessellation *T, int tt0, int tip, int tt1, int bottom, int qq, int tt2);
  int get_tetra(tessellation *T, point *p, int *moves, int ttstart, int *flag, int *edgeface_nr);
  int InTetra(tessellation *T, int tt, point *p, int *edgeface_nr, int *nexttetra);
  void calc_mpz_determinant(mpz_t det, mpz_t ax, mpz_t ay, mpz_t az, mpz_t bx, mpz_t by, mpz_t bz, mpz_t cx, mpz_t cy, mpz_t cz);
  void get_circumcircle_exact(tessellation *T, int tt, double *x, double *y, double *z);
  int test_tetra_orientation(point *p0, point *p1, point *p2, point *p3);
  double calculate_tetra_volume(point *p0, point *p1, point *p2, point *p3);
  int solve_linear_equations(double *m, double *res);
  int InSphere_Exact(point *p0, point *p1, point *p2, point *p3, point *p);
  int InSphere_Quick(point *p0, point *p1, point *p2, point *p3, point *p);
  int InSphere_Errorbound(point *p0, point *p1, point *p2, point *p3, point *p);
  int Orient3d_Exact(point *p0, point *p1, point *p2, point *p3);
  int Orient3d_Quick(point *p0, point *p1, point *p2, point *p3);
  int Orient3d(point *p0, point *p1, point *p2, point *p3);
#endif

  /* mesh/voronoi/voronoi_ghost_search.c */
  int ngb_treefind_ghost_search(tessellation *T, MyDouble searchcenter[3], MyDouble refpos[3], MyFloat hsml, MyFloat maxdist,
                                int target, int origin, int mode, int numnodes, int *firstnode);
  void voronoi_pick_up_additional_DP_points(tessellation *T);
  void voronoi_ghost_search_export(int task, int nodeindex, int target);

  /* mesh/voronoi/voronoi_check.c */
  void check_for_min_distance(tessellation *T);
  void check_links(tessellation *T);
  void check_orientations(tessellation *T);
#ifdef TWODIMS
  void check_triangles(tessellation *T, int npoints);
#else
  void check_tetras(tessellation *T, int npoints);
#endif
#endif

  /* mesh/voronoi/voronoi_dynamic_update.c */
  int voronoi_get_connected_particles(tessellation *T);
  void voronoi_init_connectivity(tessellation *T);
  void voronoi_update_connectivity(tessellation *T);
  void voronoi_remove_connection(int i);
  void voronoi_free_connectivity(void);
  void peano_hilbert_order_DP(void);

#if defined(VORONOI_REPAIR_CONNECTIVITY)
  /* domain/domain_DC_update.c and domain/domain.c (GADGET-4: mesh/voronoi/voronoi_dc_update.cc); called from
   * domain<simparticles>::domain_decomposition() through domain::VoronoiMesh */
  void domain_prepare_voronoi_dynamic_update(void);
  void domain_voronoi_dynamic_flag_particles(void);
  void domain_mark_in_trans_table(int i);
  void domain_voronoi_dynamic_update_execute(void);
  void domain_exchange_and_update_DC(void);
  /* new in GADGET-4 (mesh/voronoi/voronoi_dc_update.cc) */
  void voronoi_grow_connectivity(int old_maxnvc, int new_maxnvc, int may_move);
  void voronoi_free_abandoned_connectivity(void);
#if defined(DEBUG_VORONOI_CONNECTIVITY)
  /* new in GADGET-4 (mesh/voronoi/voronoi_check_connectivity.cc) */
  void voronoi_check_connectivity_structure(const char *where);
  void voronoi_check_connectivity_hash(int mode);
#if defined(DEBUG_VORONOI_CONNECTIVITY) && (DEBUG_VORONOI_CONNECTIVITY >= 2)
  void voronoi_check_connectivity_reference(void);
  void voronoi_check_connectivity_record(int mode);
#endif
#endif
#endif

  /* mesh/voronoi/voronoi_exchange.c */
  void mesh_setup_exchange(void);
  void exchange_primitive_variables(void);
  void exchange_primitive_variables_and_gradients(void);

  /* hydro/scalars.c */
  void init_scalars(void);
  int scalar_init(MyFloat *addr, MyFloat *addr_mass, int type);

  /* hydro/gradients.c, mesh/voronoi/voronoi_gradients_*.c */
  void init_gradients(void);
  void gradient_init(MyFloat *addr, MyFloat *addr_exch, MySingle *addr_grad, int type);
  void calculate_gradients(void);
#ifndef ONEDIMS
  void limit_gradients(void);
  void limit_vel_gradient(double *d, MySingle *grad_vx, MySingle *grad_vy, MySingle *grad_vz, double csnd);
  void limit_gradient(double *d, double phi, double min_phi, double max_phi, MySingle *dphi);
  double boundaryX(double dx);
  double boundaryY(double dy);
  double boundaryZ(double dz);
#if defined(OUTPUT_DIVVEL) || defined(MHD)
  void compute_divergences(void);
#endif
#endif
#ifdef ONEDIMS
  double getValue(int i, int k);
#ifdef OUTPUT_DIVVEL
  void compute_divvel(void);
#endif
#endif

#ifdef TREE_BASED_TIMESTEPS
  /* time_integration/timestep_treebased.c (GADGET-4: mesh/timestep_treebased.cc) */
  void tree_based_timesteps(void);
  void tree_based_timesteps_setsoundspeeds(void);
#endif

  /* mesh/set_vertex_velocities.c */
  void set_vertex_velocities(void);

  /* hydro/finite_volume_solver.c */
  void compute_interface_fluxes(tessellation *T);
  int face_get_state(tessellation *T, int p, int i, struct state *st);
  int face_check_responsibility_of_this_task(tessellation *T, int p1, int p2, struct state *st_L, struct state *st_R);
  double face_timestep(struct state *state_L, struct state *state_R, double *hubble_a, double *atime);
  void state_convert_to_local_frame(struct state *st, double *vel_face, double hubble_a, double atime);
  void face_do_time_extrapolation(struct state *delta, struct state *st, double atime);
  void face_do_spatial_extrapolation(struct state *delta, struct state *st, struct state *st_other);
  void face_do_spatial_extrapolation_single_quantity(double *delta, double st, double st_other, MySingle *grad, double *dx,
                                                     double *r);
  void face_add_extrapolations(struct state *st_face, struct state *delta_time, struct state *delta_space, struct fvs_stat *stat);
  void face_add_extrapolation(struct state *st_face, struct state *delta, struct fvs_stat *stat);
  void face_turn_velocities(struct state *st, struct geometry *geom);
  void face_turnback_velocities(struct state_face *st_face, struct geometry *geom);
#if defined(RIEMANN_HLLC) || defined(RIEMANN_HLLD)
  void flux_convert_to_lab_frame(struct state *st_L, struct state *st_R, double *vel_face, struct fluxes *flux);
#endif
  void face_turn_momentum_flux(struct fluxes *flux, struct geometry *geom);
  void face_set_scalar_states_and_fluxes(struct state *st_L, struct state *st_R, struct state_face *st_face, struct fluxes *flux);
  void face_get_fluxes(struct state *st_L, struct state *st_R, struct state_face *st_face, struct fluxes *flux, struct geometry *geom,
                       double *vel_face);
  void face_limit_fluxes(struct state *st_L, struct state *st_R, struct state *st_center_L, struct state *st_center_R,
                         struct fluxes *flux, double dt, double *count, double *count_reduced);
  void apply_flux_list(void);
  void fvs_initialize_statistics(struct fvs_stat *stat);
  void fvs_evaluate_statistics(struct fvs_stat *stat);

  /* hydro/riemann.c, hydro/riemann_hllc.c, hydro/riemann_hlld.c */
#if defined(RIEMANN_HLLC)
  double godunov_flux_3d_hllc(struct state *st_L, struct state *st_R, struct state_face *st_face, struct fluxes *flux);
#elif defined(RIEMANN_HLLD)
  double godunov_flux_3d_hlld(struct state *st_L, struct state *st_R, double *vel_face, struct state_face *st_face,
                              struct fluxes *flux);
#else
  double godunov_flux_3d(struct state *st_L, struct state *st_R, struct state_face *st_face);
  void sample_solution_vacuum_left_3d(double S, struct state *st_R, struct state_face *st_face);
  void sample_solution_vacuum_right_3d(double S, struct state *st_L, struct state_face *st_face);
  void sample_solution_vacuum_generate_3d(double S, struct state *st_L, struct state *st_R, struct state_face *st_face);
  void sample_solution_3d(double S, struct state *st_L, struct state *st_R, double Press, double Vel, struct state_face *st_face);
  int riemann(struct state *st_L, struct state *st_R, double *Press, double *Vel);
  void pressure_function(double P, struct state *st, double *F, double *FD);
  double guess_for_pressure(struct state *st_L, struct state *st_R);
#endif

  /* hydro/update_primitive_variables.c */
  void update_primitive_variables(void);
  void set_pressure_of_cell(int i);
  void set_pressure_of_cell_internal(particle_data *localP, sph_particle_data *localSphP, int i);
  void do_validity_checks(particle_data *localP, sph_particle_data *localSphP, int i, struct pv_update_data *pvd);
  void update_primitive_variables_single(particle_data *localP, sph_particle_data *localSphP, int i, struct pv_update_data *pvd);
  void update_internal_energy(particle_data *localP, sph_particle_data *localSphP, int i, struct pv_update_data *pvd);
  double get_sound_speed(int p);

#ifdef MHD
  /* hydro/mhd.c */
  void do_mhd_source_terms_first_half(void);
  void do_mhd_source_terms_second_half(void);
  void do_mhd_source_terms(void);
#endif /* #ifdef MHD */

#ifdef REFINEMENT
  /* mesh/refinement.c */
  char *FlagDoNotRefine       = NULL;
  int NeedDomainDecomposition = 0; /*!< GADGET-4: set if refinement has used up most of the free particle storage */
  void do_derefinements_and_refinements(void);
  void refinement_prepare(void);
  void refinement_cleanup(void);
  void move_collisionless_particle(int new_i, int old_i);
  void calculate_maxid(void);
  void ngb_update_rangebounds(int i, int *nchanged, int *nodelist, char *flag_changed);
  void ngb_finish_rangebounds_update(int nchanged, int *nodelist);
#endif

#if defined(REFINEMENT_SPLIT_CELLS) && !defined(ONEDIMS)
  /* mesh/criterion_refinement.c, mesh/voronoi/voronoi_refinement.c */
  int should_this_cell_be_split(int i);
  int can_this_cell_be_split(int i);
  int refine_criterion_default(int i);
  int refine_criterion_jeans_ref(int i);
  int jeans_refinement_criteria(int i);
#ifdef REFINEMENT_VOLUME_LIMIT
  int refine_criterion_volume(int i);
#endif
  void refine_add_ngb(int i, int j);
  int do_refinements(void);
#endif

  /*! \brief Allocates the neighbour tree of the cells.
   *
   *  New in GADGET-4 (M12). The neighbour tree of the cells has its own allocation factor, All.NgbTreeAllocFactor, as in
   *  AREPO (All.NgbTreeAllocFactor is set by GADGET-4 but otherwise unused): GADGET-4's tree code adapts All.TreeAllocFactor
   *  to the tree it has just built, and the gravity tree of all particles and the tree of the cells, which have different
   *  numbers of nodes per allowed index, would otherwise make each other's allocation too small or too large in turn, so
   *  that most constructions of either tree were repeated. The size of a tree does not change its nodes or their order.
   *  With refinement, the tree has room for the cells that refinement creates: indices of particles in the tree must be
   *  smaller than its MaxPart, and new cells are inserted into it as in AREPO, so it is allocated for MaxPartSph cells. (A
   *  negative argument, used after a restart, keeps the stored value.)
   */
  void treeallocate(int max_partindex, simparticles *Pptr, domain<simparticles> *Dptr)
  {
#if defined(REFINEMENT_SPLIT_CELLS) && !defined(ONEDIMS)
    if(max_partindex >= 0)
      max_partindex = Pptr->MaxPartSph;
#endif
    std::swap(All.TreeAllocFactor, All.NgbTreeAllocFactor);
    ngbtree::treeallocate(max_partindex, Pptr, Dptr);
    std::swap(All.TreeAllocFactor, All.NgbTreeAllocFactor);
#if defined(VORONOI_REPAIR_CONNECTIVITY)
    /* (M13) the domain decompositions of the simulation particles repair the list of connections of the cells
     * (domain::domain_decomposition(), mesh/voronoi/voronoi_dc_update.cc) */
    Dptr->VoronoiMesh = this;
#if defined(DEBUG_VORONOI_CONNECTIVITY) && (DEBUG_VORONOI_CONNECTIVITY >= 2)
    if(DC)
      DCCheckPending = 1; /* the next mesh is compared with a mesh built without the list */
#endif
#endif
  }

#if defined(VORONOI_REPAIR_CONNECTIVITY)
  /*! \brief Frees the neighbour tree of the cells (M13).
   *
   *  New in GADGET-4. With the repair of the list of connections, the list is kept through the domain decomposition and lies
   *  in front of the tree's non-movable blocks until the next call of this function; if it had to grow while they lay behind it,
   *  it was moved to the top of the memory stack (voronoi_grow_connectivity()), and its old block is freed here. The rebuild
   *  of the tree inside treebuild() calls the base class's treefree() directly, which is correct: it allocates the tree again
   *  at once.
   */
  void treefree(void)
  {
    ngbtree::treefree();
    voronoi_free_abandoned_connectivity();
  }
#endif

  /*! \brief Builds the neighbour tree of the cells with its own allocation factor (see treeallocate()); a construction
   *  that is repeated with a new size allocates the tree again within this call. */
  int treebuild(int ninsert, int *indexlist)
  {
    std::swap(All.TreeAllocFactor, All.NgbTreeAllocFactor);
    int ret = ngbtree::treebuild(ninsert, indexlist);
    std::swap(All.TreeAllocFactor, All.NgbTreeAllocFactor);
    return ret;
  }

#if defined(REFINEMENT_MERGE_CELLS) && !defined(ONEDIMS)
  /* mesh/criterion_derefinement.c, mesh/voronoi/voronoi_derefinement.c */
  int derefine_should_this_cell_be_merged(int i, int flag);
  int derefine_criterion_default(int i);
  int derefine_criterion_jeans_ref(int i);
  int jeans_derefinement_criteria(int i);
  void derefine_add_ngb(int edge, int i, int j, double area, int t, int nr);
  int do_derefinements(void);
  void derefine_apply_probe_list(void);
  void derefine_apply_flux_list(void);
  void derefine_exchange_flag(void);
#endif
};

#endif /* #ifdef VORONOI */

#endif /* MESH_H */
