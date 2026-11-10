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
 *              Left out: the scalar tables (SCALAR_TYPE_*, scalar_elements; they come with
 *              hydro/scalars.cc), the flags of the reflective and outflow boundaries (not ported), and
 *              the struct members of AREPO's MHD, GODUNOV_STATS, ONEDIMS_SPHERICAL, OPTIMIZE_MEMORY_USAGE,
 *              VORONOI_BACKUP_RESTORE_FACE_AREAS and TETRA_INDEX_IN_FACE options.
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

#include "../data/cell_data.h"
#include "../data/constants.h"
#include "../data/dtypes.h"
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

/* number of gradients to be calculated: density, three velocity components, pressure (AREPO: allvars.h) */
#define MAXGRADIENTS 5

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

  MyFloat Pressure;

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

  double area;
  double cx, cy, cz; /* center-of-mass of face */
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

  MyIDType ID;

  double dtExtrapolation;
};

/*! state on a face determined by riemann solver */
struct state_face
{
  double rho;
  double velx, vely, velz;
  double press;
};

/*! flux through a face */
struct fluxes
{
  double mass;
  double momentum[3];
  double energy;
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
 *  State of the port: the class is a skeleton. The functions declared here are called at their places
 *  in the main loop, but the mesh construction and the finite-volume solver are not ported yet; all
 *  functions return at once if there are no gas cells, and mesh_init() stops runs that contain gas.
 */
class voronoi : public sph
{
 public:
  /* AREPO's global mesh variables */
  tessellation Mesh, DeRefMesh;

  int Nvc                   = 0;    /* number of connections */
  int MaxNvc                = 0;    /* maximum number of connections */
  int Largest_Nvc           = 0;
  connection *DC            = NULL; /* Connections */
  int FirstUnusedConnection = 0;

  /* start-up; has no direct counterpart in AREPO, where this is part of init() */
  void mesh_init(void);

  /* mesh/voronoi/voronoi.c */
  void create_mesh(void);
  void mesh_setup_exchange(void);
  void free_mesh(void);

  /* mesh/voronoi/voronoi_exchange.c */
  void exchange_primitive_variables(void);
  void exchange_primitive_variables_and_gradients(void);

  /* hydro/gradients.c, mesh/voronoi/voronoi_gradients_*.c */
  void calculate_gradients(void);

  /* mesh/set_vertex_velocities.c */
  void set_vertex_velocities(void);

  /* hydro/finite_volume_solver.c */
  void compute_interface_fluxes(tessellation *T);

  /* hydro/update_primitive_variables.c */
  void update_primitive_variables(void);

#ifdef REFINEMENT
  /* mesh/refinement.c */
  void do_derefinements_and_refinements(void);
#endif

 private:
  void not_ported_yet(const char *func);
};

#endif /* #ifdef VORONOI */

#endif /* MESH_H */
