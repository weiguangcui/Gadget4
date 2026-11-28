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
 * \file        src/data/cell_data.h
 * \brief       defines the structure holding the hydrodynamic data of a single Voronoi cell
 * \details     Ported to GADGET-4 from AREPO (public version, commit 351aa81):
 *              struct sph_particle_data of src/main/allvars.h and struct grad_data of src/mesh/mesh.h.
 *
 *              With VORONOI this file takes the place of the SPH content of sph_particle_data.h. The type
 *              names stay sph_particle_data and sph_particle_data_hydrocore, so that the domain
 *              decomposition, the restart files and the memory handling, which treat the structure as
 *              opaque bytes, are unchanged. Quantities that also exist in SPH keep their SPH names
 *              (documentation/moving_mesh_design.md, section 7).
 *
 *              Not ported: the fields of AREPO's ADDBACKGROUNDGRID option.
 *
 *              New in GADGET-4: the fields of GADGET-4's cooling and star-formation module (Ne, Sfr, Metallicity,
 *              MassMetallicity, CoolHeat), with the same names as in SPH. The metallicity is advected with the gas
 *              as one of the scalars of hydro/scalars.cc (documentation/moving_mesh_design.md, section 13.1).
 */

#ifndef CELL_DATA_H
#define CELL_DATA_H

#include "gadgetconfig.h"

#include <math.h>

#include "../data/constants.h"
#include "../data/dtypes.h"
#ifdef MHD
#include "../data/allvars.h" /* (All.ComovingIntegrationOn and All.Time in get_sound_speed()) */
#endif

/* number of scalars that are advected with the mass flux (AREPO: allvars.h): the mass of high-resolution gas
 * (REFINEMENT_HIGH_RES_GAS, registered first, as in AREPO), the passive scalars, and, with STARFORMATION, the metallicity of
 * GADGET-4's star-formation model (registered last) */
#if defined(REFINEMENT_HIGH_RES_GAS) || defined(PASSIVE_SCALARS) || defined(STARFORMATION)

#ifdef REFINEMENT_HIGH_RES_GAS
#define COUNT_REFINE 1
#else /* #ifdef  REFINEMENT_HIGH_RES_GAS */
#define COUNT_REFINE 0
#endif /* #ifdef  REFINEMENT_HIGH_RES_GAS #else */

#ifdef PASSIVE_SCALARS
#define COUNT_PASSIVE_SCALARS PASSIVE_SCALARS
#else /* #ifdef PASSIVE_SCALARS */
#define COUNT_PASSIVE_SCALARS 0
#endif /* #ifdef PASSIVE_SCALARS #else */

#ifdef STARFORMATION
#define COUNT_METALLICITY 1
#else
#define COUNT_METALLICITY 0
#endif

#define MAXSCALARS (COUNT_REFINE + COUNT_PASSIVE_SCALARS + COUNT_METALLICITY)
#endif

#ifdef MAXSCALARS
/* table of the scalars that are advected with the mass flux (AREPO: mesh/mesh.h; filled by voronoi::init_scalars() in
 * hydro/scalars.cc). The variables stay global as in AREPO, because code outside the solver class needs them. */
#define SCALAR_TYPE_PASSIVE 0   /*!< only advection */
#define SCALAR_TYPE_SPECIES 1   /*!< species are normalised to guarantee sum{species}=1 */
#define SCALAR_TYPE_NORMALIZE 2 /*!< the same normalisation factor as for species is applied, but no contribution to sum{species} */

extern struct scalar_elements
{
  int type;           /*!< scalar type, determines whether a normalization is applied */
  size_t offset;      /*!< offset of the primitive quantity in the SphP struct */
  size_t offset_mass; /*!< offset of the conserved quantity in the SphP struct */
} scalar_elements[MAXSCALARS];

extern struct scalar_index
{
#ifdef REFINEMENT_HIGH_RES_GAS
  int HighResMass;
#endif /* #ifdef REFINEMENT_HIGH_RES_GAS */
#ifdef STARFORMATION
  int Metallicity; /*!< new in GADGET-4: metallicity of GADGET-4's star-formation model */
#endif
} ScalarIndex;

extern int N_Scalar; /*!< number of registered scalars */
#endif /* #ifdef MAXSCALARS */

/*! gradients of the primitive variables of a cell (AREPO: mesh.h) */
struct grad_data
{
  MySingle drho[3];

  MySingle dvel[3][3];
  MySingle dpress[3];

#ifdef MHD
  MySingle dB[3][3];
#endif /* #ifdef MHD */

#ifdef MAXSCALARS
  MySingle dscalars[MAXSCALARS][3];
#endif /* #ifdef MAXSCALARS */
};

/*! In this structure, the cell variables are put that GADGET-4's neighbour tree ships to other tasks
 *  (tree_fetch_foreign_nodes). The mesh code itself does not use this mechanism; it exchanges cell
 *  data explicitly (struct primexch in mesh.h).
 */
struct sph_particle_data_hydrocore
{
  MySingle Hsml;      /*!< auxiliary search radius for points around a delaunay triangle */
  MyFloat VelPred[3]; /*!< copy of the fluid velocity P.Vel (GADGET-4's tree-based timestep walk reads it under this name) */
  MySingle Csnd;      /*!< sound speed */
};

/*! Holds the data that is stored for each cell in addition to the collisionless variables. */
struct sph_particle_data : public sph_particle_data_hydrocore
{
  /* conserved variables */
  MyFloat Energy;
  MyFloat Momentum[3];
  MyFloat Volume;
  MyFloat OldMass;

  /* primitive variables */
  MyFloat Density;
  MyFloat Pressure; /*!< current pressure */
  MySingle Utherm;

#ifdef HIERARCHICAL_GRAVITY
  MySingle FullGravAccel[3];
#endif

  /* variables for mesh  */
  MyDouble Center[3];    /*!< center of mass of cell */
  MySingle VelVertex[3]; /*!< current vertex velocity (primitive variable) */

  MySingle MaxDelaunayRadius;
  MySingle SurfaceArea;

#if defined(REGULARIZE_MESH_FACE_ANGLE) || defined(OUTPUT_MESH_FACE_ANGLE)
  MySingle MaxFaceAngle;
#endif

  MySingle ActiveArea;

#ifdef ONEDIMS_SPHERICAL
  MyDouble ShellHalfWidth; /*!< new in GADGET-4: half the radial width of the shell of the cell, set with the mesh (AREPO
                                computes it from the faces of the mesh in get_cell_radius()) */
#endif

#if defined(OUTPUT_DIVVEL)
  MyFloat DivVel; /*!< divergence of the velocity field */
#endif

#if defined(REGULARIZE_MESH_CM_DRIFT_USE_SOUNDSPEED) || defined(OUTPUT_CURLVEL)
  MySingle CurlVel; /*!< magnitude of the curl of the velocity field */
#endif

  MySingle CurrentMaxTiStep;

#ifdef OUTPUT_SURFACE_AREA
  int CountFaces;
#endif

#if defined(REFINEMENT_SPLIT_CELLS)
  MySingle MinimumEdgeDistance;
#endif

  struct grad_data Grad;

  int first_connection;
  int last_connection;

#ifdef REFINEMENT_SPLIT_CELLS
  MySingle SepVector[3];
#endif

#ifdef REFINEMENT_VOLUME_LIMIT
  MyFloat MinNgbVolume;
#endif

#if defined(REFINEMENT_HIGH_RES_GAS)
  MyFloat HighResMass;    /*!< mass of high-resolution gas in the cell (conserved variable of an advected scalar) */
  MyFloat HighResDensity; /*!< its fraction of the mass of the cell (primitive variable; AREPO's name) */
  int AllowRefinement;    /*!< 0: the cell is neither refined nor derefined; otherwise 1 + 2 * number of splits since the start */
#endif /* #if defined(REFINEMENT_HIGH_RES_GAS) */

#ifdef MHD
  MyFloat B[3];          /*!< magnetic field (primitive variable; Heaviside-Lorentz units, i.e. without the factor sqrt(4 pi)) */
  MyFloat BConserved[3]; /*!< magnetic field times volume (conserved variable) */
  MyFloat DivB;          /*!< divergence of the magnetic field */
  MyFloat CurlB[3];      /*!< curl of the magnetic field */
#endif /* #ifdef MHD */

#ifdef PASSIVE_SCALARS
  MyFloat PScalars[PASSIVE_SCALARS];          /*!< passive scalars per unit mass (primitive variables) */
  MyFloat PConservedScalars[PASSIVE_SCALARS]; /*!< passive scalars times mass (conserved variables) */
#endif /* #ifdef PASSIVE_SCALARS */

  /* fields of GADGET-4's cooling and star-formation module, names as in SPH */
#ifdef STARFORMATION
  MyFloat Metallicity;     /*!< metal mass fraction (primitive variable of an advected scalar) */
  MyFloat MassMetallicity; /*!< metal mass (conserved variable of an advected scalar) */
  MyFloat Sfr;             /*!< star formation rate */
#endif

#ifdef COOLING
  MyFloat Ne; /*!< free electron fraction, relative to the hydrogen number density */
#endif

#ifdef OUTPUT_COOLHEAT
  MyFloat CoolHeat;
#endif

  double TimeLastPrimUpdate;

  /* accessors that generic GADGET-4 code calls on SphP */

  inline MyFloat get_sound_speed(void)
  {
    MyFloat csnd;

    if(Density > 0)
      csnd = sqrt(static_cast<MyReal>(GAMMA) * Pressure / Density);
    else
      csnd = 0;

#ifdef MHD
    /* as AREPO's get_sound_speed() (hydro/update_primitive_variables.c): an upper bound of the fast magnetosonic speed */
    double Bsqr = B[0] * B[0] + B[1] * B[1] + B[2] * B[2];
    if(All.ComovingIntegrationOn)
      Bsqr /= All.Time;
    csnd = sqrt(csnd * csnd + Bsqr / Density);
#endif /* #ifdef MHD */

    return csnd;
  }

  inline MyFloat get_Hsml() { return Hsml; }

  /*! pressure from density and specific internal energy (AREPO: set_pressure_of_cell_internal() in
   *  hydro/update_primitive_variables.c). Called by GADGET-4's cooling and star-formation module after it has
   *  changed Utherm through simparticles::set_entropy_from_utherm(); like AREPO's cooling, it leaves the sound
   *  speed to the next update of the primitive variables. */
  inline void set_thermodynamic_variables(void)
  {
    if(Utherm >= 0)
      Pressure = GAMMA_MINUS1 * Density * Utherm;
    else
      Pressure = 0;
  }

  /*! "radius" of the cell: the radius of a sphere (2D: circle, 1D: segment) with the volume of the cell
   *  (AREPO: get_cell_radius() in mesh/voronoi/voronoi.c) */
  inline double get_cell_radius(void)
  {
    double cellrad;

#ifdef TWODIMS
    cellrad = sqrt(Volume / M_PI);
#else /* #ifdef TWODIMS */
#ifdef ONEDIMS
#ifdef ONEDIMS_SPHERICAL
    cellrad = ShellHalfWidth;
#else  /* #ifdef ONEDIMS_SPHERICAL */
    cellrad = 0.5 * Volume;
#endif /* #ifdef ONEDIMS_SPHERICAL #else */
#else  /* #ifdef ONEDIMS */
    cellrad = pow(Volume * 3.0 / (4.0 * M_PI), 1.0 / 3);
#endif /* #ifdef ONEDIMS #else */
#endif /* #ifdef TWODIMS */
    return cellrad;
  }
};

#endif
