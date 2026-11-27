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
 * \file        src/mesh/criterion_refinement.c
 * \date        05/2018
 * \brief       Criteria for the refinement of a cell.
 * \details     Routines which are checking whether a cell should be refined.
 *              contains functions:
 *                int should_this_cell_be_split(int i)
 *                static int can_this_cell_be_split(int i)
 *                static int refine_criterion_default(int i)
 *                static int refine_criterion_jeans_ref(int i)
 *                static int jeans_refinement_criteria(int i)
 *                static int refine_criterion_volume(int i)
 *
 * \par Port to GADGET-4
 *
 * Ported to GADGET-4 from AREPO (public version, commit 351aa81), file src/mesh/criterion_refinement.c.
 * The functions are members of class voronoi (mesh/mesh.h). The branches of AREPO's REFINEMENT_HIGH_RES_GAS option are
 * ported (M11).
 *
 * \par Major modifications and contributions:
 *
 * - DD.MM.YYYY Description
 * - 04.05.2018 Prepared file for public release -- Rainer Weinberger
 */

#include "gadgetconfig.h"

#if defined(VORONOI) && defined(REFINEMENT_SPLIT_CELLS) && !defined(ONEDIMS)

#include <gsl/gsl_linalg.h>
#include <gsl/gsl_math.h>
#include <math.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <algorithm>

#include "../data/allvars.h"
#include "../data/dtypes.h"
#include "../data/mymalloc.h"
#include "../data/simparticles.h"
#include "../domain/domain.h"
#include "../logs/logs.h"
#include "../logs/timer.h"
#include "../mesh/mesh.h"
#include "../mpi_utils/mpi_utils.h"
#include "../sort/cxxsort.h"
#include "../system/system.h"
#include "../time_integration/driftfac.h"

/*! \brief Should this cell be refined?
 *
 *  This function signals whether a cell needs further refinement. This needs
 *  to be adjusted according to the needs of the simulation in question.
 *
 *  \param[in] i Index of cell in P and SphP arrays.
 *
 *  \return Flag if this cell should be split.
 */
int voronoi::should_this_cell_be_split(int i)
{
  particle_data *P = Tp->P;

#ifdef REFINEMENT_MERGE_CELLS
  if(FlagDoNotRefine[i])
    return 0;
#endif /* #ifdef REFINEMENT_MERGE_CELLS */

  if(P[i].getMass() == 0 && P[i].ID.get() == 0) /* skip cells that have been swallowed or dissolved */
    return 0;

#if defined(REFINEMENT_VOLUME_LIMIT)
  sph_particle_data *SphP = Tp->SphP;

  double maxvolume = All.MaxVolume;
  double minvolume = All.MinVolume;

  if(SphP[i].Volume > 2. * maxvolume)
    if(can_this_cell_be_split(i))
      return 1;

  if(SphP[i].Volume < 2. * minvolume)
    return 0;

  if(refine_criterion_volume(i))
    if(can_this_cell_be_split(i))
      return 1;
#endif /* #if defined(REFINEMENT_VOLUME_LIMIT) */

  switch(All.RefinementCriterion) /* select the function that evaluates the refinement criterion */
    {
      case 0:
        return 0;
        break;

      case 1:
        return refine_criterion_default(i);
        break;

      case 2:
        return refine_criterion_jeans_ref(i);
        break;

      default:
        Terminate("invalid refinement criterion specified");
        break;
    }

  return 0;
}

/*
 * static functions; i.e. functions that are only called within this file
 */

/*! \brief Is cell round enough to be refined?
 *
 *  This function signals whether a cell is allowed refinement. A cell that
 *  is supposed to be refined needs to match certain roundness criteria, which
 *  are specified in this function.
 *
 *  \param[in] i Index of cell in P and SphP arrays.
 *
 *  \return Flag if this cell is allowed to be refined.
 */
int voronoi::can_this_cell_be_split(int i)
{
  sph_particle_data *SphP = Tp->SphP;

#ifdef REGULARIZE_MESH_FACE_ANGLE
  if(SphP[i].MaxFaceAngle < 1.5 * All.CellMaxAngleFactor)
    return 1;

#else  /* #ifdef REGULARIZE_MESH_FACE_ANGLE */
  double pos[3];
  Tp->intpos_to_pos(Tp->P[i].IntPos, pos);

  double dx      = nearest_x(pos[0] - SphP[i].Center[0]);
  double dy      = nearest_y(pos[1] - SphP[i].Center[1]);
  double dz      = nearest_z(pos[2] - SphP[i].Center[2]);
  double d       = sqrt(dx * dx + dy * dy + dz * dz);
  double cellrad = get_cell_radius(i);

  if(d < 2.0 * All.CellShapingFactor * cellrad) /* only refine cells which are reasonably 'round' */
    return 1;
#endif /* #ifdef REGULARIZE_MESH_FACE_ANGLE #else */

  return 0;
}

/*! \brief Default refinement criterion.
 *
 *  Checks if cell is within a factor of 2 of the target gas mass.
 *
 *  \param[in] i Index of cell in P and SphP arrays.
 *
 *  \return Flag if this cell should be refined.
 */
int voronoi::refine_criterion_default(int i)
{
  particle_data *P        = Tp->P;

#ifdef REFINEMENT_HIGH_RES_GAS
  if(Tp->SphP[i].AllowRefinement != 0)
#endif /* #ifdef REFINEMENT_HIGH_RES_GAS */
    if(can_this_cell_be_split(i) && P[i].getMass() > 2.0 * All.TargetGasMass)
      return 1;

  return 0; /* default is not to refine */
}

/*! \brief Jeans refinement criterion additional target mass criterion
 *
 *  Resolving the Jeans length is an additional criterion, apart from obeying
 *  the usual factor of 2 within a target mass criterion.
 *
 *  \param[in] i Index of cell in P and SphP arrays.
 *
 *  \return Flag if this cell should be refined.
 */
int voronoi::refine_criterion_jeans_ref(int i)
{
  particle_data *P        = Tp->P;

#ifdef REFINEMENT_HIGH_RES_GAS
  if(Tp->SphP[i].AllowRefinement != 0)
#endif /* #ifdef REFINEMENT_HIGH_RES_GAS */
    if(can_this_cell_be_split(i))
      {
        if(P[i].getMass() > 2.0 * All.TargetGasMass)
          return 1;

#ifdef JEANS_REFINEMENT
        return jeans_refinement_criteria(i);
#else  /* #ifdef JEANS_REFINEMENT */
        return 0;
#endif /* #ifdef JEANS_REFINEMENT #else */
      }

  return 0;
}

/*! \brief Refinement criterion according to Jeans stability of a cell.
 *
 *  The cell will be refined if the Jeans length is not resolved by
 *  JEANS_REFINEMENT cells.
 *
 *  \param[in] i Index of cell in P and SphP arrays.
 *
 *  \return Flag if this cell should be refined.
 */
int voronoi::jeans_refinement_criteria(int i)
{
#ifdef JEANS_REFINEMENT
  sph_particle_data *SphP = Tp->SphP;

  if(can_this_cell_be_split(i))
    {
      double jeans_number, jeans_length, sound_speed, dx;

      sound_speed  = sqrt(GAMMA * SphP[i].Pressure / SphP[i].Density);
      jeans_length = sqrt(M_PI / All.G / SphP[i].Density) * sound_speed;
      dx           = 2.0 * get_cell_radius(i);
      jeans_number = jeans_length / dx;

      if(jeans_number < JEANS_REFINEMENT)
        {
          return 1;
        }
    }
#endif /* #ifdef JEANS_REFINEMENT */

  return 0;
}

#ifdef REFINEMENT_VOLUME_LIMIT
/*! \brief Refinement criterion for based on the minimum volume of a
 *  neighboring cell.
 *
 *  This criterion is supposed to avoid sudden jumps in resolution which lead
 *  to an inaccurate result. Each cell that has a volume larger than a
 *  specified factor times the minimum volume of all neighboring cells will be
 *  refined. This also includes a global absolute minimum and maximum volume.
 *
 *  \param[in] i Index of cell in P and SphP arrays.
 *
 *  \return Flag if this cell should be refined.
 */
int voronoi::refine_criterion_volume(int i)
{
  sph_particle_data *SphP = Tp->SphP;

  if(All.MaxVolumeDiff > 0 && SphP[i].Volume > All.MaxVolumeDiff * SphP[i].MinNgbVolume)
    {
#ifdef REGULARIZE_MESH_FACE_ANGLE
      if(SphP[i].MaxFaceAngle < 1.5 * All.CellMaxAngleFactor)
        return 1;
#else  /* #ifdef REGULARIZE_MESH_FACE_ANGLE */

      double pos[3];
      Tp->intpos_to_pos(Tp->P[i].IntPos, pos);

      double dx      = nearest_x(pos[0] - SphP[i].Center[0]);
      double dy      = nearest_y(pos[1] - SphP[i].Center[1]);
      double dz      = nearest_z(pos[2] - SphP[i].Center[2]);
      double d       = sqrt(dx * dx + dy * dy + dz * dz);
      double cellrad = get_cell_radius(i);

      if(d < 2.0 * All.CellShapingFactor * cellrad) /* only refine cells which are reasonably 'round' */
        return 1;
#endif /* #ifdef REGULARIZE_MESH_FACE_ANGLE #else */
    }

  return 0;
}
#endif /* #ifdef REFINEMENT_VOLUME_LIMIT */

#endif /* #if defined(VORONOI) && defined(REFINEMENT_SPLIT_CELLS) && !defined(ONEDIMS) */
