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
 * \file        src/update_primitive_variables.c
 * \date        05/2018
 * \brief       Routines to recover the primitive hydrodynamical variables from
 *              the conserved ones.
 * \details     contains functions:
 *                void update_primitive_variables(void)
 *                void set_pressure_of_cell(int i)
 *                void set_pressure_of_cell_internal(struct particle_data
 *                  *localP, sph_particle_data *localSphP, int i)
 *                void do_validity_checks(particle_data *localP, struct
 *                  sph_particle_data *localSphP, int i, struct pv_update_data
 *                  *pvd)
 *                void update_primitive_variables_single(struct particle_data
 *                  *localP, sph_particle_data *localSphP, int i,
 *                  struct pv_update_data *pvd)
 *                void update_internal_energy(particle_data *localP,
 *                  sph_particle_data *localSphP, int i, struct
 *                  pv_update_data *pvd)
 *                double get_sound_speed(int p)
 *
 *
 * \par Port to GADGET-4
 *
 * Ported to GADGET-4 from AREPO (public version, commit 351aa81), file src/hydro/update_primitive_variables.c.
 * The functions are members of class voronoi (mesh/mesh.h), as is AREPO's global variable EgyInjection.
 * update_primitive_variables() also sets the fields Csnd and VelPred of a cell, which GADGET-4's
 * neighbour tree reads.
 * Left out: the branches of AREPO's ISOTHERM_EQS, MESHRELAX and
 * ENFORCE_JEANS_STABILITY_OF_CELLS options. The branches of MHD are ported (M11b).
 *
 * \par Major modifications and contributions:
 *
 * - DD.MM.YYYY Description
 * - 11.05.2018 Prepared file for public release -- Rainer Weinberger
 */

#include "gadgetconfig.h"

#if defined(VORONOI)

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

/*! \brief Main routine to update the primitive hydrodynamics variables from
 *         the conserved ones.
 *
 *  Note that the primitive variables are inconsistent with the (new)
 *  conserved variables after the hydro integration up to the point this
 *  function is called.
 *
 *  \return void
 */
void voronoi::update_primitive_variables(void)
{
  if(Tp->TotNumGas == 0)
    return;

  TIMER_START(CPU_CELL_UPDATES);

  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;

  struct pv_update_data pvd;
  int idx, i;

  if(All.ComovingIntegrationOn)
    {
      pvd.atime    = All.Time;
      pvd.hubble_a = Driftfac.hubble_function(All.Time);
      pvd.a3inv    = 1 / (All.Time * All.Time * All.Time);
    }
  else
    pvd.atime = pvd.hubble_a = pvd.a3inv = 1.0;

  for(idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
    {
      i = Tp->TimeBinsHydro.ActiveParticleList[idx];
      if(i < 0)
        continue;

      do_validity_checks(P, SphP, i, &pvd);

      update_primitive_variables_single(P, SphP, i, &pvd);

      update_internal_energy(P, SphP, i, &pvd);

      set_pressure_of_cell_internal(P, SphP, i); /* calculate the pressure from Density and Utherm (and composition) */

      SphP[i].OldMass = P[i].getMass();

      SphP[i].TimeLastPrimUpdate = All.Time;

      /* GADGET-4: the neighbour tree reads the sound speed and the fluid velocity of a cell from these fields */
      SphP[i].Csnd = get_sound_speed(i);
      for(int j = 0; j < 3; j++)
        SphP[i].VelPred[j] = P[i].Vel[j];
    }

  TIMER_STOP(CPU_CELL_UPDATES);
}

/*! \brief Wrapper function to calculate pressure of a cell from its internal
 *         energy.
 *
 *  \param[in] i Index of cell in P and SphP arrays.
 *
 *  \return void
 */
void voronoi::set_pressure_of_cell(int i) { set_pressure_of_cell_internal(Tp->P, Tp->SphP, i); }

/*! \brief Function to calculate pressure from other hydrodynamics quantities.
 *
 *  How this is done depends on the adiabatic index and potentially on sub-
 *  resolution physics. Note that this is just the thermal pressure (i.e. not
 *  including magnetic fields).
 *
 *  \param[in] localP Pointer to particle data array.
 *  \param[in,out] localSphP Pointer to cell data array.
 *  \param[in] i Index in localP and localSphP arrays.
 *
 *  \return void
 */
void voronoi::set_pressure_of_cell_internal(particle_data *localP, sph_particle_data *localSphP, int i)
{
  /* AREPO's body of this function is the accessor of the cell structure (data/cell_data.h), which GADGET-4's
   * cooling and star-formation module calls as well */
  localSphP[i].set_thermodynamic_variables();
}

/*! \brief Validity checks for a gas cell.
 *
 *  So far, only a positive mass constraint implemented. Terminates if not
 *  successful.
 *
 *  \param[in] localP Pointer to particle data array
 *  \param[in,out] localSphP Pointer to cell data array
 *  \param[in] i Index in localP and localSphP arrays
 *  \param[in] pvd (unused)
 *
 *  \return void
 */
void voronoi::do_validity_checks(particle_data *localP, sph_particle_data *localSphP, int i, struct pv_update_data *pvd)
{
  if(localP[i].getMass() < 0)
    {
      double pos[3];
      Tp->intpos_to_pos(localP[i].IntPos, pos);

      printf("very bad...i=%d ID=%lld mass=%g oldMass=%g utherm=%g pos=%g|%g|%g\n", i, (long long)localP[i].ID.get(),
             (double)localP[i].getMass(), (double)localSphP[i].OldMass, (double)localSphP[i].Utherm, pos[0], pos[1], pos[2]);

      Terminate("stop");
    }
}

/*! \brief Updates primitive variables in a specified cell.
 *
 *  \param[in] localP Pointer to particle data array.
 *  \param[in,out] localSphP Pointer to cell data array.
 *  \param[in] i Index of cell in localP and localSphP arrays.
 *  \param[in] pvd additional data that is needed for update (e.g. cosmological
 *             factors).
 *
 *  \return void
 */
void voronoi::update_primitive_variables_single(particle_data *localP, sph_particle_data *localSphP, int i,
                                       struct pv_update_data *pvd)
{
  localSphP[i].Density = localP[i].getMass() / localSphP[i].Volume;

  if(localP[i].getMass() > 0)
    {
      localP[i].Vel[0] = localSphP[i].Momentum[0] / localP[i].getMass();
      localP[i].Vel[1] = localSphP[i].Momentum[1] / localP[i].getMass();
      localP[i].Vel[2] = localSphP[i].Momentum[2] / localP[i].getMass();

#ifdef MAXSCALARS
      for(int k = 0; k < N_Scalar; k++)
        {
          *(MyFloat *)(((char *)(&localSphP[i])) + scalar_elements[k].offset) =
              *(MyFloat *)(((char *)(&localSphP[i])) + scalar_elements[k].offset_mass) / localP[i].getMass();
        }
#endif /* #ifdef MAXSCALARS */

#ifdef MHD
      localSphP[i].B[0] = localSphP[i].BConserved[0] / localSphP[i].Volume;
      localSphP[i].B[1] = localSphP[i].BConserved[1] / localSphP[i].Volume;
      localSphP[i].B[2] = localSphP[i].BConserved[2] / localSphP[i].Volume;
#endif /* #ifdef MHD */
    }
  else /* P[i].Mass <= 0 */
    {
      localP[i].Vel[0] = 0;
      localP[i].Vel[1] = 0;
      localP[i].Vel[2] = 0;

#ifdef MAXSCALARS
      for(int k = 0; k < N_Scalar; k++)
        *(MyFloat *)(((char *)(&localSphP[i])) + scalar_elements[k].offset) = 0;
#endif /* #ifdef MAXSCALARS */
    }
}

/*! \brief Updates the internal energy field in a specified cell
 *
 *  \param[in] localP Pointer to particle data array
 *  \param[in,out] localSphP Pointer to cell data array
 *  \param[in] i Index of cell in localP and localSphP arrays
 *  \param[in] pvd additional data that is needed for update (e.g. cosmological
 *             factors)
 *
 *  \return void
 */
void voronoi::update_internal_energy(particle_data *localP, sph_particle_data *localSphP, int i, struct pv_update_data *pvd)
{
  double ulimit;

  if(localP[i].getMass() > 0)
    {
      localSphP[i].Utherm =
          (localSphP[i].Energy / localP[i].getMass() -
           0.5 * (localP[i].Vel[0] * localP[i].Vel[0] + localP[i].Vel[1] * localP[i].Vel[1] + localP[i].Vel[2] * localP[i].Vel[2])) /
          (pvd->atime * pvd->atime);

#ifdef MHD
      localSphP[i].Utherm -=
          0.5 *
          (localSphP[i].B[0] * localSphP[i].B[0] + localSphP[i].B[1] * localSphP[i].B[1] + localSphP[i].B[2] * localSphP[i].B[2]) /
          localSphP[i].Density / pvd->atime;
#endif /* #ifdef MHD */

      ulimit = All.MinEgySpec;

      if(localSphP[i].Utherm < ulimit)
        {
          EgyInjection -= localSphP[i].Energy;

          localSphP[i].Utherm = ulimit;

          localSphP[i].Energy =
              pvd->atime * pvd->atime * localP[i].getMass() * localSphP[i].Utherm +
              0.5 * localP[i].getMass() *
                  (localP[i].Vel[0] * localP[i].Vel[0] + localP[i].Vel[1] * localP[i].Vel[1] + localP[i].Vel[2] * localP[i].Vel[2]);

#ifdef MHD
          localSphP[i].Energy +=
              0.5 *
              (localSphP[i].B[0] * localSphP[i].B[0] + localSphP[i].B[1] * localSphP[i].B[1] + localSphP[i].B[2] * localSphP[i].B[2]) *
              localSphP[i].Volume * pvd->atime;
#endif /* #ifdef MHD */

          EgyInjection += localSphP[i].Energy;
        }
    }
  else
    localSphP[i].Utherm = 0;

  if(localSphP[i].Density < All.LimitUBelowThisDensity && localSphP[i].Utherm > All.LimitUBelowCertainDensityToThisValue)
    {
      localSphP[i].Utherm = All.LimitUBelowCertainDensityToThisValue;
      localSphP[i].Energy =
          pvd->atime * pvd->atime * localP[i].getMass() * localSphP[i].Utherm +
          0.5 * localP[i].getMass() *
              (localP[i].Vel[0] * localP[i].Vel[0] + localP[i].Vel[1] * localP[i].Vel[1] + localP[i].Vel[2] * localP[i].Vel[2]);
#ifdef MHD
      localSphP[i].Energy +=
          0.5 *
          (localSphP[i].B[0] * localSphP[i].B[0] + localSphP[i].B[1] * localSphP[i].B[1] + localSphP[i].B[2] * localSphP[i].B[2]) *
          localSphP[i].Volume * pvd->atime;
#endif /* #ifdef MHD */
    }

  if(localSphP[i].Utherm < 0)
    {
      printf("negative utherm %g\n", (double)localSphP[i].Utherm);
      Terminate("stop");
    }

}

/*! \brief Calculates the sound speed of a specified cell
 *
 *  Depends on equation of state and potential sub-resolution physics.
 *
 *  \param[in] p Index of gas cell in P and SphP arrays
 *
 *  \return Sound speed
 */
double voronoi::get_sound_speed(int p)
{
  sph_particle_data *SphP = Tp->SphP;

  double csnd;

  double gamma;
  gamma = GAMMA;

  if(SphP[p].Density > 0)
    csnd = sqrt(gamma * SphP[p].Pressure / SphP[p].Density);
  else
    csnd = 0;

#ifdef MHD
  /* for MHD, this is an upper bound to the signal velocity
     to do it more precisely, the magnet field in normal direction to the
     interfaces has to be taken into account */
  double Bsqr = SphP[p].B[0] * SphP[p].B[0] + SphP[p].B[1] * SphP[p].B[1] + SphP[p].B[2] * SphP[p].B[2];
  if(All.ComovingIntegrationOn)
    Bsqr /= All.Time;
  csnd = sqrt(csnd * csnd + Bsqr / SphP[p].Density);
#endif /* #ifdef MHD */

  return csnd;
}

#endif /* #if defined(VORONOI) */
