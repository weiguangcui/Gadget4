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
 * \file        src/mhd.c
 * \date        05/2018
 * \brief       Source terms for MHD implementation needed for cosmological
 *              MHD equations as well as Powell source terms.
 * \details     contains functions:
 *                void do_mhd_source_terms_first_half(void)
 *                void do_mhd_source_terms_second_half(void)
 *                void do_mhd_source_terms(void)
 *                void do_mhd_powell_source_terms(void)
 *
 *
 * \par Port to GADGET-4
 *
 * Ported to GADGET-4 from AREPO (public version, commit 351aa81), file src/hydro/mhd.c (milestone M11b).
 * The functions are members of class voronoi (mesh/mesh.h). As in AREPO, sim::do_hydro_step_second_half() calls
 * do_mhd_source_terms_second_half() after the update of the primitive variables that closes a step, and
 * sim::do_hydro_step_first_half() calls do_mhd_source_terms_first_half() before the gradients of the next step (AREPO:
 * do_second_order_source_terms_second_half() and do_second_order_source_terms_first_half() in main/run.c).
 *
 * \par Major modifications and contributions:
 *
 * - DD.MM.YYYY Description
 * - 04.05.2018 Prepared file for public release -- Rainer Weinberger
 */

#include "gadgetconfig.h"

#if defined(VORONOI) && defined(MHD)

#include <math.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>

#include "../data/allvars.h"
#include "../data/dtypes.h"
#include "../data/simparticles.h"
#include "../logs/logs.h"
#include "../logs/timer.h"
#include "../mesh/mesh.h"
#include "../time_integration/driftfac.h"

/*! \brief First half of the MHD source terms.
 *
 *  Before hydrodynamics timestep.
 *
 *  \return void
 */
void voronoi::do_mhd_source_terms_first_half(void)
{
  do_mhd_source_terms();
  update_primitive_variables();
}

/*! \brief Second half of the MHD source terms.
 *
 *  After hydrodynamics timestep.
 *
 *  \return void
 */
void voronoi::do_mhd_source_terms_second_half(void)
{
  do_mhd_source_terms();
  update_primitive_variables();
}

/*! \brief Adds source terms of MHD equations in expanding spacetime (i.e.
 *         in cosmological simulations) to energy.
 *
 *  \return void
 */
void voronoi::do_mhd_source_terms(void)
{
  TIMER_START(CPU_MHD);

  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;

  if(All.ComovingIntegrationOn)
    {
      double atime    = All.Time;
      double hubble_a = Driftfac.hubble_function(atime);

      int idx, i;
      for(idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
        {
          i = Tp->TimeBinsHydro.ActiveParticleList[idx];
          if(i < 0)
            continue;

          double dt_cell = 0.5 * (P[i].getTimeBinHydro() ? (((integertime)1) << P[i].getTimeBinHydro()) : 0) * All.Timebase_interval /
                           hubble_a; /* half the timestep of the cell */
          SphP[i].Energy += dt_cell * 0.5 * (SphP[i].B[0] * SphP[i].B[0] + SphP[i].B[1] * SphP[i].B[1] + SphP[i].B[2] * SphP[i].B[2]) *
                            SphP[i].Volume * atime * hubble_a;
        }
    }

  TIMER_STOP(CPU_MHD);
}

#endif /* #if defined(VORONOI) && defined(MHD) */
