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
 * \file        src/mesh/voronoi/voronoi_gradients.c
 * \date        05/2018
 * \brief       Algorithms to calculate the gradients in 1d simulations.
 * \details     contains functions:
 *                double getValue(int i, int k)
 *                void calculate_gradients(void)
 *                void compute_divvel()
 *
 * \par Port to GADGET-4
 *
 * Ported to GADGET-4 from AREPO (public version, commit 351aa81), file src/mesh/voronoi/voronoi_gradients_onedims.c.
 * The functions are members of class voronoi (mesh/mesh.h). The position of a cell is taken from its
 * point in the mesh, where AREPO reads P[i].Pos[0]. compute_divvel() uses the two faces of the cell;
 * AREPO's indices are off by one there and leave the array for the first cell (no effect on the result,
 * because all face areas are 1; with ONEDIMS_SPHERICAL the areas differ and AREPO's value is off). Left out: the reflective
 * boundaries; the boundary branches that AREPO shares between them and ONEDIMS_SPHERICAL are ported for the latter (M11).
 *
 * \par Major modifications and contributions:
 *
 * - DD.MM.YYYY Description
 * - 23.05.2018 Prepared file for public release -- Rainer Weinberger
 */

#include "gadgetconfig.h"

#if defined(VORONOI) && defined(ONEDIMS)

#include <math.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <algorithm>

#include "../../data/allvars.h"
#include "../../data/dtypes.h"
#include "../../data/mymalloc.h"
#include "../../data/simparticles.h"
#include "../../domain/domain.h"
#include "../../logs/logs.h"
#include "../../logs/timer.h"
#include "../../mesh/mesh.h"
#include "../../system/system.h"

/*! \brief Gets a value of a quantity.
 *
 *  \param[i] i Index of cell in P and SphP array.
 *  \param[i] k Index in grad_elements array (determines which quantity).
 *
 *  \return value
 */
double voronoi::getValue(int i, int k)
{
  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;

  if((grad_elements[k].type == GRADIENT_TYPE_VELX) || (grad_elements[k].type == GRADIENT_TYPE_VELY) ||
     (grad_elements[k].type == GRADIENT_TYPE_VELZ))
    return *(MyFloat *)(((char *)(&P[i])) + grad_elements[k].offset);
  else
    return *(MyFloat *)(((char *)(&SphP[i])) + grad_elements[k].offset);
}

/*! \brief Calculates gradients in a 1d simulation.
 *
 *  \return void
 */
void voronoi::calculate_gradients(void)
{
  if(Tp->TotNumGas == 0)
    return;

  TIMER_START(CPU_GRADIENTS);

  sph_particle_data *SphP = Tp->SphP;

  D->mpi_printf("Calculating 1D gradients...\n");

  int idx, i, k;
  for(idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
    {
      i = Tp->TimeBinsHydro.ActiveParticleList[idx];
      if(i < 0)
        continue;

      for(k = 0; k < N_Grad; k++)
        {
          double Value = getValue(i, k);
          double Pos   = Mesh.DP[i].x; /* GADGET-4: the position of the point in the mesh, where AREPO reads P[i].Pos[0] */

#ifdef ONEDIMS_SPHERICAL /* (AREPO: also with REFLECTIVE_X, which is not ported) */
          if(i == 0 || i == Tp->NumGas - 1)
            {
              MySingle *data = (MySingle *)(((char *)(&(SphP[i].Grad))) + grad_elements[k].offset_grad);
              memset(data, 0, 3 * sizeof(MySingle));
              continue;
            }
#endif /* #ifdef ONEDIMS_SPHERICAL */
          /* if we get here, we have periodic boundary conditions or are not at the boundaries */
          double ValueL, ValueR;

          if(i == 0)
            ValueL = getValue(Tp->NumGas - 1, k);
          else
            ValueL = getValue(i - 1, k);

          if(i == Tp->NumGas - 1)
            ValueR = getValue(0, k);
          else
            ValueR = getValue(i + 1, k);

          double PosL = Mesh.DP[i - 1].x;
          double PosR = Mesh.DP[i + 1].x;

          double grad = (ValueL - ValueR) / (PosL - PosR);

          MySingle *data = (MySingle *)(((char *)(&(SphP[i].Grad))) + grad_elements[k].offset_grad);
          data[0]        = grad;
          data[1]        = 0;
          data[2]        = 0;

          double ValueMin = std::min<double>(ValueL, ValueR);
          double ValueMax = std::max<double>(ValueL, ValueR);

          if(Value + grad * (PosL - Pos) < ValueMin)
            {
              if(ValueMin < Value)
                grad = (ValueMin - Value) / (PosL - Pos);
              else
                grad = 0.;
            }

          if(Value + grad * (PosL - Pos) > ValueMax)
            {
              if(ValueMax > Value)
                grad = (ValueMax - Value) / (PosL - Pos);
              else
                grad = 0.;
            }

          if(Value + grad * (PosR - Pos) < ValueMin)
            {
              if(ValueMin < Value)
                grad = (ValueMin - Value) / (PosR - Pos);
              else
                grad = 0.;
            }

          if(Value + grad * (PosR - Pos) > ValueMax)
            {
              if(ValueMax > Value)
                grad = (ValueMax - Value) / (PosR - Pos);
              else
                grad = 0.;
            }

          data[0] = grad;
        }
    }

#ifdef OUTPUT_DIVVEL
  compute_divvel();
#endif /* #ifdef OUTPUT_DIVVEL */

  TIMER_STOP(CPU_GRADIENTS);
}

#ifdef OUTPUT_DIVVEL
/*! \brief Calculates velocity divergence in 1d simulation.
 *
 *  Using Gauss' theorem.
 *
 *  \return void
 */
void voronoi::compute_divvel()
{
  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;

  face *VF = Mesh.VF;
  double VelxL, VelxR;

  int idx, i;
  for(idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
    {
      i = Tp->TimeBinsHydro.ActiveParticleList[idx];
      if(i < 0)
        continue;

      if(i == 0)
        {
#ifdef ONEDIMS_SPHERICAL
          VelxL = P[i].Vel[0];
#else  /* #ifdef ONEDIMS_SPHERICAL */
          VelxL = P[Tp->NumGas - 1].Vel[0];
#endif /* #ifdef ONEDIMS_SPHERICAL #else */
        }
      else
        VelxL = P[i - 1].Vel[0];

      if(i == Tp->NumGas - 1)
        {
#ifdef ONEDIMS_SPHERICAL
          VelxR = P[i].Vel[0];
#else  /* #ifdef ONEDIMS_SPHERICAL */
          VelxR = P[0].Vel[0];
#endif /* #ifdef ONEDIMS_SPHERICAL #else */
        }
      else
        VelxR = P[i + 1].Vel[0];

      /* GADGET-4: the faces of cell i are VF[i] (left) and VF[i + 1] (right). AREPO reads VF[i] and VF[i - 1] here, which
       * is outside of the array for i = 0. All face areas are 1 in 1D, so that the result is the same. */
      SphP[i].DivVel = 0.5 * (VF[i + 1].area * VelxR - VF[i].area * VelxL) / SphP[i].Volume;
    }
}
#endif /* #ifdef OUTPUT_DIVVEL */

#endif /* #if defined(VORONOI) && defined(ONEDIMS) */
