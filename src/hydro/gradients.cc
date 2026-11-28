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
 * \file        src/gradients.c
 * \date        05/2018
 * \brief       Routines to initialize gradient data.
 * \details     contains functions:
 *                void init_gradients()
 *                void gradient_init(MyFloat * addr, MyFloat * addr_exch,
 *                  MySingle * addr_grad, int type)
 *
 * \par Port to GADGET-4
 *
 * Ported to GADGET-4 from AREPO (public version, commit 351aa81), file src/hydro/gradients.c.
 * init_gradients() and gradient_init() are members of class voronoi (mesh/mesh.h), as are AREPO's global
 * variables N_Grad, grad_elements[], GDensity, GVelx, GVely, GVelz, GPressure and GUtherm. The offsets of the
 * fields are taken from file-local objects instead of the global arrays P, SphP and PrimExch. The gradients of AREPO's MHD
 * option are ported (M11b).
 *
 * \par Major modifications and contributions:
 *
 * - DD.MM.YYYY Description
 * - 05.05.2018 Prepared file for public release -- Rainer Weinberger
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

/* N_Grad, grad_elements[] and the pointers GDensity, GVelx, ... are members of class voronoi (mesh/mesh.h) */

/* GADGET-4: the offsets of the fields are taken from these objects, because the arrays P, SphP and PrimExch of the
 * simulation need not be allocated when the gradients are registered. (PrimExch is a member of class voronoi, so the
 * functions below refer to the object of this file through a local pointer of the same name.) */
static particle_data P[1];
static sph_particle_data SphP[1];
static struct primexch PrimExchRef[1];

/*! \brief Initializes all gradient fields.
 *
 *  Density, velocity, pressure and if needed magnetic fields and passive
 *  scalars.
 *
 *  \return void
 */
void voronoi::init_gradients()
{
  struct primexch *PrimExch = PrimExchRef;

  N_Grad = 0;

  gradient_init(&SphP[0].Density, &PrimExch[0].Density, SphP[0].Grad.drho, GRADIENT_TYPE_DENSITY);

  gradient_init(&P[0].Vel[0], &PrimExch[0].VelGas[0], SphP[0].Grad.dvel[0], GRADIENT_TYPE_VELX);
  gradient_init(&P[0].Vel[1], &PrimExch[0].VelGas[1], SphP[0].Grad.dvel[1], GRADIENT_TYPE_VELY);
  gradient_init(&P[0].Vel[2], &PrimExch[0].VelGas[2], SphP[0].Grad.dvel[2], GRADIENT_TYPE_VELZ);

  gradient_init(&SphP[0].Pressure, &PrimExch[0].Pressure, SphP[0].Grad.dpress, GRADIENT_TYPE_PRESSURE);

#ifdef MHD
  gradient_init(&SphP[0].B[0], &PrimExch[0].B[0], SphP[0].Grad.dB[0], GRADIENT_TYPE_NORMAL);
  gradient_init(&SphP[0].B[1], &PrimExch[0].B[1], SphP[0].Grad.dB[1], GRADIENT_TYPE_NORMAL);
  gradient_init(&SphP[0].B[2], &PrimExch[0].B[2], SphP[0].Grad.dB[2], GRADIENT_TYPE_NORMAL);
#endif /* #ifdef MHD */

#ifdef MAXSCALARS
  MyFloat *addr;

  for(int k = 0; k < N_Scalar; k++)
    {
      addr = (MyFloat *)(((char *)(&SphP[0])) + scalar_elements[k].offset);
      gradient_init(addr, &PrimExch[0].Scalars[k], SphP[0].Grad.dscalars[k], GRADIENT_TYPE_NORMAL);
    }
#endif /* #ifdef MAXSCALARS */

  D->mpi_printf("INIT: %d/%d Gradients used.\n", N_Grad, MAXGRADIENTS);
}

/*! \brief Initialize a gradient field.
 *
 *  Each time this initialization routine is called, the global variable
 *  NGrad is incremented by 1.
 *
 *  \param[in] addr Pointer to element in SphP[0] struct (for Vel in P[0])
 *  \param[in] addr_exch Pointer to element in PrimExch[0] struct
 *  \param[in] addr_grad Pointer to element in SphP[0].Grad struct
 *  \param[in] type Type of gradient
 *
 *  \return void
 */
void voronoi::gradient_init(MyFloat *addr, MyFloat *addr_exch, MySingle *addr_grad, int type)
{
  struct primexch *PrimExch = PrimExchRef;

  if(N_Grad == MAXGRADIENTS)
    {
      D->mpi_printf("Failed to register gradient, maximum of %d already reached\n", MAXGRADIENTS);
      Terminate("MAXGRADIENTS reached");
    }

  grad_elements[N_Grad].type = type;

  if((type == GRADIENT_TYPE_VELX) || (type == GRADIENT_TYPE_VELY) || (type == GRADIENT_TYPE_VELZ))
    {
      /* basic structure is P */
      grad_elements[N_Grad].offset = ((char *)addr) - ((char *)&P[0]);
    }
  else
    {
      /* basic structure is SphP */
      grad_elements[N_Grad].offset = ((char *)addr) - ((char *)&SphP[0]);
    }

  grad_elements[N_Grad].offset_exch = ((char *)addr_exch) - ((char *)&PrimExch[0]);
  grad_elements[N_Grad].offset_grad = ((char *)addr_grad) - ((char *)&(SphP[0].Grad));

  switch(type)
    {
      case GRADIENT_TYPE_VELX:
        GVelx = &grad_elements[N_Grad];
        break;
      case GRADIENT_TYPE_VELY:
        GVely = &grad_elements[N_Grad];
        break;
      case GRADIENT_TYPE_VELZ:
        GVelz = &grad_elements[N_Grad];
        break;
      case GRADIENT_TYPE_DENSITY:
        GDensity = &grad_elements[N_Grad];
        break;
      case GRADIENT_TYPE_PRESSURE:
        GPressure = &grad_elements[N_Grad];
        break;
      case GRADIENT_TYPE_UTHERM:
        GUtherm = &grad_elements[N_Grad];
        break;
      default:
        break;
    }

  N_Grad++;
}

#endif /* #if defined(VORONOI) */
