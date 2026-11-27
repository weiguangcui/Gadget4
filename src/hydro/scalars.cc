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
 * \file        src/scalars.c
 * \date        05/2018
 * \brief       Routines to initialize passive scalars which are advected with
 *              the fluid.
 * \details     contains functions:
 *                void init_scalars()
 *                int scalar_init(MyFloat * addr, MyFloat * addr_mass, int
 *                  type)
 *
 * \par Port to GADGET-4
 *
 * Ported to GADGET-4 from AREPO (public version, commit 351aa81), file src/hydro/scalars.c.
 * init_scalars() and scalar_init() are members of class voronoi (mesh/mesh.h). AREPO's global variables
 * N_Scalar, scalar_elements[] and ScalarIndex stay global (declared in data/cell_data.h), because code outside
 * the solver class (star formation, simparticles::scale_mass_of_cell()) needs them as well. The offsets of the
 * fields are taken from a file-local object instead of the global array SphP.
 *
 * New in GADGET-4: with STARFORMATION, the metallicity of GADGET-4's star-formation model (SphP.Metallicity and
 * SphP.MassMetallicity) is registered as a passive scalar, so that metals move with the gas
 * (documentation/moving_mesh_design.md, section 13.1). The scalar of AREPO's REFINEMENT_HIGH_RES_GAS option is ported (M11).
 *
 * \par Major modifications and contributions:
 *
 * - DD.MM.YYYY Description
 * - 06.05.2018 Prepared file for public release -- Rainer Weinberger
 */

#include "gadgetconfig.h"

#if defined(VORONOI)

#include <math.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../data/allvars.h"
#include "../data/dtypes.h"
#include "../data/simparticles.h"
#include "../domain/domain.h"
#include "../mesh/mesh.h"
#include "../system/system.h"

#ifdef MAXSCALARS
int N_Scalar = 0;
struct scalar_elements scalar_elements[MAXSCALARS];
struct scalar_index ScalarIndex;

static sph_particle_data SphPRef[1];
#endif /* #ifdef MAXSCALARS */

/*! \brief Main routine to initialize passive scalar quantities.
 *
 *  \return void
 */
void voronoi::init_scalars()
{
#ifdef MAXSCALARS
  sph_particle_data *SphP = SphPRef;

  N_Scalar = 0;

#if defined(REFINEMENT_HIGH_RES_GAS)
  ScalarIndex.HighResMass = scalar_init(&SphP[0].HighResDensity, &SphP[0].HighResMass, SCALAR_TYPE_PASSIVE);
  if(ScalarIndex.HighResMass == -1)
    Terminate("ScalarIndex.HighResMass initialized incorrectly\n");
#endif /* #if defined(REFINEMENT_HIGH_RES_GAS) */

#ifdef PASSIVE_SCALARS
  for(int i = 0; i < PASSIVE_SCALARS; i++)
    {
      scalar_init(&SphP[0].PScalars[i], &SphP[0].PConservedScalars[i], SCALAR_TYPE_PASSIVE);
    }
#endif /* #ifdef PASSIVE_SCALARS */

#ifdef STARFORMATION
  /* new in GADGET-4 */
  ScalarIndex.Metallicity = scalar_init(&SphP[0].Metallicity, &SphP[0].MassMetallicity, SCALAR_TYPE_PASSIVE);
  if(ScalarIndex.Metallicity == -1)
    Terminate("ScalarIndex.Metallicity initialized incorrectly\n");
#endif /* #ifdef STARFORMATION */

  D->mpi_printf("INIT: %d/%d Scalars used.\n", N_Scalar, MAXSCALARS);
#endif /* MAXSCALARS */
}

/*! \brief Initialize a specific scalar property.
 *
 *  \param[in] addr Pointer to (primitive) scalar in SphP[0] struct.
 *  \param[in] addr_mass Pointer to conserved scalar quantity in SphP[0].
 *  \param[in] type Type of scalar (e.g. SCALAR_TYPE_PASSIVE for passive
 *             scalar)
 *
 *  \return Number of scalars - 1
 */
int voronoi::scalar_init(MyFloat *addr, MyFloat *addr_mass, int type)
{
#ifdef MAXSCALARS
  sph_particle_data *SphP = SphPRef;

  if(N_Scalar == MAXSCALARS)
    {
      D->mpi_printf("Failed to register scalar, maximum of %d already reached\n", MAXSCALARS);
      Terminate("MAXSCALARS reached");
    }

  /* save type and relative address */
  scalar_elements[N_Scalar].type        = type;
  scalar_elements[N_Scalar].offset      = ((char *)addr) - ((char *)&SphP[0]);
  scalar_elements[N_Scalar].offset_mass = ((char *)addr_mass) - ((char *)&SphP[0]);

  N_Scalar++;

  return N_Scalar - 1;
  /* note: gradients are initialized in init_gradients */
#else  /* #ifdef MAXSCALARS */
  return -1;
#endif /* #ifdef MAXSCALARS #else */
}

#endif /* #if defined(VORONOI) */
