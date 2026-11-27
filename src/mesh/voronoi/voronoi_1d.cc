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
 * \file        src/mesh/voronoi/voronoi_1d.c
 * \date        05/2018
 * \brief       Routines to build a 1d Voronoi mesh
 * \details     Note that some of these routines have the same name as the ones
 *              in voronoi_2d.c and voronoi_3d.c and just replace them in case
 *              the Config-option ONEDIMS is active. This is also the reason
 *              why some of these functions are empty but nonetheless have to
 *              exist in this file.
 *              contains functions:
 *                void write_voronoi_mesh(tessellation * T, char *fname,
 *                  int writeTask, int lastTask)
 *                void initialize_and_create_first_tetra(tessellation * T)
 *                void compute_circumcircles(tessellation * T)
 *                void set_integers_for_point(tessellation * T, int pp)
 *                int insert_point(tessellation * T, int pp, int ttstart)
 *                int voronoi_ghost_search(tessellation * T)
 *                int count_undecided_tetras(tessellation * T)
 *                int voronoi_ghost_search_alternative(tessellation * T)
 *                void compute_voronoi_faces_and_volumes(void)
 *                void voronoi_1D_order(void)
 *                int voronoi_1D_compare_key(const void *a, const void *b)
 *                void voronoi_1D_reorder_gas(void)
 *
 * \par Port to GADGET-4
 *
 * Ported to GADGET-4 from AREPO (public version, commit 351aa81), file src/mesh/voronoi/voronoi_1d.c.
 * The functions are members of class voronoi (mesh/mesh.h), except voronoi_1D_order(), which is a
 * function of the domain decomposition (domain/domain.h). Changes:
 * - voronoi_ghost_search_alternative() checks what AREPO assumes: the mesh holds all cells, in the order
 *   of their positions, and point i belongs to cell i. This needs all cells to be active, i.e.
 *   FORCE_EQUAL_TIMESTEPS.
 * - voronoi_1D_order() sorts by the integer coordinate and uses the reordering routine of GADGET-4's
 *   domain decomposition in place of voronoi_1D_reorder_gas().
 * - Left out: write_voronoi_mesh() and the reflective boundaries.
 *
 * \par Major modifications and contributions:
 *
 * - DD.MM.YYYY Description
 * - 21.05.2018 Prepared file for public release -- Rainer Weinberger
 */

#include "gadgetconfig.h"

#if defined(VORONOI) && defined(ONEDIMS)

#include <math.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../../data/allvars.h"
#include "../../data/dtypes.h"
#include "../../data/mymalloc.h"
#include "../../data/simparticles.h"
#include "../../domain/domain.h"
#include "../../logs/logs.h"
#include "../../mesh/mesh.h"
#include "../../sort/cxxsort.h"
#include "../../system/system.h"

#ifndef ONEDIMS_SPHERICAL /* (with ONEDIMS_SPHERICAL, voronoi_1d_spherical.cc holds these functions; voronoi_1D_order() below is
                             used by both) */

/*! \brief Initialises 1d tessellation and create all-enclosing segment.
 *
 *  \param[out] T Pointer to tessllation structure which is set and its arrays
 *              are allocated in this routine.
 *
 *  \return void
 */
void voronoi::initialize_and_create_first_tetra(tessellation *T)
{
  if(D->NTask > 1)
    Terminate("1D code works only for 1 CPU\n");

  T->MaxNdp = Tp->NumGas + 4;
  T->MaxNdt = 4 + T->MaxNdp * 2;
  T->MaxNvf = T->MaxNdt;

  if(Tp->NumGas == 0)
    Terminate("NumGas=%d on Task=%d, but need at least one particle!\n", Tp->NumGas, D->ThisTask);

  T->Ndp = 0;
  T->Nvf = 0;
  T->Ndt = 0;

  T->VF = (face *)Mem.mymalloc_movable(&T->VF, "VF", T->MaxNvf * sizeof(face));

  T->DP = (point *)Mem.mymalloc_movable(&T->DP, "DP", (T->MaxNdp + 5) * sizeof(point));
  T->DP += 5;

  T->DT = (tetra *)Mem.mymalloc_movable(&T->DT, "DT", T->MaxNdt * sizeof(tetra));
}

/*! \brief Computes circumcircles in 1d.
 *
 *  Not necessary in 1d. However, this function has to exist for the 1d code
 *  to work.
 *
 *  \param[in] T Pointer to tessllation structure.
 *
 *  \return void
 */
void voronoi::compute_circumcircles(tessellation *T) {}

/*! \brief Empty funciton in 1d case.
 *
 *  Not necessary in 1d. However, this function has to exist for the 1d code
 *  to work.
 *
 * \return void
 */
void voronoi::set_integers_for_point(tessellation *T, int pp) {}

/*! \brief Empty funciton in 1d case.
 *
 *  Not necessary in 1d. However, this function has to exist for the 1d code
 *  to work.
 *
 * \return 0
 */
int voronoi::insert_point(tessellation *T, int pp, int ttstart) { return 0; }

/*! \brief Wrapper routine to search for ghost cells for boundary cells.
 *
 *  \param[out] T Pointer to tessellation.
 *
 *  \return 0
 */
int voronoi::voronoi_ghost_search(tessellation *T) { return voronoi_ghost_search_alternative(T); }

/*! \brief Empty funciton in 1d case.
 *
 *  Not necessary in 1d. However, this function has to exist for the 1d code
 *  to work.
 *
 * \return 0
 */
int voronoi::count_undecided_tetras(tessellation *T) { return 0; }

/*! \brief Searches for ghost cells in 1d Voronoi mesh.
 *
 *  This routine assumes an x ordered cell array.
 *
 *  \param[out] T pointer to tessellation.
 *
 *  \return 0
 */
int voronoi::voronoi_ghost_search_alternative(tessellation *T)
{
  particle_data *P = Tp->P;

  double xl, xr;
  int index_l, index_r;

  point *DP = T->DP;

  /* GADGET-4: the 1D mesh consists of all cells in the order of their positions, and DP[i] is cell i. AREPO relies on
   * this without checking it. It holds if all cells are active (i.e. with FORCE_EQUAL_TIMESTEPS), because the cells are
   * sorted at every domain decomposition (voronoi_1D_order) and the list of active cells is sorted by index. */
  if(T->Ndp != Tp->NumGas)
    Terminate("The 1D mesh needs all cells to be active (Ndp=%d, NumGas=%d): use FORCE_EQUAL_TIMESTEPS", T->Ndp, Tp->NumGas);

  for(int i = 0; i < Tp->NumGas; i++)
    {
      if(DP[i].index != i)
        Terminate("1D mesh: point %d belongs to cell %d", i, DP[i].index);

      if(i > 0 && DP[i].x < DP[i - 1].x)
        Terminate("1D mesh: cells %d and %d are not ordered by position (%g, %g)", i - 1, i, DP[i - 1].x, DP[i].x);
    }

  /* GADGET-4: the positions are those of the points in the mesh (converted from the integer coordinates), where AREPO
   * reads P[].Pos[0] */
  xl      = DP[Tp->NumGas - 1].x - boxSize_X;
  index_l = Tp->NumGas - 1;
  xr      = DP[0].x + boxSize_X;
  index_r = 0;

  DP[-1].x     = xl;
  DP[-1].y     = 0;
  DP[-1].z     = 0;
  DP[-1].task  = D->ThisTask;
  DP[-1].ID    = P[index_l].ID.get();
  DP[-1].index = index_l + Tp->NumGas; /* this is a mirrored local point */

  DP[Tp->NumGas].x     = xr;
  DP[Tp->NumGas].y     = 0;
  DP[Tp->NumGas].z     = 0;
  DP[Tp->NumGas].task  = D->ThisTask;
  DP[Tp->NumGas].ID    = P[index_r].ID.get();
  DP[Tp->NumGas].index = index_r + Tp->NumGas; /* this is a mirrored local point */

  return 0;
}

/*! \brief Computes faces and volume of cells in 1d Voronoi mesh.
 *
 *  Also computes the center of mass.
 *
 *  \return void
 */
void voronoi::compute_voronoi_faces_and_volumes(void)
{
  sph_particle_data *SphP = Tp->SphP;

  int i;

  tessellation *T = &Mesh;

  T->Nvf    = 0;
  point *DP = T->DP;
  face *VF  = T->VF;

  for(i = -1; i < Tp->NumGas; i++)
    {
      VF[T->Nvf].p1 = i;
      VF[T->Nvf].p2 = i + 1;

      VF[T->Nvf].cx = 0.5 * (DP[i].x + DP[i + 1].x);

      VF[T->Nvf].cy   = 0;
      VF[T->Nvf].cz   = 0;
      VF[T->Nvf].area = 1;

      T->Nvf++;
    }

  for(i = 0; i < Tp->NumGas; i++)
    {
      SphP[i].Volume    = VF[i + 1].cx - VF[i].cx;
      SphP[i].Center[0] = 0.5 * (VF[i + 1].cx + VF[i].cx);
      SphP[i].Center[1] = 0;
      SphP[i].Center[2] = 0;

      SphP[i].SurfaceArea = 2.;
    }
}

#endif /* #ifndef ONEDIMS_SPHERICAL */

/*! \brief Data for 1d Voronoi mesh.
 */
struct voronoi_1D_data
{
  MyIntPosType x;
  int index;
};

/*! \brief Compare x value of voronoi_1D_data objects.
 *
 *  \param[in] a First voronoi_1D_data object.
 *  \param[in] b Second voronoi_1D_data object.
 *
 *  \return true if a.x < b.x.
 */
static bool voronoi_1D_compare_key(const voronoi_1D_data &a, const voronoi_1D_data &b) { return a.x < b.x; }

/*! \brief Sort cells by their position and reorder in P and SphP array.
 *
 *  GADGET-4: this is a function of the domain decomposition, which calls it after it has put the particles into
 *  Peano-Hilbert order (AREPO: domain_Decomposition()). The cells are sorted by their integer coordinate, and the
 *  reordering is done by the domain decomposition's reorder_gas(), which is the same algorithm as AREPO's
 *  voronoi_1D_reorder_gas().
 *
 *  \return void
 */
template <>
void domain<simparticles>::voronoi_1D_order(void)
{
  int i;

  mpi_printf("begin 1D order...\n");

  if(Tp->NumGas)
    {
      voronoi_1D_data *mp = (voronoi_1D_data *)Mem.mymalloc("mp", sizeof(voronoi_1D_data) * Tp->NumGas);
      int *Id             = (int *)Mem.mymalloc("Id", sizeof(int) * Tp->NumGas);

      for(i = 0; i < Tp->NumGas; i++)
        {
          mp[i].index = i;
          mp[i].x     = Tp->P[i].IntPos[0];
        }

      mycxxsort(mp, mp + Tp->NumGas, voronoi_1D_compare_key);

      for(i = 0; i < Tp->NumGas; i++)
        Id[mp[i].index] = i;

      reorder_gas(Id);

      Mem.myfree(Id);
      Mem.myfree(mp);
    }

  mpi_printf("1D order done.\n");
}

#endif /* #if defined(VORONOI) && defined(ONEDIMS) */
