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
 * \file        src/mesh/voronoi/voronoi_check.c
 * \date        05/2018
 * \brief       Algorithms to check Voronoi mesh construction.
 * \details     contains functions:
 *                void check_for_min_distance(tessellation * T)
 *                void check_links(tessellation * T)
 *                void check_orientations(tessellation * T)
 *                void check_tetras(tessellation * T, int npoints)
 *                void check_triangles(tessellation * T, int npoints)
 *                void check_orientations(tessellation * T)
 *                void check_links(tessellation * T)
 *
 *
 * \par Port to GADGET-4
 *
 * Ported to GADGET-4 from AREPO (public version, commit 351aa81), file src/mesh/voronoi/voronoi_check.c.
 * The functions are members of class voronoi (mesh/mesh.h). They are debugging aids that no routine calls,
 * as in AREPO.
 *
 * \par Major modifications and contributions:
 *
 * - DD.MM.YYYY Description
 * - 22.05.2018 Prepared file for public release -- Rainer Weinberger
 */

#include "gadgetconfig.h"

#if defined(VORONOI) && !defined(ONEDIMS)

#include <gsl/gsl_linalg.h>
#include <gsl/gsl_math.h>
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
#include "../../mpi_utils/mpi_utils.h"
#include "../../sort/cxxsort.h"
#include "../../system/system.h"
#include "../../time_integration/driftfac.h"

#if !defined(TWODIMS) /* three-dimensional test code */

/*! \brief Checks minimum distance between Delaunay points making sure it is
 *         nonzero.
 *
 *  \param[in] T Pointer to tessellation.
 *
 *  \return void
 */
void voronoi::check_for_min_distance(tessellation *T)
{
  point *DP = T->DP;
  int i, j;
  double r2, r2min;

  for(i = 0, r2min = 1.0e30; i < T->Ndp; i++)
    {
      printf("i=%d\n", i);

      for(j = i + 1; j < T->Ndp; j++)
        {
          r2 = (DP[i].x - DP[j].x) * (DP[i].x - DP[j].x) + (DP[i].y - DP[j].y) * (DP[i].y - DP[j].y) +
               (DP[i].z - DP[j].z) * (DP[i].z - DP[j].z);
          if(r2 < r2min)
            r2min = r2;

          if(r2min == 0)
            {
              Terminate("i=%d j=%d equal.  DP[i].index=%d DP[j].index=%d\n", i, j, DP[i].index, DP[j].index);
            }
        }
    }

  printf("min distance=%g\n", sqrt(r2min));
}

/*! \brief Checks if tessellation links are correct.
 *
 *  \param[in] T Pointer to tessellation.
 *
 *  \return void
 */
void voronoi::check_links(tessellation *T)
{
  tetra *DT = T->DT;
  int i, j, s, c, flag = 0;
  int pl[3], pr[3];

  for(i = 0; i < T->Ndt; i++)
    {
      if(DT[i].t[0] < 0) /* deleted ? */
        continue;

      for(j = 0; j < 4; j++)
        {
          if(DT[DT[i].t[j]].t[DT[i].s[j]] != i)
            {
              printf("LINK for tetra=%d j=%d DT[i].s[j]=%d incorrect %d\n", i, j, DT[i].s[j], (int)(DT[DT[i].t[j]].t[DT[i].s[j]]));
            }
        }

      for(j = 0; j < 4; j++)
        {
          for(s = 0, c = 0; s < 4; s++)
            if(s != j)
              pl[c++] = DT[i].p[s];

          for(s = 0, c = 0; s < 4; s++)
            if(s != DT[i].s[j])
              pr[c++] = DT[DT[i].t[j]].p[s];

          /* sort the points */

          std::sort(pl, pl + 3);
          std::sort(pr, pr + 3);

          for(s = 0; s < 3; s++)
            {
              if(pl[s] != pr[s])
                {
                  Terminate("LINK for i=%d j=%d incorrect. points of triangles don't match up s=%d\n", i, j, s);
                  flag = 1;
                }
            }

          if(flag)
            Terminate("LINK incorrect");
        }
    }

  printf("links ok\n");
}

/*! \brief Checks if orientations of tetrahedra are positive.
 *
 *  \param[in] T Pointer to tessellation.
 *
 *  \return void
 */
void voronoi::check_orientations(tessellation *T)
{
  tetra *DT = T->DT;
  point *DP = T->DP;
  int i, ivol;
  double vol, volmin = 1.0e30;

  for(i = 0; i < T->Ndt; i++)
    {
      tetra *t = &DT[i];

      point *p0 = &DP[t->p[0]];
      point *p1 = &DP[t->p[1]];
      point *p2 = &DP[t->p[2]];
      point *p3 = &DP[t->p[3]];

      if(t->t[0] < 0) /* deleted ? */
        continue;

      if(isInfinity(p0) || isInfinity(p1) || isInfinity(p2) || isInfinity(p3))
        continue;

      vol  = calculate_tetra_volume(p0, p1, p2, p3);
      ivol = Orient3d_Exact(p0, p1, p2, p3);

      if(ivol <= 0)
        {
          Terminate("Tetra %d is NEGATIVE (%d %d %d %d) oriented or FLAT: ivol=%d vol=%g\n", i, (int)(t->p[0]), (int)(t->p[1]),
                    (int)(t->p[2]), (int)(t->p[3]), ivol, vol);
        }

      if(vol < volmin)
        volmin = vol;
    }

  printf("orientations ok, volmin=%g\n", volmin);
}

/*! \brief Checks if tetrahedra are valid.
 *
 *  \param[in] T pointer to tessellation.
 *  \param[in] npoints Number of points.
 *
 *  \return void
 */
void voronoi::check_tetras(tessellation *T, int npoints)
{
  tetra *DT = T->DT;
  point *DP = T->DP;
  int i, j, res, res_exact;

  for(i = 0; i < T->Ndt; i++)
    {
      if((i % 100) == 0)
        printf("check tetra i=%d/%d\n", i, T->Ndt);

      tetra *t = &DT[i];

      point *p0 = &DP[t->p[0]];
      point *p1 = &DP[t->p[1]];
      point *p2 = &DP[t->p[2]];
      point *p3 = &DP[t->p[3]];

      if(t->t[0] < 0) /* deleted ? */
        continue;

      if(isInfinity(p0) || isInfinity(p1) || isInfinity(p2) || isInfinity(p3))
        continue;

      if(test_tetra_orientation(p0, p1, p2, p3) > 0)
        {
        }
      else
        {
          Terminate("Tetra %d is NEGATIVE oriented\n", i);
        }

      for(j = 0; j < npoints; j++)
        {
          if(t->p[0] != j)
            if(t->p[1] != j)
              if(t->p[2] != j)
                if(t->p[3] != j)
                  {
                    res = InSphere_Errorbound(p0, p1, p2, p3, &DP[j]);

                    if(res >= 0)
                      {
                        res_exact = InSphere_Exact(p0, p1, p2, p3, &DP[j]);

                        if(res_exact > 0)
                          {
                            Terminate("ERROR tetra=%d: point=%d  in tetra with edges=%d|%d|%d|%d   res=%d|%d\n", i, j,
                                    (int)(t->p[0]), (int)(t->p[1]), (int)(t->p[2]), (int)(t->p[3]), res, res_exact);
                          }
                      }
                  }
        }
    }

  printf("Tetrahedra OK\n");
}

#endif /* #if !defined(TWODIMS) */

#ifdef TWODIMS /* two-dimensional test code */

/*! \brief Check 2d Voronoi mesh triangles.
 *
 *  \param[in] T Pointer to tessellation.
 *  \param[in] npoints Number of points.
 *
 *  \return void
 */
void voronoi::check_triangles(tessellation *T, int npoints)
{
  int i, j, res, res_exact;

  tetra *DT = T->DT;

  for(i = 0; i < T->Ndt; i++)
    {
      if(DT[i].p[0] == DPinfinity)
        continue;
      if(DT[i].p[1] == DPinfinity)
        continue;
      if(DT[i].p[2] == DPinfinity)
        continue;

      if(Orient2d_Exact(T, DT[i].p[0], DT[i].p[1], DT[i].p[2]) != 1)
        {
          Terminate("Triangle %d is NEGATIVE oriented or FLAT\n", i);
        }

      for(j = 0; j < npoints; j++)
        {
          if(DT[i].p[0] != j)
            if(DT[i].p[1] != j)
              if(DT[i].p[2] != j)
                {
                  res = InCircle_Quick(T, DT[i].p[0], DT[i].p[1], DT[i].p[2], j);

                  if(res > 0)
                    {
                      res_exact = InCircle_Exact(T, DT[i].p[0], DT[i].p[1], DT[i].p[2], j);

                      if(res_exact > 0)
                        {
                          Terminate("ERROR: point=%d lies in triangle=%d with edges=%d|%d|%d   res=%d|%d\n", j, i,
                                  (int)(DT[i].p[0]), (int)(DT[i].p[1]), (int)(DT[i].p[2]), res, res_exact);
                        }
                    }
                }
        }
    }

  printf("triangles ok\n");
}

/*! \brief Check the orientations of triangles in 2d Voronoi mesh.
 *
 *  \param[in] T Pointer to tessellation.
 *
 *  \return void
 */
void voronoi::check_orientations(tessellation *T)
{
  int i, ivol;
  double vol, volmin = 1.0e30;

  tetra *DT = T->DT;

  for(i = 0; i < T->Ndt; i++)
    {
      if(DT[i].p[0] == DPinfinity)
        continue;
      if(DT[i].p[1] == DPinfinity)
        continue;
      if(DT[i].p[2] == DPinfinity)
        continue;

      vol  = test_triangle_orientation(T, DT[i].p[0], DT[i].p[1], DT[i].p[2]);
      ivol = Orient2d_Exact(T, DT[i].p[0], DT[i].p[1], DT[i].p[2]);

      if(ivol <= 0)
        {
          double vol2 = Orient2d_Quick(T, DT[i].p[0], DT[i].p[1], DT[i].p[2]);

          Terminate("Triangle %d is NEGATIVE (%d %d %d) oriented or FLAT: ivol=%d vol=%g|%g\n", i, (int)(DT[i].p[0]),
                  (int)(DT[i].p[1]), (int)(DT[i].p[2]), ivol, vol, vol2);
        }

      if(vol < volmin)
        volmin = vol;
    }

  printf("orientations ok, volmin=%g\n", volmin);
}

/*! \brief Check links in 2d Voronoi mesh.
 *
 *  \param[in] T Pointer to tesselation.
 *
 *  \return void
 */
void voronoi::check_links(tessellation *T)
{
  int i, j;

  tetra *DT = T->DT;

  for(i = 0; i < T->Ndt; i++)
    {
      for(j = 0; j < 3; j++)
        {
          if(DT[DT[i].t[j]].t[DT[i].s[j]] != i)
            {
              Terminate("LINK for i=%d j=%d  incorrect\n", i, j);
            }
        }
    }
}

#endif /* #ifdef TWODIMS */

#endif /* #if defined(VORONOI) && !defined(ONEDIMS) */
