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
 * \file        src/mesh/voronoi/voronoi_dynamic_update.c
 * \date        05/2018
 * \brief       Algorithms for Voronoi dynamic update.
 * \details     contains functions:
 *                int voronoi_get_connected_particles(tessellation * T)
 *                void voronoi_init_connectivity(tessellation * T)
 *                void voronoi_update_connectivity(tessellation * T)
 *                void voronoi_remove_connection(int i)
 *                int compare_foreign_connection(const void *a, const void *b)
 *
 *
 * \par Port to GADGET-4
 *
 * Ported to GADGET-4 from AREPO (public version, commit 351aa81), file src/mesh/voronoi/voronoi_dynamic_update.c.
 * The functions are members of class voronoi (mesh/mesh.h), as are AREPO's global variables of this file.
 * - Positions of mesh-generating points are converted from GADGET-4's integer coordinates.
 * - peano_hilbert_order_DP() (AREPO: domain/peano.c) is part of this file; it uses GADGET-4's Peano-Hilbert keys.
 * - AREPO's global communication tables (Send_count, ...) are local arrays here.
 * - Without VORONOI_REPAIR_CONNECTIVITY, GADGET-4 drops the list at every domain decomposition instead of repairing it
 *   (documentation/moving_mesh_design.md, section 6.3). With the option, the domain decomposition repairs it as AREPO's
 *   domain_DC_update.c does (mesh/voronoi/voronoi_dc_update.cc, M13), and the list is dropped only at FoF/SUBFIND outputs and
 *   for the group finding on the light-cone. voronoi_free_connectivity() is new; create_mesh() calls voronoi_init_connectivity()
 *   if there is no list. With the option, the list grows through voronoi_grow_connectivity(), which moves it to the top of the
 *   memory stack if a non-movable block of the neighbour tree lies behind it.
 * - The index of a neighbour on the local task is checked before it is used, also for requests from other tasks.
 * - The periodic image of a neighbour is determined from the present positions when the list is used
 *   (nearest_image_flags()), not taken from the list: GADGET-4's coordinates wrap at any time, AREPO's only at a
 *   domain decomposition.
 * - The 1D mesh does not use the list: with ONEDIMS it is never set up.
 *
 * \par Major modifications and contributions:
 *
 * - DD.MM.YYYY Description
 * - 22.05.2018 Prepared file for public release -- Rainer Weinberger
 */

#include "gadgetconfig.h"

#if defined(VORONOI)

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
#include "../../sort/peano.h"
#include "../../time_integration/driftfac.h"

/* AREPO's global variables Nvc, MaxNvc, Largest_Nvc, DC and FirstUnusedConnection are members of class voronoi */

/*! Data structure for non-local connection.
 */
struct foreign_connection
{
  int task;
  int origin;
  int index;
  int image_flags;
  double refpos[3]; /*!< GADGET-4: position of the cell that asks for its neighbour */
};

/*! \brief Returns the image flags of the periodic image of a point that is nearest to a reference position.
 *
 *  New in GADGET-4. AREPO stores the image flags of the neighbours in the connectivity list and uses them for the next
 *  mesh; it wraps positions into the box only at a domain decomposition, where it also corrects the stored flags.
 *  GADGET-4's integer coordinates wrap whenever a point leaves the box, so that a stored flag is wrong as soon as the
 *  cell or its neighbour has crossed a box face. The flag is therefore determined anew from the present positions, with
 *  the rule of the ghost search (ngb_treefind_ghost_search()).
 *
 *  \param[in] pos Position of the point in the box.
 *  \param[in] refpos Reference position.
 *  \param[in] boxsize Box size in each dimension.
 *
 *  \return Image flags, i.e. 1 << (x + 3 * y + 9 * z), where x, y, z are 0 (no shift), 1 (shift by +box size) or 2
 *          (shift by -box size).
 */
static int nearest_image_flags(const double *pos, const double *refpos, const double *boxsize)
{
  int image_flag = 0;

  for(int k = 0, fac = 1; k < NUMDIMS; k++, fac *= 3)
    {
      if(pos[k] - refpos[k] < -0.5 * boxsize[k])
        image_flag += 1 * fac;
      else if(pos[k] - refpos[k] > 0.5 * boxsize[k])
        image_flag += 2 * fac;
    }

  return (1 << image_flag);
}

/*! \brief Compares two foreign connection objects.
 *
 *  Compares (highest priority first):
 *      task
 *      index
 *
 *  \param[in] a First object.
 *  \param[in] b Second object.
 *
 *  \return true if a < b.
 */
static bool compare_foreign_connection(const foreign_connection &a, const foreign_connection &b)
{
  if(a.task < b.task)
    return true;

  if(a.task > b.task)
    return false;

  return a.index < b.index;
}

#define MASK_X_SHIFT_RIGHT 38347922
#define MASK_X_SHIFT_LEFT 76695844
#define MASK_Y_SHIFT_RIGHT 14708792
#define MASK_Y_SHIFT_LEFT 117670336
#define MASK_Z_SHIFT_RIGHT 261632
#define MASK_Z_SHIFT_LEFT 133955584
#define MASK ((1 << 27) - 1)

/*! \brief Gets connected active cells from a mesh.
 *
 *  \param[in] T Pointer to tesselation.
 *
 *  \return Number of cells.
 */
int voronoi::voronoi_get_connected_particles(tessellation *T)
{
  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;

  int idx, i, j, p, q, count = 0, image_flags, listp, nexport, nimport, origin;
  int ngrp, recvTask;

  TIMER_START(CPU_MESH_DYNAMIC);

  const double boxsize[3] = {boxSize_X, boxSize_Y, boxSize_Z};

  /* GADGET-4: AREPO uses its global communication tables here */
  int *Send_count  = (int *)Mem.mymalloc_movable(&Send_count, "Send_count", sizeof(int) * D->NTask);
  int *Send_offset = (int *)Mem.mymalloc_movable(&Send_offset, "Send_offset", sizeof(int) * D->NTask);
  int *Recv_count  = (int *)Mem.mymalloc_movable(&Recv_count, "Recv_count", sizeof(int) * D->NTask);
  int *Recv_offset = (int *)Mem.mymalloc_movable(&Recv_offset, "Recv_offset", sizeof(int) * D->NTask);

  /* first, let's add all the primary active points */
  for(idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
    {
      p = Tp->TimeBinsHydro.ActiveParticleList[idx];
      if(p < 0)
        continue;

      if(P[p].getType() == 0)
        {
          Ngb_Marker[p] = Ngb_MarkerValue;

          if(P[p].getMass() == 0 && P[p].ID.get() == 0) /* skip cells that have been swallowed or eliminated */
            {
              List_P[p].firstexport   = -1;
              List_P[p].currentexport = -1;
              continue;
            }

          if(Ninlist >= MaxNinlist)
            {
              T->Indi.AllocFacNinlist *= ALLOC_INCREASE_FACTOR;
              MaxNinlist = T->Indi.AllocFacNinlist;
              ListExports = (struct list_export_data *)Mem.myrealloc_movable(ListExports, MaxNinlist * sizeof(struct list_export_data));

              if(Ninlist >= MaxNinlist)
                Terminate("Ninlist >= MaxNinlist");
            }

          List_InMesh[NumGasInMesh++] = p;

          List_P[p].currentexport = List_P[p].firstexport = Ninlist++;
          ListExports[List_P[p].currentexport].image_bits = 1;
          ListExports[List_P[p].currentexport].nextexport = -1;
          ListExports[List_P[p].currentexport].origin     = D->ThisTask;
          ListExports[List_P[p].currentexport].index      = p;

          if(T->Ndp >= T->MaxNdp)
            {
              T->Indi.AllocFacNdp *= ALLOC_INCREASE_FACTOR;
              T->MaxNdp = T->Indi.AllocFacNdp;
              T->DP -= 5;
              T->DP = (point *)Mem.myrealloc_movable(T->DP, (T->MaxNdp + 5) * sizeof(point));
              T->DP += 5;

              if(T->Ndp >= T->MaxNdp)
                Terminate("Ndp >= MaxNdp");
            }

          SphP[p].ActiveArea = 0;

          point *dp = &T->DP[T->Ndp];

          double pos[3];
          Tp->intpos_to_pos(P[p].IntPos, pos); /* GADGET-4: the mesh works with floating point coordinates */

          dp->x             = pos[0];
          dp->y             = pos[1];
          dp->z             = pos[2];
          dp->ID            = P[p].ID.get();
          dp->task          = D->ThisTask;
          dp->index         = p;
          dp->originalindex = -1;
          dp->timebin       = P[p].getTimeBinHydro();
          dp->image_flags   = 1;
          T->Ndp++;
          count++;
        }
    }

  /* now, we go through the connection list and see whether we have any additional points to add */
  int count_foreign = 0;

  for(idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
    {
      i = Tp->TimeBinsHydro.ActiveParticleList[idx];
      if(i < 0)
        continue;

      /* GADGET-4: the periodic images of the neighbours are chosen relative to the present position of the cell */
      double pos_i[3];
      Tp->intpos_to_pos(P[i].IntPos, pos_i);

      q = SphP[i].first_connection;

      while(q >= 0)
        {
          if(q < 0 || q >= MaxNvc)
            {
              Terminate("strange connectivity q=%d Nvc=%d", q, MaxNvc);
            }

          if(DC[q].task >= 0 && DC[q].task < D->NTask)
            {
              if(D->ThisTask == DC[q].task) /* this one is local */
                {
                  p = DC[q].index; /* particle index */

                  /* GADGET-4: checked before P[p] is read (AREPO checks after the drift below) */
                  if(p < 0 || p >= Tp->NumGas)
                    {
                      Terminate("strange p=%d (Ngas=%d) for q=%d Nvc=%d", p, Tp->NumGas, q, Nvc);
                    }

                  if(P[p].getType() == 0)
                    {
                      if(!(P[p].getMass() == 0 && P[p].ID.get() == 0)) /* skip cells that have been swallowed or dissolved */
                        {
                          if(P[p].get_Ti_Current() != All.Ti_Current)
                            {
                              Tp->drift_particle(&P[p], &SphP[p], All.Ti_Current);
                            }

                          double pos[3];
                          Tp->intpos_to_pos(P[p].IntPos, pos);

                          image_flags = nearest_image_flags(pos, pos_i, boxsize); /* AREPO: (DC[q].image_flags & MASK) */

                          if(Ngb_Marker[p] != Ngb_MarkerValue)
                            {
                              Ngb_Marker[p]           = Ngb_MarkerValue;
                              List_P[p].firstexport   = -1;
                              List_P[p].currentexport = -1;
                            }

                          listp = List_P[p].firstexport;

                          /* now we need to check whether this particle has already been made part of the list */
                          if(List_P[p].firstexport >= 0)
                            {
                              if(ListExports[List_P[p].currentexport].origin != D->ThisTask)
                                Terminate("can't be");
                            }
                          else
                            {
                              /* this one apparently hasn't been added at all yet */
                              if(Ninlist >= MaxNinlist)
                                {
                                  T->Indi.AllocFacNinlist *= ALLOC_INCREASE_FACTOR;
                                  MaxNinlist = T->Indi.AllocFacNinlist;
                                  ListExports = (struct list_export_data *)Mem.myrealloc_movable(ListExports, MaxNinlist * sizeof(struct list_export_data));

                                  if(Ninlist >= MaxNinlist)
                                    Terminate("Ninlist >= MaxNinlist");
                                }

                              List_InMesh[NumGasInMesh++] = p;

                              List_P[p].currentexport = List_P[p].firstexport = Ninlist++;
                              ListExports[List_P[p].currentexport].image_bits = 0;
                              ListExports[List_P[p].currentexport].nextexport = -1;
                              ListExports[List_P[p].currentexport].origin     = D->ThisTask;
                              ListExports[List_P[p].currentexport].index      = p;
                            }

                          if(!(ListExports[List_P[p].currentexport].image_bits & image_flags)) /* already in list */
                            {
                              ListExports[List_P[p].currentexport].image_bits |= image_flags;

                              if(T->Ndp >= T->MaxNdp)
                                {
                                  T->Indi.AllocFacNdp *= ALLOC_INCREASE_FACTOR;
                                  T->MaxNdp = T->Indi.AllocFacNdp;
                                  T->DP -= 5;
                                  T->DP = (point *)Mem.myrealloc_movable(T->DP, (T->MaxNdp + 5) * sizeof(point));
                                  T->DP += 5;

                                  if(T->Ndp >= T->MaxNdp)
                                    Terminate("Ndp >= MaxNdp");
                                }

                              SphP[p].ActiveArea = 0;

                              MyDouble x = pos[0];
                              MyDouble y = pos[1];
                              MyDouble z = pos[2];

                              /* for each coordinates there are three possibilities. They are encoded in image_flag to basis three,
                               * i.e. x*3^0 + y*3^1 + z*3^2 */

                              if((image_flags & MASK_X_SHIFT_RIGHT))
                                x += boxSize_X;
                              else if((image_flags & MASK_X_SHIFT_LEFT))
                                x -= boxSize_X;
                              if((image_flags & MASK_Y_SHIFT_RIGHT))
                                y += boxSize_Y;
                              else if((image_flags & MASK_Y_SHIFT_LEFT))
                                y -= boxSize_Y;
                              if((image_flags & MASK_Z_SHIFT_RIGHT))
                                z += boxSize_Z;
                              else if((image_flags & MASK_Z_SHIFT_LEFT))
                                z -= boxSize_Z;

                              point *dp = &T->DP[T->Ndp];

                              dp->x = x;
                              dp->y = y;
                              dp->z = z;

                              dp->task = D->ThisTask;
                              dp->ID   = P[p].ID.get();
                              if(image_flags != 1)
                                dp->index = p + Tp->NumGas; /* this is a replicated/mirrored local point */
                              else
                                dp->index = p; /* this is actually a local point that wasn't made part of the mesh yet */
                              dp->originalindex = p;
                              dp->timebin       = P[p].getTimeBinHydro();

                              dp->image_flags = image_flags;
                              T->Ndp++;
                              count++;
                            }
                        }
                    }
                }
              else
                {
                  /* here we have a foreign neighbor that we want */
                  count_foreign++;
                }
            }

          if(q == SphP[i].last_connection)
            break;

          q = DC[q].next;
        }
    }

  /* we now compile a list of the foreign neighbors we want in the mesh */

  struct foreign_connection *ForeignDC =
      (struct foreign_connection *)Mem.mymalloc_movable(&ForeignDC, "ForeignDC", count_foreign * sizeof(struct foreign_connection));

  int count_foreign_bak = count_foreign;

  count_foreign = 0;

  for(idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
    {
      i = Tp->TimeBinsHydro.ActiveParticleList[idx];
      if(i < 0)
        continue;

      double pos_i[3];
      Tp->intpos_to_pos(P[i].IntPos, pos_i);

      q = SphP[i].first_connection;

      while(q >= 0)
        {
          if(DC[q].task >= 0 && DC[q].task < D->NTask)
            {
              if(D->ThisTask != DC[q].task) /* this one is not local */
                {
                  p = DC[q].index;

                  ForeignDC[count_foreign].task        = DC[q].task;
                  ForeignDC[count_foreign].origin      = D->ThisTask;
                  ForeignDC[count_foreign].index       = DC[q].index;
                  ForeignDC[count_foreign].image_flags = 0; /* GADGET-4: determined by the task that holds the neighbour */
                  for(int k = 0; k < 3; k++)
                    ForeignDC[count_foreign].refpos[k] = pos_i[k];

                  /* here we have a foreign neighbor that we want */
                  count_foreign++;
                }
            }

          if(q == SphP[i].last_connection)
            break;

          q = DC[q].next;
        }
    }

  if(count_foreign_bak != count_foreign)
    Terminate("bad");

  /* we sort this list by tasks. GADGET-4: duplicates (the same image of a neighbour, asked for by several cells) are
   * eliminated by the task that holds the neighbour, which determines the images (AREPO: here) */
  mycxxsort(ForeignDC, ForeignDC + count_foreign, compare_foreign_connection);

  for(j = 0; j < D->NTask; j++)
    Send_count[j] = 0;

  for(i = 0; i < count_foreign; i++)
    Send_count[ForeignDC[i].task]++;

  myMPI_Alltoall(Send_count, 1, MPI_INT, Recv_count, 1, MPI_INT, D->Communicator);

  for(j = 0, nimport = 0, nexport = 0, Recv_offset[0] = 0, Send_offset[0] = 0; j < D->NTask; j++)
    {
      nexport += Send_count[j];
      nimport += Recv_count[j];

      if(j > 0)
        {
          Send_offset[j] = Send_offset[j - 1] + Send_count[j - 1];
          Recv_offset[j] = Recv_offset[j - 1] + Recv_count[j - 1];
        }
    }

  if(nexport != count_foreign)
    {
      Terminate("nexport=%d  count_foreign=%d\n", nexport, count_foreign);
    }

  if(Send_count[D->ThisTask] != 0)
    Terminate("bad");

  struct foreign_connection *ImportedDC =
      (struct foreign_connection *)Mem.mymalloc_movable(&ImportedDC, "ImportedDC", nimport * sizeof(struct foreign_connection));

  /* get the point requests */
  for(ngrp = 1; ngrp < (1 << D->PTask); ngrp++)
    {
      recvTask = D->ThisTask ^ ngrp;

      if(recvTask < D->NTask)
        {
          if(Send_count[recvTask] > 0 || Recv_count[recvTask] > 0)
            {
              myMPI_Sendrecv(&ForeignDC[Send_offset[recvTask]], Send_count[recvTask] * sizeof(struct foreign_connection), MPI_BYTE,
                           recvTask, TAG_DENS_B, &ImportedDC[Recv_offset[recvTask]],
                           Recv_count[recvTask] * sizeof(struct foreign_connection), MPI_BYTE, recvTask, TAG_DENS_B, D->Communicator,
                           MPI_STATUS_IGNORE);
            }
        }
    }

  point *DP_Buffer = (point *)Mem.mymalloc_movable(&DP_Buffer, "DP_Buffer", nimport * sizeof(point));

  /* now we prepare the points */
  for(j = 0; j < D->NTask; j++)
    Recv_count[j] = 0;

  for(i = 0; i < nimport; i++)
    {
      p      = ImportedDC[i].index;
      origin = ImportedDC[i].origin;

      if(p < 0 || p >= Tp->NumGas) /* GADGET-4: AREPO has no check here */
        Terminate("strange requested p=%d (Ngas=%d) from task %d", p, Tp->NumGas, origin);

      /* it could happen that the requested point has been refined or was turned into a star, that's why
       * we not necessarily will find all the points requested.
       */
      if(P[p].getType() != 0)
        continue;

      if(P[p].getMass() == 0 && P[p].ID.get() == 0)
        continue; /* skip cells that have been swallowed or dissolved */

      if(P[p].get_Ti_Current() != All.Ti_Current)
        {
          Tp->drift_particle(&P[p], &SphP[p], All.Ti_Current);
        }

      double pos[3];
      Tp->intpos_to_pos(P[p].IntPos, pos);

      image_flags = nearest_image_flags(pos, ImportedDC[i].refpos, boxsize); /* AREPO: ImportedDC[i].image_flags */

      /* mark the points in the export lists */

      if(Ngb_Marker[p] != Ngb_MarkerValue)
        {
          Ngb_Marker[p]           = Ngb_MarkerValue;
          List_P[p].firstexport   = -1;
          List_P[p].currentexport = -1;
        }

      if(List_P[p].firstexport >= 0)
        {
          if(ListExports[List_P[p].currentexport].origin != origin)
            {
              listp = List_P[p].firstexport;
              while(listp >= 0)
                {
                  if(ListExports[listp].origin == origin)
                    {
                      List_P[p].currentexport = listp;
                      break;
                    }

                  if(ListExports[listp].nextexport < 0)
                    {
                      if(Ninlist >= MaxNinlist)
                        {
                          T->Indi.AllocFacNinlist *= ALLOC_INCREASE_FACTOR;
                          MaxNinlist = T->Indi.AllocFacNinlist;
                          ListExports = (struct list_export_data *)Mem.myrealloc_movable(ListExports, MaxNinlist * sizeof(struct list_export_data));

                          if(Ninlist >= MaxNinlist)
                            Terminate("Ninlist >= MaxNinlist");
                        }

                      List_P[p].currentexport                         = Ninlist++;
                      ListExports[List_P[p].currentexport].image_bits = 0;
                      ListExports[List_P[p].currentexport].nextexport = -1;
                      ListExports[List_P[p].currentexport].origin     = origin;
                      ListExports[List_P[p].currentexport].index      = p;
                      ListExports[listp].nextexport                   = List_P[p].currentexport;
                      break;
                    }
                  listp = ListExports[listp].nextexport;
                }
            }
        }
      else
        {
          /* here we have a local particle that hasn't been made part of the mesh */

          if(Ninlist >= MaxNinlist)
            {
              T->Indi.AllocFacNinlist *= ALLOC_INCREASE_FACTOR;
              MaxNinlist = T->Indi.AllocFacNinlist;
              ListExports = (struct list_export_data *)Mem.myrealloc_movable(ListExports, MaxNinlist * sizeof(struct list_export_data));

              if(Ninlist >= MaxNinlist)
                Terminate("Ninlist >= MaxNinlist");
            }

          List_InMesh[NumGasInMesh++] = p;

          List_P[p].currentexport = List_P[p].firstexport = Ninlist++;
          ListExports[List_P[p].currentexport].image_bits = 0;
          ListExports[List_P[p].currentexport].nextexport = -1;
          ListExports[List_P[p].currentexport].origin     = origin;
          ListExports[List_P[p].currentexport].index      = p;
        }

      if((ListExports[List_P[p].currentexport].image_bits & image_flags)) /* GADGET-4: this image was sent already */
        continue;

      ListExports[List_P[p].currentexport].image_bits |= image_flags;

      MyDouble x = pos[0];
      MyDouble y = pos[1];
      MyDouble z = pos[2];

      /* for each coordinates there are three possibilities. They are encoded in image_flag to basis three, i.e. x*3^0 + y*3^1 + z*3^2
       */
      if((image_flags & MASK_X_SHIFT_RIGHT))
        x += boxSize_X;
      else if((image_flags & MASK_X_SHIFT_LEFT))
        x -= boxSize_X;

      if((image_flags & MASK_Y_SHIFT_RIGHT))
        y += boxSize_Y;
      else if((image_flags & MASK_Y_SHIFT_LEFT))
        y -= boxSize_Y;

      if((image_flags & MASK_Z_SHIFT_RIGHT))
        z += boxSize_Z;
      else if((image_flags & MASK_Z_SHIFT_LEFT))
        z -= boxSize_Z;

      int k = Recv_offset[origin] + Recv_count[origin]++;

      SphP[p].ActiveArea = 0;

      DP_Buffer[k].x             = x;
      DP_Buffer[k].y             = y;
      DP_Buffer[k].z             = z;
      DP_Buffer[k].ID            = P[p].ID.get();
      DP_Buffer[k].task          = D->ThisTask;
      DP_Buffer[k].index         = p;
      DP_Buffer[k].originalindex = p;
      DP_Buffer[k].timebin       = P[p].getTimeBinHydro();

      DP_Buffer[k].image_flags = image_flags;
    }

  /* because we may have dropped some of the points because they were turned
   * into stars we need to redetermine the send-offsets and counts
   */

  myMPI_Alltoall(Recv_count, 1, MPI_INT, Send_count, 1, MPI_INT, D->Communicator);

  for(j = 0, nimport = 0, nexport = 0, Recv_offset[0] = 0, Send_offset[0] = 0; j < D->NTask; j++)
    {
      nexport += Send_count[j];
      nimport += Recv_count[j];

      if(j > 0)
        {
          Send_offset[j] = Send_offset[j - 1] + Send_count[j - 1];
          /* note: the Recv_offsets stay at this point */
        }
    }

  /* now get the additional Delaunay points from the other processors */

  while(nexport + T->Ndp > T->MaxNdp)
    {
      T->Indi.AllocFacNdp *= ALLOC_INCREASE_FACTOR;
      T->MaxNdp = T->Indi.AllocFacNdp;
      T->DP -= 5;
      T->DP = (point *)Mem.myrealloc_movable(T->DP, (T->MaxNdp + 5) * sizeof(point));
      T->DP += 5;
    }

  for(ngrp = 1; ngrp < (1 << D->PTask); ngrp++)
    {
      recvTask = D->ThisTask ^ ngrp;

      if(recvTask < D->NTask)
        {
          if(Send_count[recvTask] > 0 || Recv_count[recvTask] > 0)
            {
              /* get the Delaunay points */

              myMPI_Sendrecv(&DP_Buffer[Recv_offset[recvTask]], Recv_count[recvTask] * sizeof(point), MPI_BYTE, recvTask, TAG_DENS_B,
                           &T->DP[T->Ndp + Send_offset[recvTask]], Send_count[recvTask] * sizeof(point), MPI_BYTE, recvTask,
                           TAG_DENS_B, D->Communicator, MPI_STATUS_IGNORE);
            }
        }
    }

  T->Ndp += nexport;
  count += nexport;

  Mem.myfree(DP_Buffer);
  Mem.myfree(ImportedDC);
  Mem.myfree(ForeignDC);

  Mem.myfree(Recv_offset);
  Mem.myfree(Recv_count);
  Mem.myfree(Send_offset);
  Mem.myfree(Send_count);

  D->mpi_printf("VORONOI: done with connected particles\n");

  TIMER_STOP(CPU_MESH_DYNAMIC);

  /* at this point, it might make sense to sort the Delaunay point again
   * according to Peano-Hilbert, in an extended region that allows for the
   * ghost regions
   */

  peano_hilbert_order_DP();

  return count;
}

/*! \brief Initialises connectivity.
 *
 *  \param[in] T Pointer to tessellation.
 *
 *  \return void
 */
void voronoi::voronoi_init_connectivity(tessellation *T)
{
  sph_particle_data *SphP = Tp->SphP;

  int i;

  D->mpi_printf("VORONOI: init connectivity\n");

  if(DC)
    Terminate("the connectivity list exists already");

  MaxNvc = T->Indi.AllocFacNvc;
  DC     = (connection *)Mem.mymalloc_movable(&DC, "DC", MaxNvc * sizeof(connection));

  Nvc = 0;

  /* we use a chaining list to keep track of unused entries in the list of connections */
  /* here we set it up to contain all available spaces */
  FirstUnusedConnection = 0;
  for(i = 0; i < MaxNvc - 1; i++)
    {
      DC[i].next = i + 1;
      DC[i].task = -1; /* mark that this is unused */
    }
  DC[MaxNvc - 1].next = -1;
  DC[MaxNvc - 1].task = -1;

  /* initially, all particle have empty connection lists */
  for(i = 0; i < Tp->NumGas; i++)
    SphP[i].first_connection = SphP[i].last_connection = -1;

  D->mpi_printf("VORONOI: done with init of connectivity\n");
}

/*! \brief Drops the connectivity.
 *
 *  New in GADGET-4. Without VORONOI_REPAIR_CONNECTIVITY, called before a domain decomposition, which changes the storage order
 *  of the cells that the list refers to (and frees the neighbour tree, behind which the list is stored). With the option, the
 *  domain decomposition repairs the list instead, and this function is called only at FoF/SUBFIND outputs and for the group
 *  finding on the light-cone, after the neighbour tree has been freed: the list may then lie in front of the tree's non-movable
 *  memory blocks. The next create_mesh() starts with an empty list, as at start-up.
 *
 *  \return void
 */
void voronoi::voronoi_free_connectivity(void)
{
#if defined(VORONOI_REPAIR_CONNECTIVITY)
  if(DCMarked)
    Terminate("the list of connections is dropped during a domain decomposition");

  voronoi_free_abandoned_connectivity();

  if(DCAbandoned || (DC && Mem.myblock_has_fixed_successor(DC)))
    Terminate("the list of connections can only be dropped after the neighbour tree has been freed");
#endif

  if(DC)
    {
      Mem.myfree_movable(DC);
      DC = NULL;
    }

  Nvc = 0;
}

/*! \brief Updates connectivity.
 *
 *  \param[in] T Pointer to tessellation.
 *
 *  \return void
 */
void voronoi::voronoi_update_connectivity(tessellation *T)
{
  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;

  int idx, i, k, q, p_task, p_index, q_task, q_index, q_dp_index, q_image_flags;
  MyIDType p_ID;

#if defined(DEBUG_VORONOI_CONNECTIVITY) && (DEBUG_VORONOI_CONNECTIVITY >= 2)
  if(MeshFromScratch) /* GADGET-4 (M13), debug only: the reference mesh built without the list neither reads nor changes it */
    return;
#endif

  TIMER_START(CPU_MESH_DYNAMIC);

#if defined(DEBUG_VORONOI_CONNECTIVITY)
  /* GADGET-4 (M13), debug only: on a task where a non-movable block lies behind the list, the list is moved to the top of the
   * memory stack at every update, so that this path of voronoi_grow_connectivity() runs often; it changes the memory layout
   * (see mesh_prepare()) */
  if(Mem.myblock_has_fixed_successor(DC))
    voronoi_grow_connectivity(MaxNvc, MaxNvc, 1);
#endif

  /* let's clear the connection lists of active particles */
  for(idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
    {
      i = Tp->TimeBinsHydro.ActiveParticleList[idx];
      if(i < 0)
        continue;

      if(i >= Tp->NumGas)
        Terminate("i >= Tp->NumGas");

      q = SphP[i].first_connection;

      if(q >= 0) /* we have connections, let's add them to the free list */
        {
          while(q >= 0)
            {
              Nvc--;
              DC[q].task = -1; /* mark that this is unused */

              if(q == SphP[i].last_connection)
                break;

              q = DC[q].next;
            }

          /* we add the new free spots at the beginning of the free list */
          DC[SphP[i].last_connection].next = FirstUnusedConnection;
          FirstUnusedConnection            = SphP[i].first_connection;

          SphP[i].first_connection = -1;
          SphP[i].last_connection  = -1;
        }
    }

  for(i = 0; i < T->Nvf; i++)
    {
      for(k = 0; k < 2; k++)
        {
          point *DP = T->DP;
          face *VF  = T->VF;

          if(k == 0)
            {
              p_task        = DP[VF[i].p1].task;
              p_index       = DP[VF[i].p1].index;
              p_ID          = DP[VF[i].p1].ID;
              q_task        = DP[VF[i].p2].task;
              q_index       = DP[VF[i].p2].index;
              q_dp_index    = VF[i].p2;
              q_image_flags = (DP[VF[i].p2].image_flags & MASK);
            }
          else
            {
              p_task        = DP[VF[i].p2].task;
              p_index       = DP[VF[i].p2].index;
              p_ID          = DP[VF[i].p2].ID;
              q_task        = DP[VF[i].p1].task;
              q_index       = DP[VF[i].p1].index;
              q_dp_index    = VF[i].p1;
              q_image_flags = (DP[VF[i].p1].image_flags & MASK);
            }

          if(p_task == D->ThisTask && p_index >= 0 && p_index < Tp->NumGas)
            {
              if(Tp->TimeBinSynchronized[P[p_index].getTimeBinHydro()])
                {
                  if(P[p_index].getType() != 0)
                    continue;

                  if(P[p_index].getMass() == 0 && P[p_index].ID.get() == 0)
                    continue; /* skip cells that have been swallowed or dissolved */

                  /* need to add the connection to the other point to this particle */

                  if(FirstUnusedConnection < 0 || Nvc == MaxNvc)
                    {
                      if(!(FirstUnusedConnection < 0 && Nvc == MaxNvc))
                        {
                          Terminate("strange: FirstUnusedConnection=%d Nvc=%d MaxNvc=%d\n", FirstUnusedConnection, Nvc, MaxNvc);
                        }

                      int n, old_MaxNvc = MaxNvc;
                      T->Indi.AllocFacNvc *= ALLOC_INCREASE_FACTOR;
                      MaxNvc = T->Indi.AllocFacNvc;
#if defined(VORONOI_REPAIR_CONNECTIVITY)
                      /* GADGET-4 (M13): moves the list if a non-movable block lies behind it */
                      voronoi_grow_connectivity(old_MaxNvc, MaxNvc, 1);
#else
                      DC = (connection *)Mem.myrealloc_movable(DC, MaxNvc * sizeof(connection));
#endif
                      DP = T->DP;
                      VF = T->VF;

                      FirstUnusedConnection = old_MaxNvc;
                      for(n = old_MaxNvc; n < MaxNvc - 1; n++)
                        {
                          DC[n].next = n + 1;
                          DC[n].task = -1;
                        }
                      DC[MaxNvc - 1].next = -1;
                      DC[MaxNvc - 1].task = -1;
                    }

                  if(SphP[p_index].last_connection >= 0)
                    {
                      DC[SphP[p_index].last_connection].next = FirstUnusedConnection;
                      SphP[p_index].last_connection          = FirstUnusedConnection;
                    }
                  else
                    {
                      SphP[p_index].last_connection  = FirstUnusedConnection;
                      SphP[p_index].first_connection = FirstUnusedConnection;
                    }

                  FirstUnusedConnection = DC[FirstUnusedConnection].next;
                  Nvc++;

                  DC[SphP[p_index].last_connection].task        = q_task;
                  DC[SphP[p_index].last_connection].image_flags = q_image_flags;
                  DC[SphP[p_index].last_connection].ID          = p_ID;

                  if(q_task == D->ThisTask && q_index >= Tp->NumGas)
                    DC[SphP[p_index].last_connection].index = q_index - Tp->NumGas;
                  else
                    DC[SphP[p_index].last_connection].index = q_index;

                  DC[SphP[p_index].last_connection].dp_index = q_dp_index;
                  DC[SphP[p_index].last_connection].vf_index = i; /* index to the corresponding face */

                  if(SphP[p_index].last_connection >= MaxNvc)
                    {
                      Terminate("this is wrong");
                    }
                }
            }

        }
    }

  D->mpi_printf("VORONOI: done with updating connectivity.\n");

  TIMER_STOP(CPU_MESH_DYNAMIC);
}

/*! \brief Remove connection from cell.
 *
 *  \param[in] i Index of cell.
 *
 *  \return void
 */
void voronoi::voronoi_remove_connection(int i)
{
  sph_particle_data *SphP = Tp->SphP;

  int q;
  if((q = SphP[i].first_connection) >= 0) /* we have connections, let's add them to the free list */
    {
      while(q >= 0)
        {
          Nvc--;
          DC[q].task = -1; /* mark that this is unused */

          if(q == SphP[i].last_connection)
            break;

          q = DC[q].next;
        }

      /* we add the new free spots at the beginning of the free list */
      DC[SphP[i].last_connection].next = FirstUnusedConnection;
      FirstUnusedConnection            = SphP[i].first_connection;

      SphP[i].first_connection = -1;
      SphP[i].last_connection  = -1;
    }
}

/*! \brief Sorts Delaunay Points (DP array) along Peano-Hilbert curve.
 *
 *  AREPO: domain/peano.c. The keys are taken on a grid that covers the box and one box length around it, where the
 *  images of the points lie.
 *
 *  \return void
 */
void voronoi::peano_hilbert_order_DP(void)
{
  struct peano_hilbert_data
  {
    peanokey key;
    int index;
  };

  if(Mesh.Ndp)
    {
      peano_hilbert_data *pmp = (peano_hilbert_data *)Mem.mymalloc("pmp", sizeof(peano_hilbert_data) * Mesh.Ndp);
      int *Id                 = (int *)Mem.mymalloc("Id", sizeof(int) * Mesh.Ndp);

      point *DP = Mesh.DP;

      const int bits   = 20;
      const double fac = (1 << bits) / (3 * All.BoxSize);

      for(int i = 0; i < Mesh.Ndp; i++)
        {
          MyIntPosType xyz[3];
          double pos[3] = {DP[i].x, DP[i].y, DP[i].z};

          for(int k = 0; k < 3; k++)
            {
              double v = (pos[k] + All.BoxSize) * fac;

              if(v < 0)
                v = 0;
              if(v > (1 << bits) - 1)
                v = (1 << bits) - 1;

              xyz[k] = (MyIntPosType)v;
            }

          pmp[i].index = i;
          pmp[i].key   = peano_hilbert_key(xyz[0], xyz[1], xyz[2], bits);
        }

      mycxxsort(pmp, pmp + Mesh.Ndp, [](const peano_hilbert_data &a, const peano_hilbert_data &b) {
        if(a.key < b.key)
          return true;
        if(b.key < a.key)
          return false;
        return a.index < b.index;
      });

      for(int i = 0; i < Mesh.Ndp; i++)
        Id[pmp[i].index] = i;

      /* AREPO: reorder_DP() */
      point DPsave, DPsource;
      int idsource, idsave, dest;

      for(int i = 0; i < Mesh.Ndp; i++)
        {
          if(Id[i] != i)
            {
              DPsource = DP[i];

              idsource = Id[i];
              dest     = Id[i];

              do
                {
                  DPsave = DP[dest];
                  idsave = Id[dest];

                  DP[dest] = DPsource;
                  Id[dest] = idsource;

                  if(dest == i)
                    break;

                  DPsource = DPsave;
                  idsource = idsave;

                  dest = idsource;
                }
              while(1);
            }
        }

      Mem.myfree(Id);
      Mem.myfree(pmp);
    }

  D->mpi_printf("VORONOI: Peano-Hilbert of DP points done.\n");
}

#endif /* #if defined(VORONOI) */
