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
 *
 * \file        src/mesh/voronoi/voronoi_ghost_search.c
 * \date        05/2018
 * \brief       Algorithms to search for (ghost) cells from other domains.
 * \details     contains functions:
 *                int voronoi_ghost_search(tessellation * T)
 *                void voronoi_pick_up_additional_DP_points(tessellation * T)
 *                void voronoi_ghost_search_export(int task, int nodeindex,
 *                  int target)
 *                int ngb_treefind_ghost_search(tessellation * T, MyDouble
 *                  searchcenter[3], MyDouble refpos[3], MyFloat hsml, MyFloat
 *                  maxdist, int target, int origin, int mode, int numnodes,
 *                  int *firstnode)
 *                int count_undecided_tetras(tessellation * T)
 *
 * \par Port to GADGET-4
 *
 * Ported to GADGET-4 from AREPO (public version, commit 351aa81), file src/mesh/voronoi/voronoi_ghost_search.c.
 * The functions are members of class voronoi (mesh/mesh.h).
 * - The search itself (ngb_treefind_ghost_search(), the variant without EXTENDED_GHOST_SEARCH) is AREPO's: for a
 *   Delaunay tetrahedron it returns the closest point inside the circumsphere that is not part of the mesh yet, as
 *   the periodic image that is nearest to the reference point. What differs is the tree: the walk goes through
 *   GADGET-4's neighbour tree (integer node centres with offsets to the bounding box of the node's particles, top-level
 *   leaves of other ranks as pseudo particles or as links into shared memory), and positions come from GADGET-4's
 *   integer coordinates.
 * - AREPO arranges the communication with its generic_comm_helpers2.h. GADGET-4's counterpart (generic_comm.h) holds
 *   fixed memory blocks while it works, but the search has to enlarge the movable blocks of the mesh (DP,
 *   ListExports, DP_Buffer) that were allocated before. voronoi_ghost_search() therefore does the same steps with
 *   movable blocks of its own: local search with a list of the nodes to be opened on other ranks, exchange of the
 *   requests, search on the other ranks, return of the result flags, and collection of the points found
 *   (voronoi_pick_up_additional_DP_points()). Imported requests are worked on in the order of the ranks they come
 *   from, so that DP_Buffer is ordered by rank.
 * - Left out: EXTENDED_GHOST_SEARCH, DOUBLE_STENCIL, VERBOSE and the reflective boundaries.
 *
 * \par Major modifications and contributions:
 *
 * - DD.MM.YYYY Description
 * - 24.05.2018 Prepared file for public release -- Rainer Weinberger
 */

#include "gadgetconfig.h"

#if defined(VORONOI) && !defined(ONEDIMS)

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
#include "../../mesh/mesh.h"
#include "../../mpi_utils/mpi_utils.h"
#include "../../sort/cxxsort.h"
#include "../../system/system.h"

/*! \brief Data of a search that is sent to another rank (AREPO: data_in).
 */
struct ghost_search_data_in
{
  MyDouble Pos[3];
  MyDouble RefPos[3];
  MyFloat MaxDist;
  int Origin;

  int Firstnode; /*!< index of the first node of this search in the list of nodes sent along */
  int Numnodes;  /*!< number of nodes of this search */
};

/*! \brief Main routine to perform ghost search.
 *
 *  \param[in, out] T Pointer to tessellation.
 *
 *  \return Number of additional points.
 */
int voronoi::voronoi_ghost_search(tessellation *T)
{
  int i, j, q, ndone, ndone_flag;

  NadditionalPoints = 0;

  /* allocate buffers to arrange communication; all of them are movable blocks, because the blocks of the mesh that were
   * allocated before them may have to grow during the search */

  send_count_new = (int *)Mem.mymalloc_movable(&send_count_new, "send_count_new", D->NTask * sizeof(int));

  MaxN_DP_Buffer = T->Indi.AllocFacN_DP_Buffer;
  DP_Buffer      = (point *)Mem.mymalloc_movable(&DP_Buffer, "DP_Buffer", MaxN_DP_Buffer * sizeof(point));

  struct count_data
  {
    int Count;
    int CountNodes;
  };

  count_data *Send = (count_data *)Mem.mymalloc_movable(&Send, "Send", D->NTask * sizeof(count_data));
  count_data *Recv = (count_data *)Mem.mymalloc_movable(&Recv, "Recv", D->NTask * sizeof(count_data));

  int *Send_offset       = (int *)Mem.mymalloc_movable(&Send_offset, "Send_offset", D->NTask * sizeof(int));
  int *Send_offset_nodes = (int *)Mem.mymalloc_movable(&Send_offset_nodes, "Send_offset_nodes", D->NTask * sizeof(int));
  int *Recv_offset       = (int *)Mem.mymalloc_movable(&Recv_offset, "Recv_offset", D->NTask * sizeof(int));
  int *Recv_offset_nodes = (int *)Mem.mymalloc_movable(&Recv_offset_nodes, "Recv_offset_nodes", D->NTask * sizeof(int));

  /* the number of node exports after which the local search is interrupted to do the exchange */
  size_t bytes_per_export = sizeof(ghost_search_export_data) + 2 * sizeof(ghost_search_data_in) + 4 * sizeof(int);
  size_t max_exports      = (size_t)(0.05 * Mem.FreeBytes) / bytes_per_export;
  if(max_exports < 1024)
    max_exports = 1024;
  if(max_exports > 100000000)
    max_exports = 100000000;

  MaxNGhostExports = 1024;
  GhostExports     = (ghost_search_export_data *)Mem.mymalloc_movable(&GhostExports, "GhostExports",
                                                                      MaxNGhostExports * sizeof(ghost_search_export_data));

  int NextParticle = 0;

  do
    {
      for(j = 0; j < D->NTask; j++)
        send_count_new[j] = 0;

      N_DP_Buffer   = 0;
      NGhostExports = 0;

      /* do local particles and prepare export list (AREPO: kernel_local()) */
      while(1)
        {
          if((size_t)NGhostExports >= max_exports)
            break;

          i = NextParticle++;

          if(i >= T->Ndt)
            break;

          if((T->DTF[i] & 2) == 0) /* DT that is not flagged as tested ok */
            {
              T->DTF[i] |= 2; /* if we find a particle, need to clear this flag again! */

              point *DP = T->DP;
              tetra *DT = T->DT;

              if(DT[i].t[0] < 0) /* deleted ? */
                continue;

              if(DT[i].p[0] == DPinfinity || DT[i].p[1] == DPinfinity || DT[i].p[2] == DPinfinity)
                continue;

#ifndef TWODIMS
              if(DT[i].p[3] == DPinfinity)
                continue;
#endif /* #ifndef TWODIMS */

              for(j = 0, q = -1; j < (NUMDIMS + 1); j++)
                {
                  if(DP[DT[i].p[j]].task == D->ThisTask)
                    if(DP[DT[i].p[j]].index >= 0 && DP[DT[i].p[j]].index < Tp->NumGas)
                      {
                        if(Tp->TimeBinSynchronized[Tp->P[DP[DT[i].p[j]].index].getTimeBinHydro()])
                          {
                            q = DT[i].p[j];
                            break;
                          }
                      }
                }

              if(j == (NUMDIMS + 1)) /* this triangle does not have a local point. No need to test it */
                continue;

              if(q == -1)
                Terminate("q==-1");

              /* AREPO: voronoi_ghost_search_evaluate() in MODE_LOCAL_PARTICLES */
              MyDouble pos[3], refpos[3];

              pos[0]    = T->DTC[i].cx;
              pos[1]    = T->DTC[i].cy;
              pos[2]    = T->DTC[i].cz;
              refpos[0] = T->DP[q].x;
              refpos[1] = T->DP[q].y;
              refpos[2] = T->DP[q].z;

              double maxdist = Tp->SphP[T->DP[q].index].Hsml;

              double dx = refpos[0] - pos[0];
              double dy = refpos[1] - pos[1];
              double dz = refpos[2] - pos[2];

              double h = 1.0001 * sqrt(dx * dx + dy * dy + dz * dz);

              if(maxdist < 2 * h)
                T->DTF[i] -= (T->DTF[i] & 2); /* since we restrict the search radius, we are not guaranteed to search the full
                                                 circumcircle of the triangle */

              int numngb = ngb_treefind_ghost_search(T, pos, refpos, h, maxdist, i, D->ThisTask, MODE_LOCAL_PARTICLES, 1, NULL);

              if(numngb) /* AREPO: out2particle() */
                T->DTF[i] -= (T->DTF[i] & 2);
            }
        }

      /* do all necessary bookkeeping and the data exchange (AREPO: generic_exchange()) */

      /* the list is ordered by the index of the tetrahedron already; a stable sort by rank keeps this order */
      mycxxsort(GhostExports, GhostExports + NGhostExports, [](const ghost_search_export_data &a, const ghost_search_export_data &b) {
        if(a.Task != b.Task)
          return a.Task < b.Task;
        if(a.Index != b.Index)
          return a.Index < b.Index;
        return a.Seq < b.Seq;
      });

      for(j = 0; j < D->NTask; j++)
        Send[j].Count = Send[j].CountNodes = 0;

      for(j = 0; j < NGhostExports; j++)
        {
          if(j == 0 || GhostExports[j].Task != GhostExports[j - 1].Task || GhostExports[j].Index != GhostExports[j - 1].Index)
            Send[GhostExports[j].Task].Count++;

          Send[GhostExports[j].Task].CountNodes++;
        }

      myMPI_Alltoall(Send, sizeof(count_data), MPI_BYTE, Recv, sizeof(count_data), MPI_BYTE, D->Communicator);

      int nexport = 0, nexportnodes = 0, nimport = 0, nimportnodes = 0;

      for(j = 0; j < D->NTask; j++)
        {
          Send_offset[j]       = nexport;
          Send_offset_nodes[j] = nexportnodes;
          Recv_offset[j]       = nimport;
          Recv_offset_nodes[j] = nimportnodes;

          nexport += Send[j].Count;
          nexportnodes += Send[j].CountNodes;
          nimport += Recv[j].Count;
          nimportnodes += Recv[j].CountNodes;
        }

      ghost_search_data_in *DataIn =
          (ghost_search_data_in *)Mem.mymalloc_movable(&DataIn, "DataIn", nexport * sizeof(ghost_search_data_in));
      int *DataIndex               = (int *)Mem.mymalloc_movable(&DataIndex, "DataIndex", nexport * sizeof(int));
      int *NodeIn                  = (int *)Mem.mymalloc_movable(&NodeIn, "NodeIn", nexportnodes * sizeof(int));
      int *DataOut                 = (int *)Mem.mymalloc_movable(&DataOut, "DataOut", nexport * sizeof(int));
      ghost_search_data_in *DataGet =
          (ghost_search_data_in *)Mem.mymalloc_movable(&DataGet, "DataGet", nimport * sizeof(ghost_search_data_in));
      int *NodeGet    = (int *)Mem.mymalloc_movable(&NodeGet, "NodeGet", nimportnodes * sizeof(int));
      int *DataResult = (int *)Mem.mymalloc_movable(&DataResult, "DataResult", nimport * sizeof(int));

      /* prepare particle data for export (AREPO: particle2in()) */
      for(j = 0, i = -1; j < NGhostExports; j++)
        {
          int task = GhostExports[j].Task;

          if(j == 0 || task != GhostExports[j - 1].Task || GhostExports[j].Index != GhostExports[j - 1].Index)
            {
              i++;

              int target = GhostExports[j].Index;

              point *DP = T->DP;
              tetra *DT = T->DT;

              int k;
              for(k = 0, q = -1; k < (NUMDIMS + 1); k++)
                {
                  if(DP[DT[target].p[k]].task == D->ThisTask)
                    if(DP[DT[target].p[k]].index >= 0 && DP[DT[target].p[k]].index < Tp->NumGas)
                      {
                        if(Tp->TimeBinSynchronized[Tp->P[DP[DT[target].p[k]].index].getTimeBinHydro()])
                          {
                            q = DT[target].p[k];
                            break;
                          }
                      }
                }

              if(q == -1)
                Terminate("q=-1");

              DataIn[i].Pos[0] = T->DTC[target].cx;
              DataIn[i].Pos[1] = T->DTC[target].cy;
              DataIn[i].Pos[2] = T->DTC[target].cz;

              DataIn[i].RefPos[0] = DP[q].x;
              DataIn[i].RefPos[1] = DP[q].y;
              DataIn[i].RefPos[2] = DP[q].z;

              DataIn[i].Origin = D->ThisTask;

              DataIn[i].MaxDist = Tp->SphP[DP[q].index].Hsml;

              DataIn[i].Firstnode = j - Send_offset_nodes[task];
              DataIn[i].Numnodes  = 0;

              DataIndex[i] = target;
            }

          DataIn[i].Numnodes++;
          NodeIn[j] = GhostExports[j].Node;
        }

      /* exchange particle data */
      for(int ngrp = 1; ngrp < (1 << D->PTask); ngrp++)
        {
          int recvTask = D->ThisTask ^ ngrp;

          if(recvTask < D->NTask)
            {
              if(Send[recvTask].Count > 0 || Recv[recvTask].Count > 0)
                {
                  myMPI_Sendrecv(&DataIn[Send_offset[recvTask]], Send[recvTask].Count * sizeof(ghost_search_data_in), MPI_BYTE,
                                 recvTask, TAG_HYDRO_A, &DataGet[Recv_offset[recvTask]],
                                 Recv[recvTask].Count * sizeof(ghost_search_data_in), MPI_BYTE, recvTask, TAG_HYDRO_A,
                                 D->Communicator, MPI_STATUS_IGNORE);

                  myMPI_Sendrecv(&NodeIn[Send_offset_nodes[recvTask]], Send[recvTask].CountNodes * sizeof(int), MPI_BYTE, recvTask,
                                 TAG_GRAV_B, &NodeGet[Recv_offset_nodes[recvTask]], Recv[recvTask].CountNodes * sizeof(int),
                                 MPI_BYTE, recvTask, TAG_GRAV_B, D->Communicator, MPI_STATUS_IGNORE);
                }
            }
        }

      /* now do the particles that were sent to us (AREPO: kernel_imported()); they are ordered by the rank of their origin */
      for(int task = 0; task < D->NTask; task++)
        for(j = 0; j < Recv[task].Count; j++)
          {
            int target = Recv_offset[task] + j;

            /* note: we do not use pointers into DataGet here, because DataGet may be moved in a realloc operation */
            MyDouble pos[3], refpos[3];

            pos[0]         = DataGet[target].Pos[0];
            pos[1]         = DataGet[target].Pos[1];
            pos[2]         = DataGet[target].Pos[2];
            refpos[0]      = DataGet[target].RefPos[0];
            refpos[1]      = DataGet[target].RefPos[1];
            refpos[2]      = DataGet[target].RefPos[2];
            double maxdist = DataGet[target].MaxDist;
            int origin     = DataGet[target].Origin;
            int numnodes   = DataGet[target].Numnodes;
            int *firstnode = &NodeGet[Recv_offset_nodes[task] + DataGet[target].Firstnode];

            double dx = refpos[0] - pos[0];
            double dy = refpos[1] - pos[1];
            double dz = refpos[2] - pos[2];

            double h = 1.0001 * sqrt(dx * dx + dy * dy + dz * dz);

            int numngb = ngb_treefind_ghost_search(T, pos, refpos, h, maxdist, target, origin, MODE_IMPORTED_PARTICLES, numnodes,
                                                   firstnode);

            DataResult[target] = numngb;
          }

      /* exchange the results */
      for(int ngrp = 1; ngrp < (1 << D->PTask); ngrp++)
        {
          int recvTask = D->ThisTask ^ ngrp;

          if(recvTask < D->NTask)
            {
              if(Send[recvTask].Count > 0 || Recv[recvTask].Count > 0)
                {
                  myMPI_Sendrecv(&DataResult[Recv_offset[recvTask]], Recv[recvTask].Count * sizeof(int), MPI_BYTE, recvTask,
                                 TAG_HYDRO_B, &DataOut[Send_offset[recvTask]], Send[recvTask].Count * sizeof(int), MPI_BYTE,
                                 recvTask, TAG_HYDRO_B, D->Communicator, MPI_STATUS_IGNORE);
                }
            }
        }

      /* add the results to the local particles (AREPO: out2particle()) */
      for(j = 0; j < nexport; j++)
        if(DataOut[j])
          T->DTF[DataIndex[j]] -= (T->DTF[DataIndex[j]] & 2);

      Mem.myfree_movable(DataResult);
      Mem.myfree_movable(NodeGet);
      Mem.myfree_movable(DataGet);
      Mem.myfree_movable(DataOut);
      Mem.myfree_movable(NodeIn);
      Mem.myfree_movable(DataIndex);
      Mem.myfree_movable(DataIn);

      voronoi_pick_up_additional_DP_points(T);

      if(NextParticle >= T->Ndt)
        ndone_flag = 1;
      else
        ndone_flag = 0;

      MPI_Allreduce(&ndone_flag, &ndone, 1, MPI_INT, MPI_SUM, D->Communicator);
    }
  while(ndone < D->NTask);

  Mem.myfree_movable(GhostExports);
  Mem.myfree_movable(Recv_offset_nodes);
  Mem.myfree_movable(Recv_offset);
  Mem.myfree_movable(Send_offset_nodes);
  Mem.myfree_movable(Send_offset);
  Mem.myfree_movable(Recv);
  Mem.myfree_movable(Send);
  Mem.myfree_movable(DP_Buffer);
  Mem.myfree_movable(send_count_new);

  return NadditionalPoints;
}

/*! \brief Gets additional Delaunay points.
 *
 *  \return void
 */
void voronoi::voronoi_pick_up_additional_DP_points(tessellation *T)
{
  int nimport;

  /* GADGET-4: the data blocks stored in DP_Buffer are ordered according to processor rank (AREPO: in a permutated way) */

  int *Send_count  = (int *)Mem.mymalloc_movable(&Send_count, "Send_count", D->NTask * sizeof(int));
  int *Send_offset = (int *)Mem.mymalloc_movable(&Send_offset, "Send_offset", D->NTask * sizeof(int));
  int *Recv_count  = (int *)Mem.mymalloc_movable(&Recv_count, "Recv_count", D->NTask * sizeof(int));
  int *Recv_offset = (int *)Mem.mymalloc_movable(&Recv_offset, "Recv_offset", D->NTask * sizeof(int));

  memcpy(Send_count, send_count_new, D->NTask * sizeof(int));

  Send_offset[0] = 0;
  for(int j = 1; j < D->NTask; j++)
    Send_offset[j] = Send_offset[j - 1] + Send_count[j - 1];

  myMPI_Alltoall(Send_count, 1, MPI_INT, Recv_count, 1, MPI_INT, D->Communicator);

  Recv_offset[0] = 0;
  nimport        = Recv_count[0];

  for(int j = 1; j < D->NTask; j++)
    {
      nimport += Recv_count[j];
      Recv_offset[j] = Recv_offset[j - 1] + Recv_count[j - 1];
    }

  while(nimport + T->Ndp > T->MaxNdp)
    {
      T->Indi.AllocFacNdp *= ALLOC_INCREASE_FACTOR;
      T->MaxNdp = T->Indi.AllocFacNdp;
      T->DP -= 5;
      T->DP = (point *)Mem.myrealloc_movable(T->DP, (T->MaxNdp + 5) * sizeof(point));
      T->DP += 5;

      if(nimport + T->Ndp > T->MaxNdp && Tp->NumGas == 0)
        Terminate("nimport + Ndp > MaxNdp");
    }

  /* get the delaunay points */
  for(int ngrp = 1; ngrp < (1 << D->PTask); ngrp++)
    {
      int recvTask = D->ThisTask ^ ngrp;

      if(recvTask < D->NTask)
        {
          if(Send_count[recvTask] > 0 || Recv_count[recvTask] > 0)
            {
              /* get the particles */
              myMPI_Sendrecv(&DP_Buffer[Send_offset[recvTask]], Send_count[recvTask] * sizeof(point), MPI_BYTE, recvTask, TAG_DENS_B,
                             &T->DP[T->Ndp + Recv_offset[recvTask]], Recv_count[recvTask] * sizeof(point), MPI_BYTE, recvTask,
                             TAG_DENS_B, D->Communicator, MPI_STATUS_IGNORE);
            }
        }
    }

  T->Ndp += nimport;
  NadditionalPoints += nimport;

  if(N_DP_Buffer > Largest_N_DP_Buffer)
    Largest_N_DP_Buffer = N_DP_Buffer;

  Mem.myfree_movable(Recv_offset);
  Mem.myfree_movable(Recv_count);
  Mem.myfree_movable(Send_offset);
  Mem.myfree_movable(Send_count);
}

/*! \brief Notes that a search has to be continued in a tree node of another rank.
 *
 *  Takes the place of ngb_treefind_export_node_threads() of AREPO.
 *
 *  \param[in] task Rank that stores the node.
 *  \param[in] nodeindex Index of the top-level node to be opened there.
 *  \param[in] target Index of the Delaunay tetrahedron that is tested.
 *
 *  \return void
 */
void voronoi::voronoi_ghost_search_export(int task, int nodeindex, int target)
{
  if(task < 0 || task >= D->NTask)
    Terminate("task < 0 || task >= D->NTask");

  if(task == D->ThisTask)
    return;

  if(NGhostExports >= MaxNGhostExports)
    {
      MaxNGhostExports = ALLOC_INCREASE_FACTOR * MaxNGhostExports + 1024;
      GhostExports =
          (ghost_search_export_data *)Mem.myrealloc_movable(GhostExports, MaxNGhostExports * sizeof(ghost_search_export_data));
    }

  GhostExports[NGhostExports].Task  = task;
  GhostExports[NGhostExports].Index = target;
  GhostExports[NGhostExports].Node  = nodeindex;
  GhostExports[NGhostExports].Seq   = NGhostExports;
  NGhostExports++;
}

/*! \brief Tree-search algorithm for ghost cells without EXTENDED_GHOST_SEARCH.
 *
 *  \param[in] T Pointer to tessellation.
 *  \param[in] searchcenter[3] Postion of the search center.
 *  \param[in] refpos[3] Reference position.
 *  \param[in] hsml Search radius.
 *  \param[in] maxdist Maximum distance.
 *  \param[in] target Index in DTF array.
 *  \param[in] origin Original task.
 *  \param[in] mode Mode (local/imported).
 *  \param[in] numnodes Number of nodes.
 *  \param[in] firstnode Index of first node.
 *
 *  \return Number of points found.
 */
int voronoi::ngb_treefind_ghost_search(tessellation *T, MyDouble searchcenter[3], MyDouble refpos[3], MyFloat hsml, MyFloat maxdist,
                                       int target, int origin, int mode, int numnodes, int *firstnode)
{
  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;

  int i, k, numngb, no, p;
  int image_flag = 0;
  ngbnode *current;
  MyDouble x, y, z, dx, dy, dz;
  int listp;
  double dx_ref, dy_ref, dz_ref, mindistance, thisdistance, maxdistSquared, hsmlSquared;
  double min_x = 0, min_y = 0, min_z = 0;
  int min_p = 0, min_imageflag = 0;
  double offx, offy, offz;
  MyFloat search_min[3], search_max[3], search_max_Lsub[3], search_min_Ladd[3];
  MyFloat refsearch_min[3], refsearch_max[3], refsearch_max_Lsub[3], refsearch_min_Ladd[3];

  for(i = 0; i < 3; i++)
    {
      search_min[i]    = searchcenter[i] - hsml;
      search_max[i]    = searchcenter[i] + hsml;
      refsearch_min[i] = refpos[i] - maxdist;
      refsearch_max[i] = refpos[i] + maxdist;
    }

  search_max_Lsub[0]    = search_max[0] - boxSize_X;
  search_min_Ladd[0]    = search_min[0] + boxSize_X;
  refsearch_max_Lsub[0] = refsearch_max[0] - boxSize_X;
  refsearch_min_Ladd[0] = refsearch_min[0] + boxSize_X;

  search_max_Lsub[1]    = search_max[1] - boxSize_Y;
  search_min_Ladd[1]    = search_min[1] + boxSize_Y;
  refsearch_max_Lsub[1] = refsearch_max[1] - boxSize_Y;
  refsearch_min_Ladd[1] = refsearch_min[1] + boxSize_Y;

  search_max_Lsub[2]    = search_max[2] - boxSize_Z;
  search_min_Ladd[2]    = search_min[2] + boxSize_Z;
  refsearch_max_Lsub[2] = refsearch_max[2] - boxSize_Z;
  refsearch_min_Ladd[2] = refsearch_min[2] + boxSize_Z;

  numngb      = 0;
  mindistance = 1.0e70;

  maxdistSquared = maxdist * maxdist;
  hsmlSquared    = hsml * hsml;

  numngb = 0;

  for(k = 0; k < numnodes; k++)
    {
      if(mode == MODE_LOCAL_PARTICLES)
        {
          no = MaxPart; /* root node */
        }
      else
        {
          no = firstnode[k];
          no = get_nodep(no)->nextnode; /* open it */
        }

      while(no >= 0)
        {
          if(no < MaxPart) /* single particle */
            {
              p  = no;
              no = Nextnode[no];

              if(P[p].getType() > 0)
                continue;

              if(P[p].getMass() == 0 && P[p].ID.get() == 0)
                continue; /* skip cells that have been swallowed or eliminated */

              if(P[p].get_Ti_Current() != All.Ti_Current)
                {
                  Tp->drift_particle(&P[p], &SphP[p], All.Ti_Current);
                }

              /* GADGET-4: the position of the mesh-generating point in the box, from the integer coordinates */
              double pos[3];
              Tp->intpos_to_pos(P[p].IntPos, pos);

              offx = offy = offz = 0;

              image_flag = 0; /* for each coordinates there are three possibilities. We
                                 encode them to basis three, i.e. x*3^0 + y*3^1 + z*3^2 */

              if(pos[0] - refpos[0] < -boxHalf_X)
                {
                  offx = boxSize_X;
                  image_flag += 1;
                }
              else if(pos[0] - refpos[0] > boxHalf_X)
                {
                  offx = -boxSize_X;
                  image_flag += 2;
                }

              if(pos[1] - refpos[1] < -boxHalf_Y)
                {
                  offy = boxSize_Y;
                  image_flag += 1 * 3;
                }
              else if(pos[1] - refpos[1] > boxHalf_Y)
                {
                  offy = -boxSize_Y;
                  image_flag += 2 * 3;
                }

#if !defined(TWODIMS)
              if(pos[2] - refpos[2] < -boxHalf_Z)
                {
                  offz = boxSize_Z;
                  image_flag += 1 * 9;
                }
              else if(pos[2] - refpos[2] > boxHalf_Z)
                {
                  offz = -boxSize_Z;
                  image_flag += 2 * 9;
                }
#endif /* #if !defined(TWODIMS) */

              x = pos[0];
              y = pos[1];
              z = pos[2];

              x += offx;
              y += offy;
              z += offz;

              dx_ref = x - refpos[0];
              dy_ref = y - refpos[1];
              dz_ref = z - refpos[2];

              if((thisdistance = dx_ref * dx_ref + dy_ref * dy_ref + dz_ref * dz_ref) > maxdistSquared)
                continue;

              dx = x - searchcenter[0];
              dy = y - searchcenter[1];
              dz = z - searchcenter[2];

              if(dx * dx + dy * dy + dz * dz > hsmlSquared)
                continue;

              /* now we need to check whether this particle has already been sent to
                 the requesting cpu for this particular image shift */

              if(thisdistance >= mindistance)
                continue;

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

                          listp = ListExports[listp].nextexport;
                        }

                      if(listp >= 0)
                        if((ListExports[listp].image_bits & (1 << image_flag))) /* already in list */
                          continue;
                    }
                  else
                    {
                      if((ListExports[List_P[p].currentexport].image_bits & (1 << image_flag))) /* already in list */
                        continue;
                    }
                }

              /* here we have found a new closest particle that has not been inserted yet */

              numngb        = 1;
              mindistance   = thisdistance;
              min_p         = p;
              min_imageflag = image_flag;
              min_x         = x;
              min_y         = y;
              min_z         = z;

              maxdistSquared = thisdistance;
            }
          else if(no < MaxPart + MaxNodes) /* internal node */
            {
              if(mode == MODE_IMPORTED_PARTICLES)
                {
                  if(no < FirstNonTopLevelNode) /* we reached a top-level node again, which means that we are done with the branch */
                    break;
                }

              current = get_nodep(no);

              int nosaved = no;

              no = current->sibling; /* in case the node can be discarded */

              /* GADGET-4: the root node is always opened (its full node length can't be stored in the integer type) */
              if(current->level > LEVEL_ALWAYS_OPEN)
                {
                  if(current->Ti_Current != All.Ti_Current)
                    {
                      current->drift_node(All.Ti_Current, Tp);
                    }

                  /* GADGET-4: the bounding box of the particles of the node, from the integer coordinates of the node centre
                   * and the offsets of the box relative to it (AREPO: range_min, range_max) */
                  double range_min[3], range_max[3];

                  for(i = 0; i < 3; i++)
                    {
#ifdef RANDOMIZE_DOMAINCENTER
                      /* in the coordinates of the cells, i.e. without the random shift of the box, as intpos_to_pos() gives
                       * them (integer wrap-around maps the centre into the box; a box may extend beyond its faces, which the
                       * tests below with the images of the search region handle) */
                      double center = ((MyIntPosType)(current->center[i] - Tp->CurrentShiftVector[i])) * Tp->FacIntToCoord;
#else
                      double center = current->center[i] * Tp->FacIntToCoord;
#endif

                      range_min[i] = center + current->center_offset_min[i] * Tp->FacIntToCoord;
                      range_max[i] = center + current->center_offset_max[i] * Tp->FacIntToCoord;
                    }

                  if(search_min[0] > range_max[0] && search_max_Lsub[0] < range_min[0])
                    continue;
                  if(search_min_Ladd[0] > range_max[0] && search_max[0] < range_min[0])
                    continue;

                  if(search_min[1] > range_max[1] && search_max_Lsub[1] < range_min[1])
                    continue;
                  if(search_min_Ladd[1] > range_max[1] && search_max[1] < range_min[1])
                    continue;

                  if(search_min[2] > range_max[2] && search_max_Lsub[2] < range_min[2])
                    continue;
                  if(search_min_Ladd[2] > range_max[2] && search_max[2] < range_min[2])
                    continue;

                  /* now deal with the search region of the reference point */

                  if(refsearch_min[0] > range_max[0] && refsearch_max_Lsub[0] < range_min[0])
                    continue;
                  if(refsearch_min_Ladd[0] > range_max[0] && refsearch_max[0] < range_min[0])
                    continue;

                  if(refsearch_min[1] > range_max[1] && refsearch_max_Lsub[1] < range_min[1])
                    continue;
                  if(refsearch_min_Ladd[1] > range_max[1] && refsearch_max[1] < range_min[1])
                    continue;

                  if(refsearch_min[2] > range_max[2] && refsearch_max_Lsub[2] < range_min[2])
                    continue;
                  if(refsearch_min_Ladd[2] > range_max[2] && refsearch_max[2] < range_min[2])
                    continue;
                }

              /* GADGET-4: a top-level leaf of another rank that shares the memory with this rank is linked directly to the
               * branch of that rank, instead of to a pseudo particle. The mesh code does not read the memory of other ranks:
               * the search is exported, as for a pseudo particle. */
              p = current->nextnode;

              if(p < MaxPart || (p >= FirstNonTopLevelNode && p < MaxPart + MaxNodes))
                {
                  if(current->nextnode_shmrank != TreeSharedMem_ThisTask)
                    {
                      if(mode == MODE_IMPORTED_PARTICLES)
                        Terminate("mode == MODE_IMPORTED_PARTICLES should not occur here");

                      int task = D->ThisTask + current->nextnode_shmrank - TreeSharedMem_ThisTask;

                      if(target >= 0) /* if no target is given, export will not occur */
                        voronoi_ghost_search_export(task, nosaved, target);

                      continue;
                    }
                }

              no = current->nextnode; /* ok, we need to open the node */
            }
          else if(no >= ImportedNodeOffset) /* point from imported nodelist */
            {
              Terminate("do not expect imported points here");
            }
          else /* pseudo particle */
            {
              /* GADGET-4: a top-level leaf without particles holds a pseudo particle also on the rank that it belongs to, so
               * that an imported search can arrive here (AREPO stops in this case); there is nothing to do then */
              if(mode == MODE_LOCAL_PARTICLES)
                if(target >= 0) /* if no target is given, export will not occur */
                  voronoi_ghost_search_export(D->TaskOfLeaf[no - (MaxPart + MaxNodes)], NodeIndex[no - (MaxPart + MaxNodes)],
                                              target);

              no = Nextnode[no - MaxNodes];
              continue;
            }
        }
    }

  if(numngb)
    {
      p = min_p;

      image_flag = min_imageflag;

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
                          ListExports =
                              (struct list_export_data *)Mem.myrealloc_movable(ListExports, MaxNinlist * sizeof(struct list_export_data));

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
              MaxNinlist  = T->Indi.AllocFacNinlist;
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

      if((ListExports[List_P[p].currentexport].image_bits & (1 << image_flag)))
        Terminate("this should not happen");

      ListExports[List_P[p].currentexport].image_bits |= (1 << image_flag);

      /* add the particle to the ones that need to be exported */

      if(P[p].get_Ti_Current() != All.Ti_Current)
        Terminate("surprise! we don't expect this here anymore");

      if(origin == D->ThisTask)
        {
          if(mode == MODE_IMPORTED_PARTICLES)
            Terminate("mode==1: how can this be?");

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
          dp->x     = min_x;
          dp->y     = min_y;
          dp->z     = min_z;
          dp->task  = D->ThisTask;
          dp->ID    = P[p].ID.get();
          if(image_flag)
            dp->index = p + Tp->NumGas; /* this is a replicated/mirrored local point */
          else
            dp->index = p; /* this is actually a local point that wasn't made part of the mesh yet */
          dp->originalindex = p;
          dp->timebin       = P[p].getTimeBinHydro();
          dp->image_flags   = (1 << image_flag);
          T->Ndp++;
          NadditionalPoints++;
        }
      else
        {
          if(mode == MODE_LOCAL_PARTICLES)
            Terminate("mode == 0: how can this be?");

          if(N_DP_Buffer >= MaxN_DP_Buffer)
            {
              T->Indi.AllocFacN_DP_Buffer *= ALLOC_INCREASE_FACTOR;
              MaxN_DP_Buffer = T->Indi.AllocFacN_DP_Buffer;
              DP_Buffer      = (point *)Mem.myrealloc_movable(DP_Buffer, MaxN_DP_Buffer * sizeof(point));

              if(N_DP_Buffer >= MaxN_DP_Buffer)
                Terminate("(N_DP_Buffer >= MaxN_DP_Buffer");
            }

          SphP[p].ActiveArea = 0;

          DP_Buffer[N_DP_Buffer].x             = min_x;
          DP_Buffer[N_DP_Buffer].y             = min_y;
          DP_Buffer[N_DP_Buffer].z             = min_z;
          DP_Buffer[N_DP_Buffer].ID            = P[p].ID.get();
          DP_Buffer[N_DP_Buffer].task          = D->ThisTask;
          DP_Buffer[N_DP_Buffer].index         = p;
          DP_Buffer[N_DP_Buffer].originalindex = p;
          DP_Buffer[N_DP_Buffer].timebin       = P[p].getTimeBinHydro();
          DP_Buffer[N_DP_Buffer].image_flags   = (1 << image_flag);
          send_count_new[origin]++;
          N_DP_Buffer++;
        }
    }

  return numngb;
}

/*! \brief Counts up undecided tetrahedra.
 *
 *  \param[in] T Pointer to tessellation.
 *
 *  \return (Local) number of undecided tetrahedra.
 */
int voronoi::count_undecided_tetras(tessellation *T)
{
  int i, count;

  for(i = 0, count = 0; i < T->Ndt; i++)
    if((T->DTF[i] & 2) == 0)
      count++;

  return count;
}

#endif /* #if defined(VORONOI) && !defined(ONEDIMS) */
