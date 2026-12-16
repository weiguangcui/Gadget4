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
 * \file        src/domain_DC_update.c
 * \date        05/2018
 * \brief       Algorithms for voronoi dynamic update
 * \details     contains functions:
 *                void domain_prepare_voronoi_dynamic_update(void)  (AREPO: src/domain/domain.c)
 *                void domain_voronoi_dynamic_flag_particles(void)  (AREPO: src/domain/domain.c)
 *                void domain_mark_in_trans_table(int i)
 *                void domain_voronoi_dynamic_update_execute(void)  (AREPO: src/domain/domain.c)
 *                void domain_exchange_and_update_DC(void)
 *              new in GADGET-4:
 *                void voronoi_grow_connectivity(int old_maxnvc, int new_maxnvc, int may_move)
 *                void voronoi_free_abandoned_connectivity(void)
 *
 *
 * \par Port to GADGET-4
 *
 * Ported to GADGET-4 from AREPO (public version, commit 351aa81), file src/domain/domain_DC_update.c, together with the
 * three functions of src/domain/domain.c that call it (milestone M13, compiled with VORONOI_REPAIR_CONNECTIVITY). The
 * functions are members of class voronoi (mesh/mesh.h), as are AREPO's global variables trans_table and N_trans. GADGET-4's
 * domain decomposition (domain/domain.cc) calls domain_voronoi_dynamic_flag_particles() at the start of
 * domain_rearrange_particle_sequence() and domain_voronoi_dynamic_update_execute() after the local Peano-Hilbert reordering
 * of every STANDARD decomposition of the simulation particles, the places of AREPO's calls; no other decomposition (SUBFIND,
 * light-cone particles) calls them. The structure of the repair is AREPO's: a translation table from the old to the new
 * (task, index) of each cell, the transcription of the neighbours' (task, index), the transport of the entries to the new
 * task of their cell, and the relinking of the chains with a new free list. Changes:
 * - Old and new places of a cell are matched by the old index and task that the cell carries through GADGET-4's particle
 *   exchange in SphP.first_connection and SphP.last_connection, which domain_mark_in_trans_table() writes there (the chain
 *   itself is copied into the translation table first); AREPO matches the IDs, with sorts on both sides. No ID and no sort
 *   are needed, and domain/domain_exchange.cc is not changed. AREPO's domain_compare_*() functions are therefore not ported.
 * - domain_mark_in_trans_table() has a different signature and meaning: AREPO's (i, task) writes the new task of the cell
 *   into DC[].next of the cell's entries, which destroys the chains until the relink; here DC is not touched, and the new
 *   task becomes known only after the exchange (step 1).
 * - The relink keeps the order of the entries of each chain: entries arrive grouped by owner in chain order and are linked
 *   in this order, where AREPO sorts DC by owner ID with qsort (not stable). The result is the old list, translated, minus the
 *   entries of cells that have gone; it does not depend on slot numbers, AllocFacNvc or the memory layout. The last entry of
 *   a chain gets next = -1 (AREPO links it to the next owner's entries; traversals stop at last_connection anyway).
 * - Entries of cells that have gone (stars, dissolved cells) are neither transcribed nor transported, nor are entries that
 *   belong to no chain; AREPO transcribes them (and would misroute the latter).
 * - The periodic image flags of the entries are neither transported with the wrap bits nor corrected (AREPO: trans_table's
 *   "wrapped", domain/domain_box.c, and the correction in step 2): GADGET-4 determines the image of a neighbour from the
 *   present positions when the list is used (voronoi_dynamic_update.cc, nearest_image_flags()).
 * - If the list fills DC exactly (Nvc == MaxNvc), no entry is changed; AREPO then sets task = -1 of its last valid entry.
 * - The repair is done whenever the list exists (AREPO: if Largest_Nvc > 0), so that first/last_connection are always
 *   rewritten. Local neighbours are transcribed in place (AREPO sends them to the own task). All buffers are movable Mem
 *   blocks, and the exchanges use myMPI_Sendrecv() with byte counts of type size_t on the domain's communicator.
 * - Always-on checks: the old index and task of each cell, cells reported twice, indices in range, loops and entries in two
 *   chains (marked through the stale dp_index), and the owner ID of each entry after the transport (AREPO: "strange").
 * - Memory: after a decomposition the list lies in front of the neighbour tree, whose non-movable blocks it cannot pass.
 *   voronoi_grow_connectivity() moves it to the top of the memory stack when it must grow while such a block lies behind
 *   it; the old block is freed by voronoi::treefree() (mesh/mesh.h). In production this happens only on tasks that hold the
 *   tree's top-level nodes, i.e. on the first task of a shared-memory island in a single-island run (tree/tree.cc).
 *
 * \par Major modifications and contributions:
 *
 * - DD.MM.YYYY Description
 * - 17.05.2018 Prepared file for public release -- Rainer Weinberger
 */

#include "gadgetconfig.h"

#if defined(VORONOI) && defined(VORONOI_REPAIR_CONNECTIVITY)

#include <limits.h>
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
#include "../../logs/timer.h"
#include "../../mesh/mesh.h"
#include "../../mpi_utils/mpi_utils.h"
#include "../../system/system.h"

/*! \brief Record of step 1: a cell tells its old task where it is now (AREPO: struct aux_trans_data). */
struct dc_update_trans_record
{
  int old_index;
  int new_index;
};

/*! \brief Answer of step 2: where a neighbour is now (AREPO: struct aux_transscribe_data). */
struct dc_update_transscribe_answer
{
  int new_task;
  int new_index;
};

/*! \brief Exchanges blocks of records between all tasks in the hypercube pattern of the port.
 *
 *  New in GADGET-4. The block for the own task is copied.
 *
 *  \param[in] sendbuf Records to send, grouped by destination.
 *  \param[in] send_count Number of records per destination.
 *  \param[in] send_offset Offset of the first record per destination.
 *  \param[out] recvbuf Received records, grouped by source.
 *  \param[in] recv_count Number of records per source.
 *  \param[in] recv_offset Offset of the first record per source.
 *  \param[in] size Size of one record in bytes.
 *  \param[in] D Domain object, which holds the communicator.
 *
 *  \return void
 */
static void dc_update_exchange(const void *sendbuf, const int *send_count, const int *send_offset, void *recvbuf,
                               const int *recv_count, const int *recv_offset, size_t size, domain<simparticles> *D)
{
  const char *sbuf = (const char *)sendbuf;
  char *rbuf       = (char *)recvbuf;

  if(send_count[D->ThisTask] != recv_count[D->ThisTask])
    Terminate("send_count[ThisTask]=%d != recv_count[ThisTask]=%d", send_count[D->ThisTask], recv_count[D->ThisTask]);

  if(send_count[D->ThisTask] > 0)
    memcpy(rbuf + recv_offset[D->ThisTask] * size, sbuf + send_offset[D->ThisTask] * size, send_count[D->ThisTask] * size);

  for(int ngrp = 1; ngrp < (1 << D->PTask); ngrp++)
    {
      int recvTask = D->ThisTask ^ ngrp;

      if(recvTask < D->NTask)
        if(send_count[recvTask] > 0 || recv_count[recvTask] > 0)
          myMPI_Sendrecv((void *)(sbuf + send_offset[recvTask] * size), send_count[recvTask] * size, MPI_BYTE, recvTask, TAG_DENS_B,
                         rbuf + recv_offset[recvTask] * size, recv_count[recvTask] * size, MPI_BYTE, recvTask, TAG_DENS_B,
                         D->Communicator, MPI_STATUS_IGNORE);
    }
}

/*! \brief Exchanges the counts and sets the offsets of an exchange.
 *
 *  New in GADGET-4 (AREPO repeats this code in each step).
 *
 *  \return void
 */
static void dc_update_counts(int *send_count, int *send_offset, int *recv_count, int *recv_offset, int *nexport, int *nimport,
                             domain<simparticles> *D)
{
  myMPI_Alltoall(send_count, 1, MPI_INT, recv_count, 1, MPI_INT, D->Communicator);

  long long nexp = 0, nimp = 0;

  send_offset[0] = recv_offset[0] = 0;
  for(int j = 0; j < D->NTask; j++)
    {
      nexp += send_count[j];
      nimp += recv_count[j];

      if(j > 0)
        {
          send_offset[j] = send_offset[j - 1] + send_count[j - 1];
          recv_offset[j] = recv_offset[j - 1] + recv_count[j - 1];
        }
    }

  if(nexp > INT_MAX || nimp > INT_MAX)
    Terminate("too many entries to exchange: nexport=%lld nimport=%lld", nexp, nimp);

  *nexport = nexp;
  *nimport = nimp;
}

/*! \brief Prepares for voronoi dynamic update.
 *
 *  Allocates the translation table. GADGET-4: the repair is done if the list exists (on all tasks or on none); the task
 *  must not hold a non-movable memory block behind the list, which is the case once the neighbour tree has been freed, as
 *  before every domain decomposition.
 *
 *  \return void
 */
void voronoi::domain_prepare_voronoi_dynamic_update(void)
{
  if(DCMarked)
    Terminate("the list of connections is marked already");

  int have = (DC != NULL), have_min, have_max;

  MPI_Allreduce(&have, &have_min, 1, MPI_INT, MPI_MIN, D->Communicator);
  MPI_Allreduce(&have, &have_max, 1, MPI_INT, MPI_MAX, D->Communicator);

  if(have_min != have_max)
    Terminate("the list of connections exists on some tasks only");

  if(have_max == 0)
    return; /* nothing to repair; the next create_mesh() sets up the list */

  MPI_Allreduce(&Nvc, &Largest_Nvc, 1, MPI_INT, MPI_MAX, D->Communicator);

  if(Mem.myblock_has_fixed_successor(DC))
    Terminate("the neighbour tree must be freed before the domain decomposition: a non-movable memory block lies behind the list");

#if defined(DEBUG_VORONOI_CONNECTIVITY)
  voronoi_check_connectivity_structure("before the repair");
  voronoi_check_connectivity_hash(0);
#endif

  /* prepare storage for translation table */
  N_trans     = Tp->NumGas; /* length of translation table */
  trans_table = (trans_data *)Mem.mymalloc_movable(&trans_table, "trans_table", N_trans * sizeof(trans_data));

  DCMarked = 1;
}

/*! \brief Flag particles that need to be exported.
 *
 *  GADGET-4: called at the start of domain_rearrange_particle_sequence(), before cells are removed or exchanged. The new task
 *  of a cell is not needed here (AREPO walks the top-level tree to find it): it becomes known after the exchange.
 *
 *  \return void
 */
void voronoi::domain_voronoi_dynamic_flag_particles(void)
{
  TIMER_START(CPU_MESH_DYNAMIC);

  domain_prepare_voronoi_dynamic_update();

  if(DCMarked)
    for(int i = 0; i < N_trans; i++)
      domain_mark_in_trans_table(i);

  TIMER_STOP(CPU_MESH_DYNAMIC);
}

/*! \brief Fill translation table.
 *
 *  GADGET-4: copies the chain of the cell into the translation table and stores the cell's present index and task in
 *  SphP.first_connection and SphP.last_connection, which travel with the cell through rearrange, exchange and reordering.
 *  They have this temporary meaning until domain_exchange_and_update_DC() rewrites them; nothing reads them in between
 *  (create_mesh() refuses to run). DC is not changed. (AREPO: (i, task), which writes the new task into DC[].next.)
 *
 *  \param[in] i Index in P and SphP arrays.
 *
 *  \return void
 */
void voronoi::domain_mark_in_trans_table(int i)
{
  sph_particle_data *SphP = Tp->SphP;

  trans_table[i].first     = SphP[i].first_connection;
  trans_table[i].last      = SphP[i].last_connection;
  trans_table[i].new_task  = -1;
  trans_table[i].new_index = -1;

  SphP[i].first_connection = i;           /* old index */
  SphP[i].last_connection  = D->ThisTask; /* old task */
}

/*! \brief Execute voronoi_dynamic_update
 *
 *  Calls domain_exchange_and_update_DC() if the cells were marked, and frees the translation table.
 *
 *  \return void
 */
void voronoi::domain_voronoi_dynamic_update_execute(void)
{
  if(!DCMarked) /* (the same on all tasks) */
    return;

  TIMER_START(CPU_MESH_DYNAMIC);

  domain_exchange_and_update_DC();

  Mem.myfree_movable(trans_table);
  trans_table = NULL;
  N_trans     = 0;
  DCMarked    = 0;

#if defined(DEBUG_VORONOI_CONNECTIVITY)
  voronoi_check_connectivity_structure("after the repair");
  voronoi_check_connectivity_hash(1);
#endif

  TIMER_STOP(CPU_MESH_DYNAMIC);
}

/*! \brief Communicates and updates the list of connections after a domain decomposition.
 *
 *  Step 1 completes the translation table, step 2 transcribes the (task, index) of the neighbours, step 4 moves each entry
 *  to the new task of its cell (AREPO's step 3, the correction of the image flags, is not ported), and step 5 relinks the
 *  chains and rebuilds the free list.
 *
 *  \return void
 */
void voronoi::domain_exchange_and_update_DC(void)
{
  double t0 = Logs.second();

  int nexport, nimport;
  const int ntask = D->NTask, thistask = D->ThisTask;

  int *Send_count  = (int *)Mem.mymalloc_movable(&Send_count, "DCupdate_Send_count", sizeof(int) * ntask);
  int *Send_offset = (int *)Mem.mymalloc_movable(&Send_offset, "DCupdate_Send_offset", sizeof(int) * ntask);
  int *Recv_count  = (int *)Mem.mymalloc_movable(&Recv_count, "DCupdate_Recv_count", sizeof(int) * ntask);
  int *Recv_offset = (int *)Mem.mymalloc_movable(&Recv_offset, "DCupdate_Recv_offset", sizeof(int) * ntask);

  /* step 1: complete the translation table. Each present cell tells its old task its new index; cells that have gone
   * (stars, dissolved cells) are not reported, and their entry stays at -1. */
  for(int j = 0; j < ntask; j++)
    Send_count[j] = 0;

  for(int j = 0; j < Tp->NumGas; j++)
    {
      int old_task = Tp->SphP[j].last_connection;

      if(old_task < 0 || old_task >= ntask)
        Terminate("cell %d (ID=%lld) carries no valid old task (%d): it was not marked", j, (long long)Tp->P[j].ID.get(), old_task);

      Send_count[old_task]++;
    }

  dc_update_counts(Send_count, Send_offset, Recv_count, Recv_offset, &nexport, &nimport, D);

  dc_update_trans_record *send_trans = (dc_update_trans_record *)Mem.mymalloc_movable(
      &send_trans, "DCupdate_send_trans", nexport * sizeof(dc_update_trans_record));
  dc_update_trans_record *recv_trans = (dc_update_trans_record *)Mem.mymalloc_movable(
      &recv_trans, "DCupdate_recv_trans", nimport * sizeof(dc_update_trans_record));

  for(int j = 0; j < ntask; j++)
    Send_count[j] = 0;

  for(int j = 0; j < Tp->NumGas; j++)
    {
      int old_task = Tp->SphP[j].last_connection;
      int off      = Send_offset[old_task] + Send_count[old_task]++;

      send_trans[off].old_index = Tp->SphP[j].first_connection;
      send_trans[off].new_index = j;
    }

  dc_update_exchange(send_trans, Send_count, Send_offset, recv_trans, Recv_count, Recv_offset, sizeof(dc_update_trans_record), D);

  for(int task = 0; task < ntask; task++)
    for(int n = 0; n < Recv_count[task]; n++)
      {
        dc_update_trans_record *rec = &recv_trans[Recv_offset[task] + n];

        if(rec->old_index < 0 || rec->old_index >= N_trans)
          Terminate("old index %d out of range (N_trans=%d), reported by task %d", rec->old_index, N_trans, task);

        if(trans_table[rec->old_index].new_task != -1)
          Terminate("cell %d arrived twice (tasks %d and %d)", rec->old_index, trans_table[rec->old_index].new_task, task);

        trans_table[rec->old_index].new_task  = task;
        trans_table[rec->old_index].new_index = rec->new_index;
      }

  Mem.myfree_movable(recv_trans);
  Mem.myfree_movable(send_trans);

  /* step 2: transcribe the neighbour references. The stale dp_index of all entries is cleared first and then used to mark
   * the visited entries (dp_index and vf_index are rewritten for active cells by every mesh). */
  for(int q = 0; q < MaxNvc; q++)
    DC[q].dp_index = -1;

  long long count_walked = 0;

  for(int j = 0; j < ntask; j++)
    Send_count[j] = 0;

  /* pass 1: check all chains, count the entries with a neighbour on another task (owners that survive only) */
  for(int i = 0; i < N_trans; i++)
    {
      int q = trans_table[i].first, last = trans_table[i].last;

      if((q < 0) != (last < 0))
        Terminate("cell %d: first_connection=%d, last_connection=%d", i, q, last);

      int steps = 0;

      while(q >= 0)
        {
          if(q >= MaxNvc)
            Terminate("strange connectivity q=%d MaxNvc=%d", q, MaxNvc);

          if(DC[q].dp_index == -2)
            Terminate("entry %d is visited twice (a loop, or an entry in two chains), cell %d", q, i);

          DC[q].dp_index = -2;

          if(DC[q].task < 0 || DC[q].task >= ntask)
            Terminate("entry %d of cell %d has an invalid task %d", q, i, DC[q].task);

          count_walked++;

          if(trans_table[i].new_task >= 0 && DC[q].task != thistask)
            Send_count[DC[q].task]++;

          if(q == last)
            break;

          if(++steps > MaxNvc)
            Terminate("the chain of cell %d does not end", i);

          q = DC[q].next;

          if(q < 0)
            Terminate("the chain of cell %d ends before its last entry", i);
        }
    }

  dc_update_counts(Send_count, Send_offset, Recv_count, Recv_offset, &nexport, &nimport, D);

  int *send_index = (int *)Mem.mymalloc_movable(&send_index, "DCupdate_send_index", nexport * sizeof(int));
  int *send_slot  = (int *)Mem.mymalloc_movable(&send_slot, "DCupdate_send_slot", nexport * sizeof(int));
  int *recv_index = (int *)Mem.mymalloc_movable(&recv_index, "DCupdate_recv_index", nimport * sizeof(int));

  for(int j = 0; j < ntask; j++)
    Send_count[j] = 0;

  /* pass 2: translate local neighbours in place (AREPO sends them to the own task), pack requests for the others */
  for(int i = 0; i < N_trans; i++)
    {
      if(trans_table[i].new_task < 0) /* the owner has gone: its entries are dropped in step 4 */
        continue;

      int q = trans_table[i].first, last = trans_table[i].last;

      while(q >= 0)
        {
          if(DC[q].task == thistask)
            {
              int k = DC[q].index;

              if(k < 0 || k >= N_trans)
                Terminate("entry %d of cell %d: local neighbour index %d out of range (N_trans=%d)", q, i, k, N_trans);

              DC[q].task  = trans_table[k].new_task; /* -1 if the neighbour has gone */
              DC[q].index = trans_table[k].new_index;
            }
          else
            {
              int off = Send_offset[DC[q].task] + Send_count[DC[q].task]++;

              send_index[off] = DC[q].index;
              send_slot[off]  = q;
            }

          if(q == last)
            break;

          q = DC[q].next;
        }
    }

  dc_update_exchange(send_index, Send_count, Send_offset, recv_index, Recv_count, Recv_offset, sizeof(int), D);

  dc_update_transscribe_answer *send_answer = (dc_update_transscribe_answer *)Mem.mymalloc_movable(
      &send_answer, "DCupdate_send_answer", nimport * sizeof(dc_update_transscribe_answer));
  dc_update_transscribe_answer *recv_answer = (dc_update_transscribe_answer *)Mem.mymalloc_movable(
      &recv_answer, "DCupdate_recv_answer", nexport * sizeof(dc_update_transscribe_answer));

  for(int task = 0; task < ntask; task++)
    for(int n = 0; n < Recv_count[task]; n++)
      {
        int off = Recv_offset[task] + n;
        int k   = recv_index[off];

        if(k < 0 || k >= N_trans)
          Terminate("neighbour index %d out of range (N_trans=%d), asked for by task %d", k, N_trans, task);

        send_answer[off].new_task  = trans_table[k].new_task;
        send_answer[off].new_index = trans_table[k].new_index;
      }

  /* the answers go back in the order of the requests */
  dc_update_exchange(send_answer, Recv_count, Recv_offset, recv_answer, Send_count, Send_offset,
                     sizeof(dc_update_transscribe_answer), D);

  for(int n = 0; n < nexport; n++)
    {
      int q = send_slot[n];

      DC[q].task  = recv_answer[n].new_task;
      DC[q].index = recv_answer[n].new_index;
    }

  Mem.myfree_movable(recv_answer);
  Mem.myfree_movable(send_answer);
  Mem.myfree_movable(recv_index);
  Mem.myfree_movable(send_slot);
  Mem.myfree_movable(send_index);

  /* step 3 of AREPO (correction of the image flags for the wrapping of positions) is not needed in GADGET-4 */

  /* step 4: move the entries to the new task of their cell. Selected are the entries of cells that survive whose
   * neighbour survives, in the order of the old cells and of their chains. */
  for(int j = 0; j < ntask; j++)
    Send_count[j] = 0;

  for(int i = 0; i < N_trans; i++)
    {
      if(trans_table[i].new_task < 0)
        continue;

      int q = trans_table[i].first, last = trans_table[i].last;

      while(q >= 0)
        {
          if(DC[q].index >= 0)
            Send_count[trans_table[i].new_task]++;

          if(q == last)
            break;

          q = DC[q].next;
        }
    }

  dc_update_counts(Send_count, Send_offset, Recv_count, Recv_offset, &nexport, &nimport, D);

  /* the list must be able to hold the imported entries (AREPO: realloc before tmpDC is allocated, which keeps the peak lower) */
  int old_maxnvc = MaxNvc;

  while(nimport > MaxNvc)
    {
      Mesh.Indi.AllocFacNvc *= ALLOC_INCREASE_FACTOR;
      MaxNvc = Mesh.Indi.AllocFacNvc;
    }

  if(MaxNvc != old_maxnvc)
    voronoi_grow_connectivity(old_maxnvc, MaxNvc, 0);

  connection *tmpDC = (connection *)Mem.mymalloc_movable(&tmpDC, "tmpDC", nexport * sizeof(connection));

  for(int j = 0; j < ntask; j++)
    Send_count[j] = 0;

  for(int i = 0; i < N_trans; i++)
    {
      if(trans_table[i].new_task < 0)
        continue;

      int q = trans_table[i].first, last = trans_table[i].last;

      while(q >= 0)
        {
          if(DC[q].index >= 0)
            {
              int task = trans_table[i].new_task;
              int off  = Send_offset[task] + Send_count[task]++;

              tmpDC[off]          = DC[q];
              tmpDC[off].next     = -1;
              tmpDC[off].dp_index = -1;
              tmpDC[off].vf_index = trans_table[i].new_index; /* (the new index of the owner, in transit) */
            }

          if(q == last)
            break;

          q = DC[q].next;
        }
    }

  /* everything that is still needed is in tmpDC: the entries are received directly into DC (as in AREPO) */
  dc_update_exchange(tmpDC, Send_count, Send_offset, DC, Recv_count, Recv_offset, sizeof(connection), D);

  Mem.myfree_movable(tmpDC);

  long long count_kept = nexport;

  Nvc = nimport;

  /* step 5: relink the chains in the order of arrival, which keeps the order of each chain (AREPO: sort by owner ID), and
   * rebuild the free list */
  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;

  for(int j = 0; j < Tp->NumGas; j++)
    SphP[j].first_connection = SphP[j].last_connection = -1;

  for(int q = 0; q < Nvc; q++)
    {
      int j = DC[q].vf_index;

      if(j < 0 || j >= Tp->NumGas)
        Terminate("entry %d: owner index %d out of range (NumGas=%d)", q, j, Tp->NumGas);

      if(DC[q].ID != P[j].ID.get())
        Terminate("strange: entry %d belongs to ID=%lld, but cell %d has ID=%lld", q, (long long)DC[q].ID, j,
                  (long long)P[j].ID.get());

      if(SphP[j].first_connection < 0)
        SphP[j].first_connection = q;
      else
        DC[SphP[j].last_connection].next = q;

      SphP[j].last_connection = q;
      DC[q].next              = -1;
      DC[q].vf_index          = -1;
    }

  if(Nvc < MaxNvc)
    {
      for(int q = Nvc; q < MaxNvc - 1; q++)
        {
          DC[q].next = q + 1;
          DC[q].task = -1; /* mark that this is unused */
        }
      DC[MaxNvc - 1].next = -1;
      DC[MaxNvc - 1].task = -1;

      FirstUnusedConnection = Nvc;
    }
  else
    FirstUnusedConnection = -1; /* (AREPO also sets task = -1 of the last valid entry here) */

  Mem.myfree_movable(Recv_offset);
  Mem.myfree_movable(Recv_count);
  Mem.myfree_movable(Send_offset);
  Mem.myfree_movable(Send_count);

  /* report */
  long long loc[4] = {count_kept, count_walked - count_kept, CountDCMoves, CountDCMoves > 0}, glob[4];

  MPI_Allreduce(loc, glob, 4, MPI_LONG_LONG, MPI_SUM, D->Communicator);

  CountDCDropped = glob[1];
  CountDCMoves   = 0;

  double t1 = Logs.second();

  D->mpi_printf(
      "VORONOI: connectivity repaired: %lld connections kept, %lld dropped (vanished cells), %lld tasks had moved the list behind "
      "the neighbour tree (%lld moves), took %g sec\n",
      glob[0], glob[1], glob[3], glob[2], Logs.timediff(t0, t1));
}

/*! \brief Enlarges the list of connections.
 *
 *  New in GADGET-4 (M13). If no non-movable memory block lies behind the list, it is reallocated. Otherwise, which happens
 *  between a domain decomposition and the next one on a task that holds non-movable blocks of the neighbour tree, the list
 *  is copied into a new block at the top of the memory stack, and the old block is kept under DCAbandoned until
 *  voronoi::treefree() frees it. The caller extends the free list in both cases, so that the content of the list is the same.
 *  The new block is allocated inside create_mesh(): a caller of create_mesh() must not free a block allocated before it with
 *  the LIFO rule (Mem.myfree()) afterwards.
 *
 *  \param[in] old_maxnvc Number of entries of the list before.
 *  \param[in] new_maxnvc Number of entries of the list after (at least old_maxnvc).
 *  \param[in] may_move 0 if the list must not be moved (in the repair, during the domain decomposition).
 *
 *  \return void
 */
void voronoi::voronoi_grow_connectivity(int old_maxnvc, int new_maxnvc, int may_move)
{
  if(new_maxnvc < old_maxnvc)
    Terminate("new_maxnvc=%d < old_maxnvc=%d", new_maxnvc, old_maxnvc);

  if(Mem.myblock_has_fixed_successor(DC))
    {
      if(!may_move)
        Terminate("the list of connections must grow, but a non-movable memory block lies behind it");

      if(DCAbandoned)
        Terminate("the list of connections must be moved again before its old block could be freed");

      Mem.mychange_basepointer_movable(DC, &DCAbandoned, "DCAbandoned");
      DCAbandoned = DC;

      DC = (connection *)Mem.mymalloc_movable(&DC, "DC", new_maxnvc * sizeof(connection));
      memcpy(DC, DCAbandoned, old_maxnvc * sizeof(connection));

      CountDCMoves++;
    }
  else
    DC = (connection *)Mem.myrealloc_movable(DC, new_maxnvc * sizeof(connection));
}

/*! \brief Frees the old block of the list of connections after a move.
 *
 *  New in GADGET-4 (M13), called by voronoi::treefree(). The block is freed only if no non-movable block lies behind it;
 *  otherwise this is tried again at the next call. Mem sets DCAbandoned to NULL.
 *
 *  \return void
 */
void voronoi::voronoi_free_abandoned_connectivity(void)
{
  if(DCAbandoned && !Mem.myblock_has_fixed_successor(DCAbandoned))
    Mem.myfree_movable(DCAbandoned);
}

#endif /* #if defined(VORONOI) && defined(VORONOI_REPAIR_CONNECTIVITY) */
