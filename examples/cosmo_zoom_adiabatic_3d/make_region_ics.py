""" cosmo_zoom_adiabatic_3d/make_region_ics.py
Writes zoom initial conditions (GADGET-2 format 1, as made by MUSIC) in which only the high-resolution particles (type 1) inside
a cube around their median position stay type 1; the other high-resolution particles become type 3 with the same mass. The
matter distribution is unchanged, but the region that defines the high-resolution PM grid of PLACEHIGHRESREGION=2 shrinks, so
that it spans less than 1/8 of the box, which GADGET-4 requires (src/domain/domain_box.cc). Used to test PLACEHIGHRESREGION
with cells against AREPO (section 30.5 of documentation/moving_mesh_design.md); the gas is then split from types 1, 2 and 3
(SPLIT_PARTICLE_TYPE=2+4+8).

Usage: make_region_ics.py <input ICs> <output ICs> [cube side in units of the box, default 0.1]
"""
import struct
import sys

import numpy as np

src, dst = sys.argv[1], sys.argv[2]
side = float(sys.argv[3]) if len(sys.argv) > 3 else 0.1

f = open(src, "rb")


def block():
    n = struct.unpack("i", f.read(4))[0]
    d = f.read(n)
    m = struct.unpack("i", f.read(4))[0]
    if n != m:
        sys.exit("inconsistent block size in " + src)
    return d


h = bytearray(block())
if len(h) != 256:
    sys.exit("expected a GADGET-2 header of 256 bytes")
pos, vel, ids = block(), block(), block()
if f.read(1):
    sys.exit("expected only positions, velocities and IDs (masses in the mass table)")
npart = np.frombuffer(bytes(h[0:24]), dtype=np.int32).copy()
mass = np.frombuffer(bytes(h[24:72]), dtype=np.float64).copy()
if npart[0] or npart[3:].any() or mass[1] == 0 or mass[2] == 0:
    sys.exit("expected types 1 and 2 only, with masses in the mass table")
ntot = npart.sum()
p = np.frombuffer(pos, dtype=np.float32 if len(pos) == 12 * ntot else np.float64).reshape(-1, 3)
v = np.frombuffer(vel, dtype=np.float32 if len(vel) == 12 * ntot else np.float64).reshape(-1, 3)
i = np.frombuffer(ids, dtype=np.uint32 if len(ids) == 4 * ntot else np.uint64)
box = struct.unpack("d", bytes(h[128:136]))[0]
n1, n2 = npart[1], npart[2]
q = p[:n1].astype(np.float64)
c = np.median(q, axis=0)
d = q - c
d -= box * np.round(d / box)
inside = np.all(np.abs(d) < 0.5 * side * box, axis=1)
sel1, sel3 = np.nonzero(inside)[0], np.nonzero(~inside)[0]
order = np.concatenate([sel1, n1 + np.arange(n2), sel3])  # type 1 (inside), type 2, type 3 (high resolution, outside)
new_np = np.array([0, len(sel1), n2, len(sel3), 0, 0], dtype=np.int32)
new_m = mass.copy()
new_m[3] = mass[1]
h[0:24] = new_np.tobytes()
h[24:72] = new_m.tobytes()
h[96:120] = new_np.astype(np.uint32).tobytes()  # npartTotal (one file)
h[168:192] = np.zeros(6, dtype=np.uint32).tobytes()  # high words of npartTotal
with open(dst, "wb") as o:
    for blk in (bytes(h), p[order].tobytes(), v[order].tobytes(), i[order].tobytes()):
        o.write(struct.pack("i", len(blk)))
        o.write(blk)
        o.write(struct.pack("i", len(blk)))
print("make_region_ics.py: %d of %d high-resolution particles stay type 1 (cube of %.3g box), %d become type 3; wrote %s" %
      (len(sel1), n1, side, len(sel3), dst))
