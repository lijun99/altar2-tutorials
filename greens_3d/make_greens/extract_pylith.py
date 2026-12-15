"""Vertex-level Green's functions from a PyLith GreensFns run: the station displacements of each slip
impulse, per m of slip, in east, north, up, ordered as fault.py's impulse vertices.

usage: python extract_pylith.py MESH_DUMP PREFIX STATIONS MODEL OUT_H5

PREFIX is the run's output prefix (e.g. output/gf3d_H), STATIONS PyLith's stations.txt.
"""

import sys

import h5py
import numpy

from fault import Fault, Stations, match, save

dump, prefix, stations, model, out = sys.argv[1:]
fault = Fault(dump, f"{prefix}-fault_slabtop_info.h5")
st = Stations(stations)
with h5py.File(f"{prefix}-gnss_stations.h5", "r") as h:
    sxy = h["geometry/vertices"][:, :2]
    disp = h["vertex_fields/displacement"][:]  # impulses, stations, (x, y, z)
with h5py.File(f"{prefix}-fault_slabtop.h5", "r") as h:
    fxyz = h["geometry/vertices"][:]
    slip = h["vertex_fields/slip"][:]  # impulses, vertices, (opening, left lateral, reverse)
nimp = slip.shape[0]
vert, comp = numpy.divmod(numpy.abs(slip).reshape(nimp, -1).argmax(axis=1), 3)
amp = slip[numpy.arange(nimp), vert, comp]
# the impulse vertex of each impulse, in fault.py's order
where = {k: i for i, k in enumerate(match(fault.vertices, fxyz))}
col = numpy.array([where[k] for k in vert])
if sorted(zip(col, comp)) != [(i, c) for i in range(len(fault.imp)) for c in (1, 2)]:
    raise ValueError("the impulses are not one per vertex and component")
# by position: PyLith names colocated stations (e.g. cpxf, cpxx) alike
order = match(numpy.c_[st.xy, numpy.zeros(len(st.xy))], numpy.c_[sxy, numpy.zeros(len(sxy))])
G = numpy.empty((len(st.names), 3, len(fault.imp), 2))
G[:, :, col, comp - 1] = (disp[:, order] / amp[:, None, None]).transpose(1, 2, 0)
G = st.to_enu(G)
print(f"pylith {model}: {nimp} impulses, {len(st.names)} stations, |amp| {abs(amp).min():.3g} to "
      f"{abs(amp).max():.3g}")
save(out, G, st, fault, code="pylith", model=model)
