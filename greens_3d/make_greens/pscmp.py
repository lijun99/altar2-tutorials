"""Vertex-level Green's functions of a 1-D layered half space from PSGRN/PSCMP (pyrocko's fomosto
store), with the slip basis of tde.py: P1 hat functions on the slab-top triangles, a point moment
tensor at the centroid of each of the k*k sub-triangles, M = A [lambda (b.n) I + mu (b n' + n b')],
with lambda and mu at its depth; stations on z = 0, flat geometry in mesh x, y.

usage: python pscmp.py MESH_DUMP FAULT_INFO_H5 STATIONS MODEL OUT_H5 [--stores=DIR] [--nsub=4]
           [--delta=1] [--nworkers=16] [--limit=N]

MODEL: H (homogeneous, as tde.py) or L (crust over mantle, as PyLith's L). Needs pyrocko and the
fomosto_psgrn2008a and fomosto_pscmp2008a programs on the PATH; builds the store in DIR/{MODEL}_d{delta}
unless it is there. --limit=N: only the first N triangles, for a quick check.
"""

import os
import sys
import time

import numpy
from pyrocko import cake, gf
from pyrocko.fomosto import psgrn_pscmp

from fault import Fault, Stations, save

km = 1e3
MOHO_KM = 30.0
CRUST = (3000.0, 4.0, 7.0)  # density (kg/m^3), vs, vp (km/s), as prep_pylith.py
MANTLE = (3300.0, 4.2, 7.5)
MODELS = {"H": (CRUST, CRUST), "L": (CRUST, MANTLE)}
DEPTH_MAX_KM = 65.0


def ndmodel(model):
    # cake's nd format: depth (km), vp, vs (km/s), rho (g/cm^3), qp, qs
    up, down = MODELS[model]
    line = lambda z, p: f"{z:6.1f} {p[2]:.4f} {p[1]:.4f} {p[0] / 1e3:.4f} 1000. 500."
    return "\n".join([line(0, up), line(MOHO_KM, up), "mantle", line(MOHO_KM, down), line(200, down)]) + "\n"


def lame(model, depth):
    """lambda, mu (Pa) at depths (m)."""
    up, down = MODELS[model]
    p = numpy.where((depth < MOHO_KM * km)[:, None], up, down)
    rho, vs, vp = p[:, 0], p[:, 1] * km, p[:, 2] * km
    mu = rho * vs**2
    return rho * vp**2 - 2 * mu, mu


def store(root, model, delta, distance_max, nworkers):
    sid = f"{model}_d{int(round(delta * 1000))}"
    path = os.path.join(root, sid)
    if os.path.exists(os.path.join(path, "built")):
        s = gf.Store(path)
        if s.config.distance_max < distance_max:
            raise ValueError(f"store {path} reaches {s.config.distance_max / km:g} km, need {distance_max / km:g}")
        return sid, path
    config = gf.meta.ConfigTypeA(
        id=sid,
        ncomponents=10,
        sample_rate=1.0 / 86400.0,
        receiver_depth=0.0,
        source_depth_min=0.0,
        source_depth_max=DEPTH_MAX_KM * km,
        source_depth_delta=delta * km,
        distance_min=0.0,
        distance_max=distance_max,
        distance_delta=delta * km,
        earthmodel_1d=cake.LayeredModel.from_scanlines(cake.read_nd_model_str(ndmodel(model))),
        modelling_code_id="psgrn_pscmp.2008a",
        tabulated_phases=[],
    )
    if not os.path.exists(path):
        gf.store.Store.create_editables(path, config=config, extra={"psgrn_pscmp": psgrn_pscmp.PsGrnPsCmpConfig()})
    t0 = time.perf_counter()
    psgrn_pscmp.build(path, nworkers=nworkers, continue_=os.path.exists(os.path.join(path, "psgrn_functions")))
    with open(os.path.join(path, "built"), "w") as f:
        f.write(f"{time.perf_counter() - t0:.1f} s\n")
    return sid, path


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    dump, info, stations, model, out = args
    nsub = int(opts.get("nsub", 4))
    delta = float(opts.get("delta", 1.0))
    nworkers = int(opts.get("nworkers", 16))
    root = os.path.abspath(opts.get("stores", "stores"))  # absolute: fomosto works in temporary directories
    fault = Fault(dump, info)
    st = Stations(stations)

    # the sub-triangles of the triangles with an impulse vertex
    live = numpy.isin(fault.tri, fault.imp).any(axis=1)
    tris = numpy.flatnonzero(live)[:int(opts.get("limit", len(live)))]
    sub, w = fault.subtriangles(nsub)
    sub = sub[tris]  # triangles, k*k, 3, 3
    cen = sub.mean(axis=2)
    nn = numpy.cross(sub[:, :, 1] - sub[:, :, 0], sub[:, :, 2] - sub[:, :, 0])
    area = numpy.linalg.norm(nn, axis=-1) / 2
    nn /= 2 * area[..., None]
    if cen[..., 2].min() < -DEPTH_MAX_KM * km:
        raise ValueError(f"sources down to {-cen[..., 2].min() / km:.1f} km, the store reaches {DEPTH_MAX_KM:g}")
    dist = numpy.hypot(*(st.xy[:, None, :] - cen.reshape(-1, 3)[None, :, :2]).transpose(2, 0, 1)).max()
    distance_max = (numpy.ceil(dist / km / 50) * 50 + 50) * km
    sid, path = store(root, model, delta, distance_max, nworkers)
    engine = gf.LocalEngine(store_dirs=[path])
    target = gf.StaticTarget(north_shifts=st.xy[:, 1], east_shifts=st.xy[:, 0], interpolation="multilinear",
                             quantity="displacement", store_id=sid)
    lam, mu = lame(model, -cen[..., 2].ravel())
    lam, mu = lam.reshape(area.shape), mu.reshape(area.shape)

    where = -numpy.ones(len(fault.xyz), dtype=int)
    where[fault.imp] = numpy.arange(len(fault.imp))
    dirs = fault.slip_vectors()
    G = numpy.zeros((len(st.xy), 3, len(fault.imp), 2))
    t0 = time.perf_counter()
    batch = 64
    for b0 in range(0, len(tris), batch):
        tb = slice(b0, b0 + batch)
        sources = []
        for t, s in numpy.ndindex(*area[tb].shape):
            n, a, l, m = nn[tb][t, s], area[tb][t, s], lam[tb][t, s], mu[tb][t, s]
            x, y, z = cen[tb][t, s]
            for j in range(3):  # unit slip along mesh x, y, z
                e = numpy.eye(3)[j]
                M = a * (l * n[j] * numpy.eye(3) + m * (numpy.outer(e, n) + numpy.outer(n, e)))
                # mesh x, y, z = east, north, up -> north, east, down
                sources.append(gf.MTSource(
                    north_shift=y, east_shift=x, depth=-z,
                    mnn=M[1, 1], mee=M[0, 0], mdd=M[2, 2], mne=M[0, 1], mnd=-M[1, 2], med=-M[0, 2]))
        resp = engine.process(sources, [target], nthreads=nworkers)
        R = numpy.empty((len(sources), len(st.xy), 3))
        for k, row in enumerate(resp.results_list):
            u = row[0].result
            R[k] = numpy.c_[u["displacement.e"], u["displacement.n"], -u["displacement.d"]]
        R = R.reshape(-1, nsub * nsub, 3, len(st.xy), 3)  # triangles, subs, slip x/y/z, stations, xyz
        for t, tri in enumerate(fault.tri[tris[tb]]):
            for corner, v in enumerate(tri):
                if where[v] < 0:
                    continue
                for c in range(2):
                    # sum over the sub-triangles of hat weight x slip components
                    G[:, :, where[v], c] += numpy.einsum("s,j,sjox->ox", w[:, corner], dirs[v, c], R[t])
        if b0 == 0 or (b0 // batch) % 10 == 0:
            print(f"  {b0 + len(R)} of {len(tris)} triangles, {time.perf_counter() - t0:.0f} s", flush=True)
    G = st.to_enu(G)
    print(f"pscmp {model}: {len(fault.imp)} vertices, {len(tris)} triangles, {area.size} point sources, "
          f"{len(st.xy)} stations, store {sid} to {distance_max / km:g} km, {time.perf_counter() - t0:.0f} s")
    save(out, G, st, fault, code="pscmp", model=model, nsub=nsub, delta=delta)


if __name__ == "__main__":
    main()
