"""The slab-top fault, the impulse vertices, the stations and the vertex-level G file, shared by the
Green's function scripts.

The vertex-level G file (h5):
  G         (stations, 3, vertices, 2): east, north, up displacement per m of slip; the slip of the
            hanging wall relative to the footwall, along PyLith's strike_dir (left lateral) and
            up_dip_dir (reverse) at each vertex, linear on each triangle (P1 hat functions)
  stations  station names
  lonlat    (stations, 2) station longitude, latitude
  vertices  (vertices, 3) impulse vertices in mesh coordinates (m), the canonical order
"""

import h5py
import numpy
import pyproj

MESH_CRS = "+proj=tmerc +datum=WGS84 +lon_0=-122.6765 +lat_0=45.5231 +k=0.9996"
DEPTH_KM = (0.0, 50.0)  # as prep_pylith.py


class Fault:
    """The slab-top triangles (normal up), the impulse vertices and PyLith's slip directions."""

    def __init__(self, dump, info_h5):
        d = numpy.load(dump)
        xyz = d["xyz"]
        tri = d["slabtop"]
        v = numpy.unique(tri)
        self.xyz = xyz[v]
        tri = numpy.searchsorted(v, tri)
        a, b, c = (self.xyz[tri[:, k]] for k in range(3))
        flip = numpy.cross(b - a, c - a)[:, 2] < 0
        self.tri = numpy.where(flip[:, None], tri[:, [0, 2, 1]], tri)
        # the impulse vertices: in the depth band, not on the boundary, as prep_pylith.py
        edges = numpy.sort(numpy.vstack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
        e, count = numpy.unique(edges, axis=0, return_counts=True)
        boundary = numpy.unique(e[count == 1])
        depth = -self.xyz[:, 2] / 1e3
        on = (depth >= DEPTH_KM[0]) & (depth <= DEPTH_KM[1])
        on[boundary] = False
        self.imp = numpy.flatnonzero(on)
        # PyLith's directions at the vertices, matched by position
        with h5py.File(info_h5, "r") as h:
            ixyz = h["geometry/vertices"][:]
            dirs = {k: h[f"vertex_fields/{k}"][0] for k in ("normal_dir", "strike_dir", "up_dip_dir")}
        k = match(self.xyz, ixyz)
        self.dirs = {key: val[k] for key, val in dirs.items()}
        if (self.dirs["normal_dir"][:, 2] <= 0).any():
            raise ValueError("expected the fault normal up everywhere: hanging wall on the positive side")

    @property
    def vertices(self):
        return self.xyz[self.imp]

    def subtriangles(self, k):
        """The k*k sub-triangles of each triangle (triangles, k*k, 3 corners, 3) and the hat-function
        weights of the triangle's 3 vertices at each sub-triangle's centroid (k*k, 3)."""
        bary = subdivide(k)
        sub = numpy.einsum("sab,tbx->tsax", bary, self.xyz[self.tri])
        return sub, bary.mean(axis=1)

    def slip_vectors(self):
        """The unit slip vectors (vertices, 2, 3) of the two components at every slab-top vertex."""
        return numpy.stack([self.dirs["strike_dir"], self.dirs["up_dip_dir"]], axis=1)


def match(a, b, tol=1.0):
    """The index into b of each point of a, within tol (m)."""
    k = numpy.empty(len(a), dtype=int)
    for i in range(0, len(a), 512):
        d2 = ((a[i:i + 512, None, :] - b[None, :, :]) ** 2).sum(-1)
        k[i:i + 512] = d2.argmin(1)
    err = numpy.linalg.norm(a - b[k], axis=1).max()
    if err > tol:
        raise ValueError(f"vertices do not match: {err:.3g} m")
    return k


def subdivide(k):
    """Barycentric corners of the k*k sub-triangles of a triangle, keeping the orientation."""
    out = []
    for i in range(k):
        for j in range(k - i):
            out.append(((i, j), (i + 1, j), (i, j + 1)))
            if j < k - i - 1:
                out.append(((i + 1, j), (i + 1, j + 1), (i, j + 1)))
    return numpy.array([[[1 - (p + q) / k, p / k, q / k] for p, q in t] for t in out])


class Stations:
    """The stations of PyLith's stations.txt (name, latitude, longitude, elevation), in mesh x, y, and
    the east and north unit vectors at each in mesh coordinates."""

    def __init__(self, path):
        self.names = numpy.loadtxt(path, usecols=0, dtype=str)
        lat, lon = numpy.loadtxt(path, usecols=(1, 2), unpack=True)
        self.lonlat = numpy.c_[lon, lat]
        fwd = pyproj.Transformer.from_crs("EPSG:4326", MESH_CRS, always_xy=True)
        x0, y0 = fwd.transform(lon, lat)
        self.xy = numpy.c_[x0, y0]
        d = 1e-4
        xe, ye = fwd.transform(lon + d, lat)
        xn, yn = fwd.transform(lon, lat + d)
        self.east = unit(numpy.c_[xe - x0, ye - y0])
        self.north = unit(numpy.c_[xn - x0, yn - y0])

    def to_enu(self, u):
        """Mesh x, y, z displacements (stations, 3, ...) to east, north, up."""
        e = self.east[(slice(None), slice(None)) + (None,) * (u.ndim - 2)]
        n = self.north[(slice(None), slice(None)) + (None,) * (u.ndim - 2)]
        return numpy.stack([(u[:, :2] * e).sum(1), (u[:, :2] * n).sum(1), u[:, 2]], axis=1)


def unit(v):
    return v / numpy.linalg.norm(v, axis=-1, keepdims=True)


def save(path, G, stations, fault, **attrs):
    with h5py.File(path, "w") as h:
        h["G"] = G
        h["stations"] = stations.names.astype("S")
        h["lonlat"] = stations.lonlat
        h["vertices"] = fault.vertices
        for k, v in attrs.items():
            h.attrs[k] = v


def load(path):
    with h5py.File(path, "r") as h:
        return {k: h[k][:] for k in h} | {"attrs": dict(h.attrs)}
