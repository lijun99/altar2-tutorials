"""A PyLith mesh of a box around the Slab2 interface, with a flat top at sea level and the fault buried
inside: option 1 fits a B-spline surface to Slab2 depth contours, which Gmsh meshes; option 2 keeps
the CRESCENT CFM triangles as they are, so PyLith's fault vertices are the SSE mesh's.

usage: python mesh_slab2.py {contours,discrete} GEOMETRY_NPZ OUT_MSH [--fault-km=20] [--far-km=100]
                            [--bias=1.08] [--box=-650:350:-850:800:400] [--loft=ruled|smooth] [--algo2d=6]
                            [--algo3d=10|1]

GEOMETRY_NPZ is from geometry_slab2.py. Writes OUT_MSH and its dump, OUT_MSH without .msh + .npz: the
node coordinates and the fault ("slabtop") and top-surface triangles, for prep_slab2.py and fault.py.
Groups: material 1; boundary_{south,east,north,west,bottom,top} 10-15; fault 30; fault_edges 31.
"""

import sys

import gmsh
import numpy

KM = 1e3
TOL = 1.0  # m


def box_faces(box):
    """The box's faces by their centers: name -> list of surface tags."""
    x0, x1, y0, y1, z0 = box
    faces = {k: [] for k in ("south", "east", "north", "west", "bottom", "top")}
    for _, s in gmsh.model.get_entities(2):
        cx, cy, cz = gmsh.model.occ.get_center_of_mass(2, s)
        for name, hit in (("west", abs(cx - x0) < TOL), ("east", abs(cx - x1) < TOL),
                          ("south", abs(cy - y0) < TOL), ("north", abs(cy - y1) < TOL),
                          ("bottom", abs(cz - z0) < TOL), ("top", abs(cz) < TOL)):
            if hit and len(gmsh.model.get_adjacencies(2, s)[0]) == 1:
                faces[name].append(s)
    return faces


def contour_fault(geo, loft=None):
    """Option 1: a B-spline surface on the depth contours, the contour points its control grid (latitude
    along u, depth along v), cut into the box by fragment; with loft, the old lofts through the
    contours instead ("ruled" or "smooth"), which fold where the contours' parameters skew."""
    c = geo["contours"]
    if loft:
        wires = []
        for line in c:
            pts = [gmsh.model.occ.add_point(*p) for p in line]
            wires.append(gmsh.model.occ.add_wire([gmsh.model.occ.add_spline(pts)]))
        return gmsh.model.occ.add_thru_sections(wires, makeSolid=False, makeRuled=loft == "ruled")
    pts = [gmsh.model.occ.add_point(*p) for line in c for p in line]
    s = gmsh.model.occ.add_bspline_surface(pts, c.shape[1], degreeU=3, degreeV=min(3, c.shape[0] - 1))
    return [(2, s)]


def boundary_loop(faces):
    """The CFM mesh's boundary vertices, in order around the loop."""
    e = numpy.sort(numpy.vstack([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]]), axis=1)
    u, count = numpy.unique(e, axis=0, return_counts=True)
    edges = u[count == 1]
    nxt = {}
    for a, b in edges:
        nxt.setdefault(a, []).append(b)
        nxt.setdefault(b, []).append(a)
    loop, prev = [edges[0, 0]], None
    while True:
        cur = loop[-1]
        step = [n for n in nxt[cur] if n != prev][0]
        if step == loop[0]:
            break
        prev = cur
        loop.append(step)
    if len(loop) != len(edges):
        raise ValueError("the CFM mesh's boundary is not one loop")
    return numpy.array(loop)


def discrete_fault(geo, volume):
    """Option 2: the CFM triangles as a discrete surface, its boundary a discrete curve, embedded."""
    nodes, faces = geo["nodes"], geo["faces"]
    p0, p1, p2 = (nodes[faces[:, i]] for i in range(3))
    up = numpy.cross(p1 - p0, p2 - p0)[:, 2] > 0
    faces = numpy.where(up[:, None], faces[:, [0, 2, 1]], faces)  # wound down, as Gmsh's contour surface
    loop = boundary_loop(faces)
    tag0 = 10**7  # node tags clear of Gmsh's own
    p = gmsh.model.add_discrete_entity(0)
    c = gmsh.model.add_discrete_entity(1, -1, [p, p])
    s = gmsh.model.add_discrete_entity(2, -1, [c])
    gmsh.model.mesh.add_nodes(0, p, [tag0 + loop[0]], nodes[loop[0]])
    gmsh.model.mesh.add_nodes(1, c, list(tag0 + loop[1:]), nodes[loop[1:]].ravel())
    inner = numpy.setdiff1d(numpy.arange(len(nodes)), loop)
    gmsh.model.mesh.add_nodes(2, s, list(tag0 + inner), nodes[inner].ravel())
    ring = numpy.r_[loop, loop[0]]
    gmsh.model.mesh.add_elements_by_type(c, 1, [], list((tag0 + numpy.c_[ring[:-1], ring[1:]]).ravel()))
    gmsh.model.mesh.add_elements_by_type(s, 2, [], list((tag0 + faces).ravel()))
    gmsh.model.mesh.embed(2, [s], 3, volume)
    return [s]


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = {k: v or "1" for k, _, v in (a[2:].partition("=") for a in sys.argv[1:] if a.startswith("--"))}
    kind, geometry, out = args
    fault_km, far_km = float(opts.get("fault-km", 20)), float(opts.get("far-km", 100))
    bias = float(opts.get("bias", 1.08))
    x0, x1, y0, y1, depth = (float(t) * KM for t in opts.get("box", "-650:350:-850:800:400").split(":"))
    box = (x0, x1, y0, y1, -depth)
    geo = numpy.load(geometry)

    gmsh.initialize()
    gmsh.option.set_number("General.Terminal", 1)
    gmsh.model.add(f"slab2_{kind}")
    vol = gmsh.model.occ.add_box(x0, y0, -depth, x1 - x0, y1 - y0, depth)
    if kind == "contours":
        surf = contour_fault(geo, loft=opts.get("loft"))
        gmsh.model.occ.fragment([(3, vol)], surf)
        gmsh.model.occ.synchronize()
        faces = box_faces(box)
        on_box = set(sum(faces.values(), []))
        fault = [s for _, s in gmsh.model.get_entities(2) if s not in on_box]
        volumes = [v for _, v in gmsh.model.get_entities(3)]
    elif kind == "discrete":
        gmsh.model.occ.synchronize()
        faces = box_faces(box)
        volumes = [vol]
        fault = discrete_fault(geo, vol)
    else:
        raise ValueError(f"unknown fault kind '{kind}'")
    edges = sorted({abs(t) for _, t in gmsh.model.get_boundary([(2, s) for s in fault], oriented=False)})

    # groups, as PyLith's examples
    gmsh.model.add_physical_group(3, volumes, 1)
    gmsh.model.set_physical_name(3, 1, "material-id:1")
    for tag, name in enumerate(("south", "east", "north", "west", "bottom", "top"), start=10):
        gmsh.model.add_physical_group(2, faces[name], tag)
        gmsh.model.set_physical_name(2, tag, f"boundary_{name}")
    gmsh.model.add_physical_group(2, fault, 30)
    gmsh.model.set_physical_name(2, 30, "fault")
    gmsh.model.add_physical_group(1, edges, 31)
    gmsh.model.set_physical_name(1, 31, "fault_edges")
    print(f"{kind}: volumes {volumes}, fault surfaces {fault}, edge curves {edges}, "
          + ", ".join(f"{k} {v}" for k, v in faces.items()))

    # cells: fault_km at the fault, growing by bias per cell away from it, at most far_km
    gmsh.option.set_number("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.set_number("Mesh.MeshSizeFromCurvature", 0)
    gmsh.option.set_number("Mesh.MeshSizeExtendFromBoundary", 0)
    dist = gmsh.model.mesh.field.add("Distance")
    gmsh.model.mesh.field.set_numbers(dist, "SurfacesList", fault)
    gmsh.model.mesh.field.set_number(dist, "Sampling", 50)
    dx = fault_km * KM
    grow = gmsh.model.mesh.field.add("MathEval")
    gmsh.model.mesh.field.set_string(
        grow, "F", f"{dx}*{bias}^(Log(1.0+F{dist}/{dx}*({bias}-1.0))/Log({bias}))")
    cap = gmsh.model.mesh.field.add("MathEval")
    gmsh.model.mesh.field.set_string(cap, "F", f"{far_km * KM}")
    size = gmsh.model.mesh.field.add("Min")
    gmsh.model.mesh.field.set_numbers(size, "FieldsList", [grow, cap])
    gmsh.model.mesh.field.set_as_background_mesh(size)
    gmsh.option.set_number("Mesh.Algorithm", int(opts.get("algo2d", 6)))
    gmsh.option.set_number("Mesh.Algorithm3D", int(opts.get("algo3d", 10 if kind == "contours" else 1)))
    gmsh.model.mesh.generate(3)

    # the dump: all nodes, the fault and the top triangles, by node index
    tags, xyz, _ = gmsh.model.mesh.get_nodes()
    xyz = xyz.reshape(-1, 3)
    index = {int(t): i for i, t in enumerate(tags)}
    ntet = sum(len(t) for t in gmsh.model.mesh.get_elements(3)[1])

    def triangles(entities):
        tri = []
        for e in entities:
            for t, n in zip(*gmsh.model.mesh.get_elements(2, e)[::2]):
                if t == 2:
                    tri.append(numpy.array([index[int(k)] for k in n]).reshape(-1, 3))
        return numpy.vstack(tri)

    data = {"xyz": xyz, "ntet": ntet, "slabtop": triangles(fault), "top": triangles(faces["top"]),
            "crs": str(geo["crs"])}
    if kind == "discrete":
        # the CFM nodes must come through unmoved
        f = numpy.unique(data["slabtop"])
        err = numpy.abs(numpy.sort(xyz[f], axis=0) - numpy.sort(geo["nodes"], axis=0)).max()
        print(f"discrete: {len(f)} fault nodes, CFM {len(geo['nodes'])}, largest shift {err:.3g} m")
    gmsh.option.set_number("Mesh.Binary", 1)
    gmsh.write(out)
    numpy.savez(out[:-4] + ".npz", **data)
    print(f"{out}: nodes {len(xyz)}, tets {ntet}, fault triangles {len(data['slabtop'])}, "
          f"top triangles {len(data['top'])}")
    gmsh.finalize()


if __name__ == "__main__":
    main()
