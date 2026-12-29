#!/usr/bin/env python
#
# generates the marker file of the immersed-boundary method of CaNS
# (`ibm_file` in the `&ibm` namelist): one `x y z` per line, on the surface of
# the bodies, about one marker per grid cell (spacing `ds` ~ grid spacing).
#
# bodies standing on the lower wall are open at the bottom. markers closer to
# the lower wall than `zmin` are dropped.
#
# the forcing is spread over a few grid cells, which makes a body appear larger
# than the surface that the markers lie on, by about 0.4 grid spacings. placing
# the markers that far inside of the surface (`retract`) compensates for it.
#
# example (two buildings, one of them rotated by 30 degrees, and a tower):
#
#   import make_markers as mm
#   ds = 4./128
#   x = [mm.box(center=(1., 1.), size=(1., 0.6), height=1., angle=30., ds=ds),
#        mm.box(center=(3., 2.5), size=(0.8, 0.8), height=1.5, angle=0., ds=ds),
#        mm.cylinder(center=(2., 0.8), radius=0.3, height=2., ds=ds)]
#   mm.save("markers.dat", x, zmin=0.25*ds)
#
import numpy as np

def _segment(p0, p1, ds):
    # points along a segment, spaced about ds, without the end point
    n = max(int(round(np.linalg.norm(np.subtract(p1, p0))/ds)), 1)
    t = (np.arange(n) + 0.5)/n
    return np.outer(1-t, p0) + np.outer(t, p1)

def _levels(z0, z1, ds):
    n = max(int(round((z1-z0)/ds)), 1)
    return z0 + (np.arange(n) + 0.5)*(z1-z0)/n

def _inside(poly, pts):
    # even-odd rule
    x, y = pts[:, 0], pts[:, 1]
    inside = np.zeros(len(pts), dtype=bool)
    n = len(poly)
    for i in range(n):
        x0, y0 = poly[i]
        x1, y1 = poly[(i+1) % n]
        cross = ((y0 > y) != (y1 > y)) & (x < (x1-x0)*(y-y0)/(y1-y0 + 1e-300) + x0)
        inside ^= cross
    return inside

def prism(footprint, height, ds, base=0., is_roof=True):
    """vertical prism with a polygonal footprint [(x, y), ...], from `base` to `base + height`"""
    poly = np.asarray(footprint, dtype=float)
    ring = np.concatenate([_segment(poly[i], poly[(i+1) % len(poly)], ds) for i in range(len(poly))])
    z = _levels(base, base + height, ds)
    walls = np.concatenate([np.c_[ring, np.full(len(ring), zz)] for zz in z])
    if not is_roof:
        return walls
    # roof: a lattice of spacing ds over the footprint, kept at least ds/2 away from the edges
    lo, hi = poly.min(axis=0), poly.max(axis=0)
    gx = lo[0] + (np.arange(int(np.ceil((hi[0]-lo[0])/ds))) + 0.5)*ds
    gy = lo[1] + (np.arange(int(np.ceil((hi[1]-lo[1])/ds))) + 0.5)*ds
    g = np.array(np.meshgrid(gx, gy, indexing="ij")).reshape(2, -1).T
    g = g[_inside(poly, g)]
    if len(g):
        d = np.min(np.linalg.norm(g[:, None, :] - ring[None, :, :], axis=2), axis=1)
        g = g[d > 0.5*ds]
    return np.concatenate([walls, np.c_[g, np.full(len(g), base + height)]])

def fill_prism(footprint, height, ds, base=0.):
    """markers inside of a vertical prism, on a lattice of spacing ds that stays ds away from its surface;
    they keep the fluid inside of the body at rest"""
    poly = np.asarray(footprint, dtype=float)
    ring = np.concatenate([_segment(poly[i], poly[(i+1) % len(poly)], 0.5*ds) for i in range(len(poly))])
    lo, hi = poly.min(axis=0), poly.max(axis=0)
    gx = lo[0] + (np.arange(int(np.ceil((hi[0]-lo[0])/ds))) + 0.5)*ds
    gy = lo[1] + (np.arange(int(np.ceil((hi[1]-lo[1])/ds))) + 0.5)*ds
    g = np.array(np.meshgrid(gx, gy, indexing="ij")).reshape(2, -1).T
    g = g[_inside(poly, g)]
    if len(g):
        d = np.min(np.linalg.norm(g[:, None, :] - ring[None, :, :], axis=2), axis=1)
        g = g[d > 0.9*ds]
    n = int(np.floor((height - ds)/ds))
    if n < 1 or not len(g):
        return np.zeros((0, 3))
    z = base + height - ds - np.arange(n)*ds
    return np.concatenate([np.c_[g, np.full(len(g), zz)] for zz in z])

def box(center, size, height, ds, angle=0., base=0., is_roof=True, retract=0., is_filled=False):
    """box with horizontal sizes `size`, rotated by `angle` degrees about the vertical axis;
    the markers are placed a distance `retract` inside of the surface.

    the markers form a regular lattice that includes the edges and the corners of the box,
    so that no two of them are closer than the spacing: markers closer than the grid
    spacing make the forcing ill-conditioned (Pinelli et al., 2010)"""
    sx, sy, h = size[0]-2*retract, size[1]-2*retract, height-retract
    nx, ny, nz = (max(int(round(v/ds)), 1) for v in (sx, sy, h))
    x = -0.5*sx + sx*np.arange(nx+1)/nx
    y = -0.5*sy + sy*np.arange(ny+1)/ny
    z = base + h*np.arange(1, nz+1)/nz  # from one spacing above the base up to the roof
    X, Y, Z = (a.ravel() for a in np.meshgrid(x, y, z, indexing="ij"))
    on_side = (np.isclose(np.abs(X), 0.5*sx)) | (np.isclose(np.abs(Y), 0.5*sy))
    on_roof = np.isclose(Z, base + h)
    keep = on_side | (on_roof & is_roof)
    if is_filled:
        keep[:] = True
    a = np.deg2rad(angle)
    xr = center[0] + np.cos(a)*X[keep] - np.sin(a)*Y[keep]
    yr = center[1] + np.sin(a)*X[keep] + np.cos(a)*Y[keep]
    return np.c_[xr, yr, Z[keep]]

def cylinder(center, radius, height, ds, base=0., is_roof=True, retract=0.):
    """vertical circular cylinder; the markers are placed a distance `retract` inside of the surface"""
    radius, height = radius-retract, height-retract
    n = max(int(round(2*np.pi*radius/ds)), 3)
    th = 2*np.pi*(np.arange(n) + 0.5)/n
    return prism(np.c_[center[0] + radius*np.cos(th), center[1] + radius*np.sin(th)], height, ds, base, is_roof)

def sphere(center, radius, ds, retract=0.):
    """sphere (Fibonacci lattice); the markers are placed a distance `retract` inside of the surface"""
    radius = radius-retract
    n = max(int(round(4*np.pi*radius**2/ds**2)), 4)
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2*i/n)
    th = np.pi*(1 + 5**0.5)*i
    return np.asarray(center) + radius*np.c_[np.cos(th)*np.sin(phi), np.sin(th)*np.sin(phi), np.cos(phi)]

def plane(lx, ly, z, ds):
    """horizontal plane spanning the domain"""
    nx, ny = max(int(round(lx/ds)), 1), max(int(round(ly/ds)), 1)
    g = np.array(np.meshgrid((np.arange(nx) + 0.5)*lx/nx, (np.arange(ny) + 0.5)*ly/ny, indexing="ij")).reshape(2, -1).T
    return np.c_[g, np.full(len(g), z)]

def save(fname, bodies, zmin=0., zmax=np.inf):
    x = np.concatenate(bodies) if isinstance(bodies, (list, tuple)) else np.asarray(bodies)
    x = x[(x[:, 2] > zmin) & (x[:, 2] < zmax)]
    np.savetxt(fname, x, fmt="%.12e")
    return x
