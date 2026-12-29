#!/usr/bin/env python
#
# plane-averaged profiles along z from the run-time statistics of CaNS
# (`is_stats = T` in the `&statistics` namelist; files `data/stats_*.bin`)
#
# the plane average is taken over the whole plane, with the velocity inside
# obstacles (if any) counting as zero. with <.> the plane average and
# mean(.) the time average, the momentum flux is split into
#
#   Reynolds   part: <mean(u_i*u_j)> - <mean(u_i)*mean(u_j)>
#   dispersive part: <mean(u_i)*mean(u_j)> - <mean(u_i)>*<mean(u_j)>
#
# the same is done for the vertical flux of each transported scalar, if any
#
# usage: python stats_profiles.py [data directory] [output file]
#
import os
import sys
import numpy as np

def read_stat(datadir, name, ng, dtype):
    a = np.fromfile(datadir + "stats_" + name + ".bin", dtype=dtype)
    if a.size != np.prod(ng) + 2:
        raise ValueError("unexpected size of stats_" + name + ".bin")
    return a[:-2].reshape(ng, order="F"), a[-2], int(a[-1])  # field, time, number of samples

def stats_profiles(datadir="data/", dtype="float64"):
    ng = np.loadtxt(datadir + "geometry.out", max_rows=1, dtype=int)
    zc = np.loadtxt(datadir + "grid.out")[1:-1, 2]  # without the ghost cells
    avg = lambda f: f.mean(axis=(0, 1))
    m = {}
    for name in ("u", "v", "w", "p", "uu", "vv", "ww", "uv", "uw", "vw"):
        m[name], time, nsamples = read_stat(datadir, name, ng, dtype)
    out = {"z": zc, "u": avg(m["u"]), "v": avg(m["v"]), "w": avg(m["w"]), "p": avg(m["p"])}
    for a, b in ("uu", "vv", "ww", "uv", "uw", "vw"):
        out[a + b + "_reynolds"] = avg(m[a + b]) - avg(m[a] * m[b])
        out[a + b + "_dispersive"] = avg(m[a] * m[b]) - avg(m[a]) * avg(m[b])
    iscal = 1
    while os.path.isfile(datadir + "stats_s_%03d.bin" % iscal):
        tag = "_%03d" % iscal
        s, _, _ = read_stat(datadir, "s" + tag, ng, dtype)
        ws, _, _ = read_stat(datadir, "ws" + tag, ng, dtype)
        out["s" + tag] = avg(s)
        out["ws" + tag + "_turbulent"] = avg(ws) - avg(m["w"] * s)
        out["ws" + tag + "_dispersive"] = avg(m["w"] * s) - avg(m["w"]) * avg(s)
        iscal += 1
    return out, time, nsamples

if __name__ == "__main__":
    datadir = sys.argv[1] if len(sys.argv) > 1 else "data/"
    fname = sys.argv[2] if len(sys.argv) > 2 else "stats_profiles.out"
    out, time, nsamples = stats_profiles(datadir)
    header = "time = %.8e, number of samples = %d\n" % (time, nsamples) + " ".join(out.keys())
    np.savetxt(fname, np.column_stack(list(out.values())), header=header)
    print("Profiles written to " + fname + " (" + str(nsamples) + " samples)")
