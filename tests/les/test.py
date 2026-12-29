#!/usr/bin/env python
def test_les():
    #
    # two-dimensional Taylor-Green vortex with half of the viscosity prescribed as
    # a uniform eddy viscosity: the SGS term must then act as the molecular one,
    # and the solution decay as that with the total viscosity (nu = 0.1, T = 1)
    #
    import numpy as np
    n, time = 32, 1.
    xc = (np.arange(n)+.5)*2*np.pi/n
    xf = (np.arange(n)+1.)*2*np.pi/n
    exact = {"u":  np.cos(xf[:, None])*np.sin(xc[None, :])*np.exp(-.2*time),
             "v": -np.sin(xc[:, None])*np.cos(xf[None, :])*np.exp(-.2*time)}
    for name in ("u", "v"):
        data = np.fromfile("data/fld_" + name + ".bin", dtype=np.float64)
        assert abs(data[-2]-time) < 1.e-12
        field = data[:-2].reshape((n, n, 1), order="F")[:, :, 0]
        # the spatial error of this grid is 5.2e-4, with or without the SGS term
        np.testing.assert_allclose(field, exact[name], rtol=0, atol=6.e-4)
if __name__ == "__main__":
    test_les()
    print("Passed!")
