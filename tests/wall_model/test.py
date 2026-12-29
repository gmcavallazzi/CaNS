#!/usr/bin/env python
def test_wall_model():
    #
    # steady, laminar flow driven by a uniform force f over a modeled wall, with a
    # free-slip plane at a height h: the total shear stress is f*(h-z), so
    #
    #  - the modeled wall stress equals f*h, which sets the velocity of the first
    #    node, at a height d = dz/2, through the wall law:
    #      rough wall : u_1/u_tau = log(d/z0)/kappa
    #      smooth wall: u_1/u_tau = log(d*u_tau/nu)/kappa + B
    #  - the velocity above it is a parabola, which the scheme reproduces exactly
    #
    import numpy as np
    n, h, f, nu, kappa, b, z0 = 16, 1., 1., 0.01, 0.41, 5.2, 1.e-3
    dz = h/n
    z = (np.arange(n)+.5)*dz
    d = z[0]
    utau = np.sqrt(f*h)
    u_1 = {"smooth": utau*(np.log(d*utau/nu)/kappa + b),
           "rough":  utau*np.log(d/z0)/kappa}
    for case in ("smooth", "rough"):
        data = np.fromfile("data_" + case + "/fld_u.bin", dtype=np.float64)
        u = data[:-2].reshape((4, 4, n), order="F")
        exact = u_1[case] + f/nu*(h*(z-d) - (z**2-d**2)/2.)
        np.testing.assert_allclose(u, np.broadcast_to(exact, u.shape), rtol=1.e-9, atol=0)
        for name in ("v", "w"):
            data = np.fromfile("data_" + case + "/fld_" + name + ".bin", dtype=np.float64)
            assert np.all(np.abs(data[:-2]) < 1.e-12)
        #
        # modeled force on the wall, per unit area (columns 5-7 of wall_model.out)
        #
        wm = np.loadtxt("data_" + case + "/wall_model.out")
        np.testing.assert_allclose(wm[-1, 4], f*h, rtol=1.e-9)
        assert np.all(np.abs(wm[-1, [1, 2, 3, 5, 6]]) < 1.e-12)
if __name__ == "__main__":
    test_wall_model()
    print("Passed!")
