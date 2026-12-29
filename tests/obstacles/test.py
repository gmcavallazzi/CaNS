#!/usr/bin/env python
def test_obstacles():
    #
    # low-Reynolds-number flow over a cube of side h = 0.5 on the lower wall of a
    # periodic unit box with a free-slip lid, driven by a unit pressure gradient;
    # a scalar is released at a constant rate next to the cube, with no flux at the walls
    #
    import numpy as np
    n, visc, h, bforce = 16, 1./20., 0.5, 1.
    obst = np.loadtxt("data/obstacles.out")[-1,:]
    forc = np.loadtxt("data/forcing.out")[-1,:]
    prof = np.loadtxt("data/umean_z_fld_0003000.out")
    leak, f_pres, f_visc, f_tot = obst[1], obst[2], obst[5], obst[8]
    #
    # the residual velocity at the solid nodes vanishes as the flow becomes steady
    #
    assert leak < 1.e-8
    #
    # the force on the fluid u nodes is balanced by the pressure and viscous forces on
    # the cube, and by the shear stress on the lower wall, up to the momentum flux
    # across the cube edges and the remaining unsteadiness
    #
    fluid_frac = 1. - h*(h+1./n)*h
    f_wall = visc*prof[0,1]/(0.5/n)
    np.testing.assert_allclose(f_pres+f_visc+f_wall, bforce*fluid_frac, rtol=2.e-3, atol=0)
    #
    # the total force, which includes that flux, closes the balance
    #
    np.testing.assert_allclose(f_tot+f_wall, bforce*fluid_frac, rtol=1.e-4, atol=0)
    #
    # the scalar is conserved in the fluid, and none of it enters the cube
    #
    data = np.fromfile("data/fld_s_001.bin")
    scal, time = data[:-2], data[-2]
    np.testing.assert_allclose(scal.sum()/n**3, 2.*time, rtol=1.e-12, atol=0)
    assert np.count_nonzero(np.abs(scal) < 1.e-10) == round(h**3*n**3)
    #
    # bulk velocity against a reference value
    #
    np.testing.assert_allclose(forc[7], 1.4442943066790475, rtol=1.e-5, atol=0)
if __name__ == "__main__":
    test_obstacles()
    print("Passed!")
