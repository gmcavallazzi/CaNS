#!/usr/bin/env python
def test_scalar_sources():
    #
    # two scalars in a fluid at rest between two walls:
    #  1. held at 1 on the lower wall by a source of type `wall` that covers it,
    #     and at 0 on the upper wall; it diffuses to the linear profile 1 - z
    #  2. relaxed towards 2 with a time scale of 0.5 by a source of type `relax`
    #     that fills the domain, with no flux at the walls; it stays uniform
    #     and equal to 2*(1 - exp(-t/0.5))
    #
    import numpy as np
    n = [8, 8, 16]
    zc = (np.arange(n[2])+0.5)/n[2]
    data = np.fromfile("data/fld_s_001.bin")
    s = data[:-2].reshape(n, order="F")
    np.testing.assert_allclose(s, np.broadcast_to(1.-zc, n), rtol=0, atol=1.e-7)
    data = np.fromfile("data/fld_s_002.bin")
    s, time = data[:-2], data[-2]
    np.testing.assert_allclose(s, 2.*(1.-np.exp(-time/0.5)), rtol=1.e-12, atol=0)
if __name__ == "__main__":
    test_scalar_sources()
    print("Pass!")
