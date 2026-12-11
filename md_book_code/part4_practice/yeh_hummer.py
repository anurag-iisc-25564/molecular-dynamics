"""
Chapter 23 - Test 3: finite-size correction for diffusion (Yeh & Hummer 2004).

In a periodic box a molecule drags its own images along, so diffusion is
slower than in an infinite liquid:
    D_infinite = D_PBC + xi * kB * T / (6 * pi * eta * L),   xi = 2.837297
Numbers below are for SPC/E water at 298 K (shear viscosity about 0.71 mPa s).
"""
import numpy as np

kB, T, eta, xi = 1.380649e-23, 298.0, 0.71e-3, 2.837297
n_per_nm3 = 33.4                       # water molecules per nm^3 at 1 g/cm^3
print(f"{'box L (nm)':>10s} {'molecules':>10s} {'correction (1e-9 m^2/s)':>25s}")
for L in (1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 10.0):
    corr = xi * kB * T / (6 * np.pi * eta * L * 1e-9)
    print(f"{L:10.1f} {n_per_nm3 * L ** 3:10.0f} {corr * 1e9:25.3f}")
print("\nExample: D_PBC = 2.20e-9 m^2/s measured in a 2.5 nm box")
corr = xi * kB * T / (6 * np.pi * eta * 2.5e-9)
print(f"         -> D_infinite = {2.20e-9 + corr:.2e} m^2/s")
