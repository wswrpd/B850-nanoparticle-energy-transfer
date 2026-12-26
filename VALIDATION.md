# Numerical checks for the manuscript geometry

## Reproduction

Two runs were completed with Windows MATLAB R2027a Prerelease. One used the verified local cache. The other started in a fresh project directory with only the MATLAB code and inputs, an empty external cache and no saved results. It downloaded MieDipole, verified all 28 upstream MATLAB files and completed the full pipeline. The latter run spent 63.7 seconds on the calculation and figure export after dependency setup. Runtime depends on the machine.

All stored MAT variables agreed between runs. The CSV files and JSON summary were identical. The two PNGs had identical decoded pixels. File metadata can vary. The pinned solver files were used unmodified. The local checkout option was also exercised in a three-dimensional rotation test.

## Internal dynamics comparison

The default command compares the two propagation methods automatically. The columns below are maximum absolute differences in dimensionless quantities. Each population check covers all 10,001 samples, including both endpoints. Density matrix checks cover all 37 × 37 entries at 2 and 20 ps.

| Condition | Maximum among donor, acceptor and ground populations | Matrix entries | Trace drift |
|---|---:|---:|---:|
| Vacuum x | 1.44e-12 | 5.73e-11 | 2.44e-15 |
| Vacuum y | 2.32e-13 | 1.29e-10 | 1.67e-15 |
| Particle x | 6.51e-13 | 2.00e-10 | 2.15e-15 |
| Particle y | 9.24e-13 | 9.81e-10 | 3.84e-15 |

Both methods use the same model and Green tensors. These checks address the propagation and the single-excitation reduction. They do not determine experimental accuracy.

## Three-dimensional rotation test

For a sphere at the origin, the Cartesian field must rotate with the source and target. The test used a source at (13,4,−7) nm, a receiver at (−8,11,2) nm and an input vector (0.7,0.5,−0.3). Rotating all three by the same matrix Q = Ry(0.631) Rz(−0.972) gave relative vector errors of 1.02e-16 in the vacuum contribution and 3.63e-15 in the scattering contribution. For the 36-site calculation, relative transpose-reciprocity residuals before symmetrization were 2.97e-16 and 1.21e-15, respectively.

## Convergence of the nanoparticle Mie series

We varied the highest retained Mie order $L$ for the aligned rings at a center separation of 25 nm, an Au core radius of 6.75 nm, a silica thickness of 1.125 nm and a vacuum wavelength of 849.166408 nm. All rows use the unmodified MieDipole routines. Each entry is a **maximum absolute difference** from a separate calculation at $L=160$ with the same model, time samples and field grid.

| Highest order $L$ | Bright couplings (µeV) | Acceptor population | Interference contrast |
|---:|---:|---:|---:|
| 30 | 1.39e-5 | 1.85e-7 | 3.92e-3 |
| 40 | 5.64e-7 | 3.50e-9 | 7.91e-4 |
| 50 | 3.55e-8 | 1.87e-10 | 1.18e-4 |
| 53 | 1.34e-8 | 6.80e-11 | 6.96e-5 |
| 54 | 9.51e-9 | 4.69e-11 | 5.88e-5 |

- **Bright couplings** compare all four signed entries of the total $2\times2$ bright-state coupling matrix, including the two cross-polarization channels.
- **Acceptor population** compares the wavefunction results with the particle present for both donor preparations at all 10,001 times from 0 to 20 ps. The vacuum curves have no Mie contribution.
- **Interference contrast** compares both polarizations at all 18,613 unmasked pixels per map. The dimensionless contrast ranges from -1 to 1. This test measures the contrast plotted in (b, e). Individual field components can have different errors.

The maps sample points much closer to the sphere than the pigment centers do. Higher spherical-wave orders resolve finer spatial variations near the surface, so the map sets the more demanding accuracy requirement. Of the orders tested, 40 is the first with coupling differences below 1e-6 µeV and population differences below 1e-8. Order 53 is the first tested with contrast differences below 1e-4. We used 54 for both calculations.

### How the higher orders were checked

For the separate convergence test, we rescaled the radial functions to avoid overflow in intermediate expressions of the coated-sphere solution. This allowed us to evaluate the same Mie series beyond order 54. The scaled implementation was used only for validation and is separate from the distributed `reproduce` workflow.

We also checked the stability of the order-160 comparison by raising the scaled calculation to 224. At the pigment closest to the sphere, the relative changes in the real and imaginary parts of the scattered self Green tensor were both below 3e-15. The largest relative change in the scattered electric field was below 7e-15 on a sample of about 200 grid points including the 50 closest to the sphere. These additional checks cover selected quantities and locations. The table above uses the full plotted grids and time series.

## Scope

The calculation uses order 54 for both the site tensors and the field maps. The unmodified MieDipole solver returned a nonfinite coefficient at order 55 for this geometry. Check numerical convergence again if you change the wavelength, particle dimensions, material or pigment positions.
