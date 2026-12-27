# Numerical checks for the manuscript geometry

## Running the full calculation

This project does not include a copy of MieDipole. We tested the full calculation with MATLAB R2027a Prerelease on Windows, starting from a new project folder that contained only the MATLAB code and the input files. The run downloaded MieDipole, checked that all 28 of its MATLAB files are the original ones and completed every step. After the download and the file check, it took approximately 60 seconds to calculate the results and export the figure. This time depends on the computer.

## Two ways of solving the dynamics

Every run solves the dynamics in two ways and compares the results. The table reports the largest absolute differences for the default order-54 run. All entries are dimensionless. The populations are compared at all 10,001 times, including the first and the last. The density matrix is compared at 2 and 20 ps, for all 37 × 37 elements. The last column shows the largest deviation of the total probability (donor + acceptor + ground state) from 1.

| Case | Donor, acceptor and ground-state populations | Density matrix elements | Total probability |
|---|---:|---:|---:|
| No nanoparticle, $x$ | 1.44e-12 | 5.73e-11 | 2.44e-15 |
| No nanoparticle, $y$ | 2.32e-13 | 1.29e-10 | 1.67e-15 |
| Au@SiO₂, $x$ | 6.51e-13 | 2.00e-10 | 2.15e-15 |
| Au@SiO₂, $y$ | 9.24e-13 | 9.81e-10 | 3.84e-15 |

Both ways use the same model and the same Green tensors. The comparison therefore tests only the numerical solution of the equations, not how well the model agrees with experiments.

## Rotation and reciprocity tests

**Rotation.** The sphere looks the same from every direction. If we rotate the source, the observation point and the dipole together about its center, the calculated field must rotate in the same way. We tested this with the sphere at the origin, a source at (13,4,−7) nm, an observation point at (−8,11,2) nm and a dipole along (0.7,0.5,−0.3). We rotated all three by the same matrix Q = Ry(0.631) Rz(−0.972). The relative error was 1.02e-16 for the direct field and 3.63e-15 for the scattered field.

**Reciprocity.** Swapping the source and the observation point should turn the $3\times3$ Green tensor into its transpose. We checked this for all 36 pigments. The relative error was 2.97e-16 for the direct part and 1.21e-15 for the scattered part. The code then averages the two versions to remove this tiny difference.

## How many spherical waves are needed

The scattered field is a sum over spherical waves (the Mie series), which has to stop at some highest order $L$. We changed $L$ to see how much the results depend on it. The rings were 25 nm apart, the gold core had a radius of 6.75 nm, the silica shell was 1.125 nm thick and the vacuum wavelength was 849.166408 nm. Each row compares the original MieDipole calculation at the indicated order with the calculation at $L=160$ using the `functions/scaled_mie` solver included in this repository. Both calculations use the same physical model, times and map points. We report **maximum absolute differences**. The last digits of the smallest differences may vary with floating-point arithmetic.

| Highest order $L$ | Bright-state couplings (µeV) | Acceptor population | Interference contrast |
|---:|---:|---:|---:|
| 30 | 1.39e-5 | 1.85e-7 | 3.92e-3 |
| 40 | 5.64e-7 | 3.50e-9 | 7.91e-4 |
| 50 | 3.55e-8 | 1.86e-10 | 1.18e-4 |
| 53 | 1.34e-8 | 6.93e-11 | 6.96e-5 |
| 54 | 9.51e-9 | 4.55e-11 | 5.88e-5 |

- **Bright-state couplings:** all four couplings between the bright states of the two rings, including their signs and the two couplings between $x$ and $y$.
- **Acceptor population:** both initial states with the nanoparticle, at all 10,001 times from 0 to 20 ps. These values come from the equation for the 36 amplitudes. Without the nanoparticle there is no scattered field, so $L$ does not matter.
- **Interference contrast:** both maps, with 18,613 unmasked points per map. The contrast ranges from -1 to 1. This tests only the contrast plotted in (b, e). The error in a single field component can be different.

The maps include points much closer to the sphere than any pigment center. The scattered field varies over shorter distances there, so the maps need higher orders than the couplings and populations do. Of the orders we tested, 40 is the first with coupling differences below 1e-6 µeV and population differences below 1e-8. Order 53 is the first with contrast differences below 1e-4. By default, `reproduce` uses order 54 for both the dynamics and the maps.

### Why order 55 fails

At the gold/silica boundary, `MieCoreShell` calculates the ratio `f1` $=\xi_\ell(\zeta)/\psi_\ell(\zeta)$ of two Riccati-Bessel functions. Here $\ell$ is the Mie order, $\zeta=n_{\mathrm{s}}k_0r_{\mathrm{Au}}$ and $r_{\mathrm{Au}}$ is the radius of the gold core. For this small particle $\zeta\approx0.0724$. As $\ell$ increases, the numerator quickly becomes very large and the denominator very small.

At $\ell=55$, the magnitude of `f1` reaches $4.81\times10^{305}$. The code then multiplies it by a factor of magnitude $1.66\times10^5$ to get a quantity called `B`, which would be about $7.96\times10^{310}$. This is larger than the largest number that double precision can store ($1.80\times10^{308}$), so the magnetic-type scattering factor `beta` becomes `NaN`.

### How the higher orders were checked

The overflow comes only from numbers used along the way. The final scattering factors are very small. For the separate calculation, we therefore took the rapidly changing powers and double factorials out of the spherical Bessel and Hankel functions before evaluating them. The scaled functions are

$$
\widetilde{j}_ \ell(\zeta)=\frac{(2\ell+1)!!}{\zeta^\ell}j_\ell(\zeta),
\qquad
\widetilde{h}_ \ell^{(1)}(\zeta)=\frac{\zeta^{\ell+1}}{(2\ell-1)!!}h_\ell^{(1)}(\zeta).
$$

We then combined the factors analytically across the two boundaries, using logarithmic derivatives. For example, the ratio of the inner and outer values of $\xi_\ell/\psi_\ell$ in the silica shell can be calculated from the scaled functions and the small factor $(r_{\mathrm{Au}}/r_{\mathrm{out}})^{2\ell+1}$, where $r_{\mathrm{out}}$ is the outer radius of the shell. The large number `B` never appears, and the physical solution is unchanged.

This allowed us to go far beyond order 54 with the same Mie series. By default, `reproduce` uses the original MieDipole functions.

### How to use the scaled code

The code in [functions/scaled_mie](functions/scaled_mie) uses these scaled functions, so it also works above order 54. `reproduce` does not use it unless you switch it on. To do so, make two changes in `reproduce.m`.

1. Directly below the line `addpath(upstream,'-begin')`, add this line.

   ```matlab
   addpath(fullfile(root,'functions','scaled_mie'),'-begin')
   ```

2. Change `L = 54;` to the order you want, for example `L = 160;`.

Then run `reproduce` as before. The new results overwrite the files in `output/`, so copy that folder first if you want to keep the earlier results. To go back to the original MieDipole calculation, undo the two changes.

You do not need to replace any files, and the MieDipole files are not changed. MieDipole is still needed, because it calculates the direct field.

### Tests of the code in `scaled_mie`

The two solvers evaluate the angular part of the scattered field in different ways. At each order $\ell$, MieDipole explicitly sums over the $2\ell+1$ azimuthal components. The scaled solver uses the spherical harmonic addition theorem to express this sum in terms of Legendre polynomials and their derivatives. Comparing the solvers at the same order tests whether these two implementations agree.

- **Both solvers at order 54.** For the 36 pigments, the Frobenius norm of the difference between the scattered Green tensors divided by the Frobenius norm of the MieDipole result was $3.23\times10^{-14}$. The maximum absolute difference in interference contrast was approximately $1.65\times10^{-13}$ across both maps, with 18,613 unmasked points per map.
- **Scaled solver at order 160.** We compared this result with MieDipole at all five orders in the table (30, 40, 50, 53 and 54). At each order we checked the four signed couplings, both acceptor population curves and both interference maps. The population comparison covers 10,001 times per initial state. The contrast comparison covers 18,613 unmasked points per map.
- **Scaled solver at order 224.** The four bright-state couplings were unchanged from order 160 in this calculation. The maximum absolute difference in interference contrast across both maps was approximately $1.44\times10^{-15}$.
- **Other sizes and positions.** We also compared the two solvers at 12 randomly selected points around spheres with core radii of 6.75, 25, 60 and 150 nm at orders between 20 and 40. These spot checks do not establish an error bound for other configurations.
- **Full run:** we made the two changes described above and ran `reproduce` at order 160. All built-in checks passed, and the couplings and populations agreed with those in the README to all digits shown.

## If you change the system

For this geometry, the scaled calculation at order 160 agrees with order 224 to within $2\times10^{-15}$ in the interference contrast. If you change the wavelength, the nanoparticle size or material, or the pigment positions, compare successive orders for the observables of interest. Check agreement with the original MieDipole solver at an order where both implementations remain numerically stable.
