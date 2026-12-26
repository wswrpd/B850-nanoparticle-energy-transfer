# Polarization-dependent energy transfer between B850 rings

MATLAB reproduction of the six panels in Section 3.3. Two 18-site B850 rings flank a silica-coated gold sphere. The upper row starts in the donor x-bright eigenstate and the lower row in the y-bright eigenstate.

## Run

Open the folder containing `reproduce.m` in MATLAB. Enter the following command in the Command Window.

```matlab
reproduce
```

Open **output/B850_aligned_MATLAB.pdf** for the figure or **output/summary.json** for the numerical results. The run creates or updates files in `output/` and automatically compares wavefunction propagation with integration of the Lindblad equation.

**You can run this project without installing Git.** If you downloaded the project as a ZIP file, extract it first. On the first run, MATLAB uses `websave` and `unzip` to download and extract MieDipole from GitHub. This step requires internet access unless you supply a local copy as described below. Subsequent runs can use the verified cache offline.

Tested on Windows with MATLAB R2027a Prerelease and the MATLAB JVM. Allow roughly a minute on the test machine, plus startup and network time. Other releases and platforms have not been tested. No specialized toolbox is used.

### Online installation

The first run downloads the [pinned MieDipole archive](https://codeload.github.com/CoFFeeSooDa/MieDipole/zip/e4042dbfc0611960ffe1aa1d170499a32d240b3d) from GitHub, then verifies the 28 upstream MATLAB files against `inputs/lee_sha256.txt` after normalizing CRLF line endings. Only the original Functions directory is cached under `fullfile(prefdir,'B850_MieDipole')`. Later runs verify and reuse the local files. The MATLAB path is restored on exit.

MieDipole is a separate dependency. No upstream MATLAB source is distributed in this project. See the exact upstream revision at [https://github.com/CoFFeeSooDa/MieDipole/tree/e4042dbfc0611960ffe1aa1d170499a32d240b3d](https://github.com/CoFFeeSooDa/MieDipole/tree/e4042dbfc0611960ffe1aa1d170499a32d240b3d).

### Offline installation

If MieDipole is already cached, simply run `reproduce`. Otherwise, download the pinned archive linked above on a computer with internet access, transfer it to the offline computer and extract it anywhere you like.

In MATLAB, keep the folder containing `reproduce.m` as the current folder. Paste the entire block below into the Command Window. When the folder picker opens, navigate to the extracted MieDipole folder. Once you see **`Functions`, `InputFiles`, and `Tutorial`** listed side by side, **select the current folder**. Do not open or select any of the three subfolders. Clicking **Cancel** leaves your settings unchanged and skips the run.

```matlab
mieRoot = uigetdir(pwd, 'Select the MieDipole folder');
if ~isequal(mieRoot, 0)
    setenv('MIEDIPOLE_ROOT', mieRoot);
    reproduce
end
```

Clear the override with `setenv('MIEDIPOLE_ROOT','')`. To choose a different writable download location, set `B850_MIE_CACHE` to an absolute directory outside this repository. If verification fails, check the revision or choose a new empty cache directory. The installer leaves existing checkouts untouched.

## Reading the code

| File under functions/ | What to look for |
|---|---|
| [build_rings.m](functions/build_rings.m) | PDB assembly, NB-to-ND axes, rigid rotations and atomic clearance |
| [prepare_model.m](functions/prepare_model.m) | Isolated eigenstates, optical strengths, evaluation frequency and Au interpolation |
| [lee_dependency.m](functions/lee_dependency.m) | Pinned download and integrity checks |
| [vacuum_3d.m](functions/vacuum_3d.m) | Direct dipole response in a common Cartesian frame |
| [lee_sources.m](functions/lee_sources.m) and [lee_receive.m](functions/lee_receive.m) | Calls to Lee's source, core-shell and two-point routines |
| [site_response.m](functions/site_response.m) | Cartesian Green blocks, projected Hamiltonian and decay |
| [dynamics.m](functions/dynamics.m) | Amplitude propagation and independent integration of the full Lindblad equation |
| [field_maps.m](functions/field_maps.m) | Coherent donor superposition and interference contrast |
| [write_results.m](functions/write_results.m) and [plot_panels.m](functions/plot_panels.m) | Numerical exports, panel layout and figure files |

## What the six panels measure

The polarization index $e=x,y$ labels the initial donor state. The donor sites $\mathrm{D}$ are numbered 1–18 and the acceptor sites $\mathrm{A}$ are numbered 19–36.

| Initial donor state | Initial amplitude | Interference contrast | Acceptor-ring population |
|---|---|---|---|
| $\lvert B_x^{\mathrm{D}}\rangle$ | (a) $c_{xj}$ | (b) $C_x(\mathbf{r})$ | (c) $P_{\mathrm{A}}(t)$ |
| $\lvert B_y^{\mathrm{D}}\rangle$ | (d) $c_{yj}$ | (e) $C_y(\mathbf{r})$ | (f) $P_{\mathrm{A}}(t)$ |

### (a, d) Initial state preparation

Each ring contains the 18 B850 pigments from 1KZU. Each pigment has a point $Q_y$ transition dipole $\boldsymbol{\mu}_ j$ of magnitude 4.481 D at its Mg atom and a site energy of 12145 cm⁻¹. The $x$ axis joins the ring centers and $y$ is the transverse in-plane direction. Both rings are rotated by about 76.210906° in the input coordinate convention so that the collective transition dipoles of the two brightest isolated-ring eigenstates $|B_x\rangle$ and $|B_y\rangle$ align with $x$ and $y$, respectively.

The initial excitation is confined to the donor ring. The acceptor ring starts in its ground state.

$$
|B_e^{\mathrm{D}}\rangle = \sum_{j\in\mathrm{D}} c_{ej}|j\rangle,
\qquad \rho_{jk}(0)=c_{ej}c_{ek}^{\ast}\quad (j,k\in\mathrm{D}).
$$

The axes show $x-x_{\mathrm{D}}$ and $y-y_{\mathrm{D}}$ relative to the donor center. The colors show the signed amplitudes $c_{ej}$. Squaring their magnitudes gives the initial site populations $|c_{ej}|^2$. The arrows show the in-plane projections of $c_{ej}\boldsymbol{\mu}_ j$. The columns `Dx` and `Dy` in `sites.csv` contain $c_{xj}$ and $c_{yj}$ on the donor sites.

### (b, e) Field interference

The ring centers are separated by $d=25$ nm at $x=-12.5$ and $+12.5$ nm. The Au@SiO₂ nanoparticle is centered at the origin in vacuum. Its Au core has diameter 13.5 nm (radius 6.75 nm) and its silica shell has thickness 1.125 nm and refractive index $n_{\mathrm{s}}=1.45$. The calculation uses bulk Johnson–Christy Au without a size correction. PCHIP interpolates $n$ and $\kappa$ separately before forming the complex permittivity.

Both polarizations use the same bright-exciton frequency $\omega_\ast$, obtained from the dipole-strength-weighted mean energy of the donor bright doublet. This gives $\hbar\omega_\ast\approx 1.46$ eV and $\lambda_\ast=2\pi c/\omega_\ast\approx 849.2$ nm (849.166408 nm before rounding to one decimal place).

#### How Lee's MieDipole routines enter the calculation

A dipole at $\mathbf{r}_ j$ produces a field at the observation point $\mathbf{r}$. One contribution travels directly through vacuum. The other comes from the polarization induced in the coated sphere. We use the unmodified MieDipole routines to evaluate these contributions separately, with $k_0=\omega_\ast/c$ and the time convention $\exp(-\mathrm{i}\omega t)$.

$$
\overline{\overline{\mathbf{G}}}(\mathbf{r},\mathbf{r}_ j;\omega_\ast) =
\overline{\overline{\mathbf{G}}}_ 0(\mathbf{r},\mathbf{r}_ j;\omega_\ast) +
\overline{\overline{\mathbf{G}}}_ {\mathrm{sc}}(\mathbf{r},\mathbf{r}_ j;\omega_\ast).
$$

**Scattered field.** The spherical waves are centered on the nanoparticle. The following steps describe how a single dipole drives the sphere and how the scattered field reaches the observer.

1. **Describe the source.** In [lee_sources.m](functions/lee_sources.m), `C2S` converts the source position relative to the sphere center into radius, polar angle and azimuth. `VecTrans` uses both angles to project the Cartesian dipole onto the local radial and two tangential directions. `SourCoeff` then expands the dipole field in vector spherical waves.
2. **Calculate the response of the coated sphere.** `MieCoreShell` matches the electromagnetic fields at the vacuum–silica and silica–gold interfaces. It returns two sets of scattering coefficients, `alpha` and `beta`. The wrapper multiplies the corresponding source coefficients `p` and `q` by these factors at each Mie order. Higher orders resolve finer spatial features of the sphere's response. Each pigment remains an electric point dipole.
3. **Evaluate the response at the observer.** In [lee_receive.m](functions/lee_receive.m), `TwoGR0` sums the scattered waves in the local spherical basis at the observation point. The wrapper supplies `EdipS1 = zeros(3,1)` so that `out.G` contains only the scattered Green response to the specified source. `VecTrans` converts this vector back to laboratory Cartesian components using the observer's angles about the sphere center.

**Direct field at distinct points** ($\mathbf{r}\ne\mathbf{r}_ j$). In [vacuum_3d.m](functions/vacuum_3d.m), `EdipField` takes a Cartesian dipole and returns components in a spherical basis whose radial direction points from the source to the observer. The wrapper uses the polar angle and azimuth of $\mathbf{r}-\mathbf{r}_ j$ to rotate those components into the laboratory frame, then divides by $4\pi k_0^2$ to match the Green tensor normalization used by `TwoGR0`.

The two radial directions generally have different azimuths. For example, if the source is at $(-a,0,0)$ and the observer at $(0,a,0)$ with the sphere at the origin and $a$ larger than its outer radius, the direct field uses an azimuth of $45^\circ$ while the scattered field uses $90^\circ$. Treating the two bases separately lets us add the direct and scattered vectors in the same Cartesian frame for any source and observer azimuths. In [site_response.m](functions/site_response.m), repeating the calculation for unit dipoles along $x$, $y$ and $z$ gives the three columns of each $3\times3$ Green tensor block.

#### From spherical to Cartesian components in three dimensions

**1. Find the local axes at each point.** Let $\mathbf{r}_ {\mathrm{c}}$ be the sphere center. The source and observer use different displacement vectors,

$$
\mathbf{s}_ j=\mathbf{r}_ j-\mathbf{r}_ {\mathrm{c}},
\qquad
\mathbf{s}=\mathbf{r}-\mathbf{r}_ {\mathrm{c}}.
$$

For either nonzero vector $\mathbf{v}=(X,Y,Z)^{\mathrm{T}}$, Lee's `C2S` computes

$$
R=\sqrt{X^2+Y^2+Z^2},\qquad
\theta=\arccos(Z/R),\qquad
\phi=\operatorname{atan2}(Y,X).
$$

The polar angle $\theta$ is measured from $+z$ and the azimuth $\phi$ from $+x$ toward $+y$. These angles locate the point and determine its local axes. To express a dipole or field in those axes, `VecTrans` uses the following matrix. Its columns are the local unit vectors $\hat{\mathbf{e}}_ r$, $\hat{\mathbf{e}}_ \theta$ and $\hat{\mathbf{e}}_ \phi$ expressed in Cartesian coordinates.

$$
\mathbf{T}(\mathbf{v}) =
\begin{pmatrix}
\sin\theta\cos\phi & \cos\theta\cos\phi & -\sin\phi \cr
\sin\theta\sin\phi & \cos\theta\sin\phi &  \cos\phi \cr
\cos\theta & -\sin\theta & 0
\end{pmatrix}.
$$

Because these axes are orthonormal, $\mathbf{T}^{-1}=\mathbf{T}^{\mathrm{T}}$. For any vector $\mathbf{a}$ at that point, `VecTrans` uses the transpose for `'C2S'` and the matrix itself for `'S2C'`.

$$
\mathbf{a}_ {\mathrm{sph}}=\mathbf{T}^{\mathrm{T}}\mathbf{a}_ {\mathrm{cart}},
\qquad
\mathbf{a}_ {\mathrm{cart}}=\mathbf{T}\mathbf{a}_ {\mathrm{sph}}.
$$

**2. Transform both ends of the scattered Green tensor.** A Green tensor maps a source vector to a response vector. Its columns refer to the source axes and its rows to the observer axes. Write $\mathbf{T}_ j=\mathbf{T}(\mathbf{s}_ j)$ and $\mathbf{T}_ {\mathrm{obs}}=\mathbf{T}(\mathbf{s})$. At fixed $\omega_\ast$, let $\overline{\overline{\mathbf{G}}}_ {\mathrm{sc}}^{\mathrm{sph}}$ denote the matrix in these two local spherical bases. The corresponding laboratory tensor is

$$
\boxed{
\overline{\overline{\mathbf{G}}}_ {\mathrm{sc}}^{\mathrm{cart}}(\mathbf{r},\mathbf{r}_ j)
=\mathbf{T}_ {\mathrm{obs}}\thinspace
\overline{\overline{\mathbf{G}}}_ {\mathrm{sc}}^{\mathrm{sph}}(\mathbf{r},\mathbf{r}_ j)\thinspace
\mathbf{T}_ j^{\mathrm{T}}
}.
$$

Read the product from right to left. First project the source dipole onto its local axes, then apply the spherical Green tensor, and finally rotate the response into the laboratory axes. In general $\mathbf{T}_ j$ and $\mathbf{T}_ {\mathrm{obs}}$ differ, even when both points lie in the same plane.

**3. Connect the formula to `TwoGR0`.** For one Cartesian unit source $\hat{\mathbf{e}}_ \alpha$ with $\alpha=x,y,z$, `lee_sources.m` already applies $\mathbf{T}_ j^{\mathrm{T}}$ before calling `SourCoeff`. With `EdipS1` set to zero, `out.G` from `TwoGR0` is the resulting three-component vector $\mathbf{g}^{\mathrm{sph}}_ \alpha$ at the observer.

$$
\mathbf{g}^{\mathrm{sph}}_ \alpha =
\overline{\overline{\mathbf{G}}}_ {\mathrm{sc}}^{\mathrm{sph}}\thinspace
\mathbf{T}_ j^{\mathrm{T}}\hat{\mathbf{e}}_ \alpha,
\qquad
\mathbf{g}^{\mathrm{cart}}_ \alpha =
\mathbf{T}_ {\mathrm{obs}}\thinspace\mathbf{g}^{\mathrm{sph}}_ \alpha.
$$

This explains why `lee_receive.m` applies only `VecTrans(...,'S2C')` to `out.G`. The source rotation has already been included. For an observer at site $i$, `site_response.m` groups the three Cartesian responses as columns of `R.Gsc(3*i-2:3*i,3*j-2:3*j)`.

$$
\overline{\overline{\mathbf{G}}}_ {\mathrm{sc}}^{\mathrm{cart}}(\mathbf{r}_ i,\mathbf{r}_ j)
=\begin{bmatrix}
\mathbf{g}^{\mathrm{cart}}_ x &
\mathbf{g}^{\mathrm{cart}}_ y &
\mathbf{g}^{\mathrm{cart}}_ z
\end{bmatrix}.
$$

**4. Use the source-to-observer direction for the direct field.** For $\mathbf{d}=\mathbf{r}-\mathbf{r}_ j\ne\mathbf{0}$, let $\mathbf{f}_ \alpha$ be the vector returned by `EdipField(1,k0,C2S(d),e_alpha)` for the same Cartesian unit source. Since `EdipField` accepts Cartesian input, only the output components need to be rotated. In vacuum, `vacuum_3d.m` computes

$$
\overline{\overline{\mathbf{G}}}_ 0^{\mathrm{cart}}(\mathbf{r},\mathbf{r}_ j)
\thinspace\hat{\mathbf{e}}_ \alpha =
\frac{\mathbf{T}(\mathbf{d})\thinspace\mathbf{f}_ \alpha}{4\pi k_0^2}.
$$

Both contributions now use the same laboratory axes and normalization. When $\mathbf{d}=\mathbf{0}$, the direct field has no defined radial direction and the code uses the self term below.

#### Coincident points (the self Green function)

For the diagonal site block $i=j$, the source and observer are at **the same position**, $\mathbf{r}=\mathbf{r}_ j$. This case enters the decay rate of a pigment at its own position. The field maps in (b, e) exclude the source positions.

**Vacuum contribution.** At zero separation the point-dipole expression in `EdipField` is singular. Only in this coincident-point case, `vacuum_3d` bypasses `EdipField`, omits the divergent real vacuum self term and retains the finite imaginary part. The regularized vacuum tensor used in the code is

$$
\overline{\overline{\mathbf{G}}}_ 0^{\mathrm{reg}}(\mathbf{r}_ j,\mathbf{r}_ j;\omega_\ast)
=\frac{\mathrm{i}k_0}{6\pi}\thinspace\mathbf{I},
$$

where $\mathbf{I}$ is the $3\times3$ identity tensor. This term gives the vacuum spontaneous decay rate.

**Scattered contribution.** The field scattered back to the emitting pigment remains finite because the pigment lies outside the sphere at a nonzero distance from its surface. The code evaluates $\overline{\overline{\mathbf{G}}}_ {\mathrm{sc}}(\mathbf{r}_ j,\mathbf{r}_ j;\omega_\ast)$ with the same Mie routines as for distinct sites. Its imaginary part contributes to $\Gamma_{jj}$ along with the vacuum term. We set $(\Delta H_{\mathrm{sc}})_ {jj}=0$ to neglect the particle-induced site energy shift. This is a separate model assumption from the regularization of the vacuum self term.

#### Fields and interference contrast

The index $q=0$ denotes the direct vacuum field and $q=\mathrm{sc}$ denotes the field scattered by the nanoparticle. For each preparation the code coherently sums the donor contributions with their signed weights $c_{ej}$.

$$
\mathbf{E}_ e^q(\mathbf{r}) =
\frac{\omega_\ast^2}{\varepsilon_0 c^2}
\sum_{j\in\mathrm{D}}
\overline{\overline{\mathbf{G}}}_ q(\mathbf{r},\mathbf{r}_ j;\omega_\ast)
\cdot\boldsymbol{\mu}_ j\thinspace c_{ej},
\qquad q=0,\thinspace\mathrm{sc}.
$$

For the scattered field, the code sums the weighted source coefficients before evaluating the field at each pixel. The background in (b, e) shows the normalized interference contrast

$$
\begin{aligned}
C_e(\mathbf{r})
&\equiv \frac{|\mathbf{E}_ e^0(\mathbf{r})+\mathbf{E}_ e^{\mathrm{sc}}(\mathbf{r})|^2}
{|\mathbf{E}_ e^0(\mathbf{r})|^2+|\mathbf{E}_ e^{\mathrm{sc}}(\mathbf{r})|^2}-1\cr
&= \frac{2\thinspace\mathrm{Re}\negthinspace\left[\mathbf{E}_ e^{0\ast}(\mathbf{r})\cdot\mathbf{E}_ e^{\mathrm{sc}}(\mathbf{r})\right]}
{|\mathbf{E}_ e^0(\mathbf{r})|^2+|\mathbf{E}_ e^{\mathrm{sc}}(\mathbf{r})|^2}.
\end{aligned}
$$

Red indicates constructive interference ($C_e>0$) and blue indicates destructive interference ($C_e<0$). The columns `C_x` and `C_y` in `contrast.csv` give $C_x(\mathbf{r})$ and $C_y(\mathbf{r})$. Donor colors repeat the initial amplitudes from (a, d). Open white circles mark the acceptor sites.

The $z=0$ grid has 181 × 141 points. We exclude the sphere, a 0.2 nm exterior margin, points within 0.6 nm of a source and pixels below the intensity threshold. The Hamiltonian uses the actual 3D pigment coordinates independently of this map.

### (c, f) Acceptor-ring population

The curves show the probability of finding the excitation anywhere on the acceptor ring, summed over its 18 pigments.

$$
P_{\mathrm{A}}(t)=\sum_{i\in\mathrm{A}}\rho_{ii}(t).
$$

The dark curve shows **No nanoparticle** and the orange curve shows **Au@SiO₂**. The population includes the effect of excitation loss. We do not divide by the surviving population or interpret the result as a trapping yield.

#### Lindblad equation

The density matrix spans the ground state $|\mathrm{G}\rangle$ and 36 singly excited states. With $\hat{\sigma}_ i=|\mathrm{G}\rangle\langle i|$, the master equation in Section 3.3 is

$$
\begin{aligned}
\frac{\mathrm{d}\hat{\rho}}{\mathrm{d}t}
&=-\frac{\mathrm{i}}{\hbar}
\left[\hat{H}_ 0+\Delta\hat{H}_ {\mathrm{sc}},\hat{\rho}\right]\cr
&\quad+\sum_{i,j=1}^{36}\Gamma_{ij}
\left(\hat{\sigma}_ j\hat{\rho}\hat{\sigma}_ i^\dagger
-\frac{1}{2}\left\lbrace\hat{\sigma}_ i^\dagger\hat{\sigma}_ j,\hat{\rho}\right\rbrace\right).
\end{aligned}
$$

The vacuum Hamiltonian $\hat{H}_ 0$ includes the site energies, electrostatic intra-ring couplings and retarded inter-ring couplings. The common site energy is removed during propagation. The nanoparticle changes the coherent couplings through the real part of the scattering Green tensor.

$$
(\Delta H_{\mathrm{sc}})_ {ij} =
-\frac{\omega_\ast^2}{\varepsilon_0 c^2}
\boldsymbol{\mu}_ i\cdot\mathrm{Re}\thinspace
\overline{\overline{\mathbf{G}}}_ {\mathrm{sc}}(\mathbf{r}_ i,\mathbf{r}_ j;\omega_\ast)
\cdot\boldsymbol{\mu}_ j,\qquad i\ne j.
$$

We set $(\Delta H_{\mathrm{sc}})_ {ii}=0$, omitting nanoparticle-induced site shifts. Individual and collective decay depend on the imaginary part of the **total** Green tensor, including the diagonal terms.

$$
\Gamma_{ij} =
\frac{2\omega_\ast^2}{\hbar\varepsilon_0 c^2}
\boldsymbol{\mu}_ i\cdot\mathrm{Im}\thinspace
\overline{\overline{\mathbf{G}}}(\mathbf{r}_ i,\mathbf{r}_ j;\omega_\ast)
\cdot\boldsymbol{\mu}_ j.
$$

For the vacuum curves we set the scattering tensor to zero and retain vacuum decay. Both calculations omit vibrations, static disorder, pure dephasing, trapping and changes to the initial preparation caused by the nanoparticle.

#### Wavefunction propagation and numerical check

All jumps lead to $|\mathrm{G}\rangle$ and there is no further excitation. For either pure initial state the excited block therefore satisfies $\rho_{ij}(t)=a_i(t)a_j^\ast(t)$, where $\mathbf{a}(t)$ contains the 36 unnormalized excited-state amplitudes. With $H_0$, $\Delta H_{\mathrm{sc}}$ and $\Gamma$ denoting the corresponding 36 × 36 matrices, the code propagates

$$
\frac{\mathrm{d}\mathbf{a}}{\mathrm{d}t}
=\left[-\frac{\mathrm{i}}{\hbar}(H_0+\Delta H_{\mathrm{sc}})-\frac{\Gamma}{2}\right]\mathbf{a},
\qquad P_{\mathrm{A}}(t)=\sum_{i\in\mathrm{A}}|a_i(t)|^2.
$$

The plotted curves use these amplitudes. To check the wavefunction results, we independently integrate the full 37-state Lindblad equation with `ode113` using the same initial state, Hamiltonian and collective decay matrix. The run compares the donor, acceptor and ground-state populations at 10,001 times and every density matrix element at 2 and 20 ps. The absolute tolerance for these comparisons is $10^{-8}$.

## MATLAB results for the default parameters

| Preparation | Environment | Mean $P_{\mathrm{A}}(t)$ over 0–20 ps | $P_{\mathrm{A}}(20\thinspace\mathrm{ps})$ |
|---|---|---:|---:|
| $x$ | No nanoparticle | 0.06415328 | 0.18721546 |
| $x$ | Au@SiO₂ | 0.40569746 | 0.89764358 |
| $y$ | No nanoparticle | 0.01510675 | 0.04502258 |
| $y$ | Au@SiO₂ | 0.00081277 | 0.00235188 |

For the same polarization on the two rings, the bright-channel coupling is

$$
J_{ee}=\langle B_e^{\mathrm{A}}|\hat{H}_ 0+\Delta\hat{H}_ {\mathrm{sc}}|B_e^{\mathrm{D}}\rangle
=J_{ee}^{0}+J_{ee}^{\mathrm{sc}}.
$$

The Au@SiO₂ nanoparticle increases $|J_{xx}|$ from 14.74 to 44.48 µeV and reduces $|J_{yy}|$ from 7.04 to 1.60 µeV. The signed couplings with the particle are shown below. Rows label the acceptor polarization and columns label the donor polarization.

$$
\begin{pmatrix}
J_{xx} & J_{xy}\cr
J_{yx} & J_{yy}
\end{pmatrix}
=\begin{pmatrix}
-44.47769 & 0.62817\cr
0.62441 & 1.59539
\end{pmatrix}\thinspace\mu\mathrm{eV}.
$$

This projection helps interpret the curves. The dynamics retain all 36 pigments, including cross-polarization couplings and the full collective decay matrix.

**Convergence of the nanoparticle Mie series.** For this geometry and wavelength, we compared **order 40** with a separate order-160 calculation using scaled radial functions. The maximum absolute difference was $5.64\times10^{-7}$ µeV across the four bright-state couplings and $3.50\times10^{-9}$ in $P_{\mathrm{A}}(t)$ across both initial polarizations and all 10,001 time points from 0 to 20 ps.

The interference maps converge more slowly. The largest absolute difference in $C_e(\mathbf{r})$ across both maps was below $10^{-4}$ by order 53. At **order 54**, used by `reproduce` for both the site tensors and the field maps, this difference was $5.88\times10^{-5}$.

**Why order 55 overflows for this particle.** At the gold–silica interface, Lee's `MieCoreShell` routine forms the ratio `f1` $=\xi_\ell(z)/\psi_\ell(z)$ of two Riccati–Bessel functions, where $z=n_{\mathrm{s}}k_0a$ and $a$ is the Au core radius. For our small size parameter ($z\approx0.0724$), the numerator grows rapidly with the Mie order $\ell$ while the denominator shrinks. At $\ell=55$, the magnitude of `f1` reaches $4.81\times10^{305}$. Multiplication by a boundary-matching factor of magnitude $1.66\times10^5$ would give an intermediate quantity `B` of magnitude about $7.96\times10^{310}$. This exceeds the largest finite double-precision value ($1.80\times10^{308}$), so the magnetic scattering coefficient `beta` becomes `NaN`.

**How we evaluated higher orders.** For the separate convergence check, we factored out the rapidly varying powers and double factorials from the spherical Bessel and Hankel functions before evaluating them. The scaled functions are

$$
\widetilde{j}_ \ell(z)=\frac{(2\ell+1)!!}{z^\ell}j_\ell(z),
\qquad
\widetilde{h}_ \ell^{(1)}(z)=\frac{z^{\ell+1}}{(2\ell-1)!!}h_\ell^{(1)}(z).
$$

We then combined the factors analytically across the two interfaces using logarithmic derivatives. For example, the ratio of the inner and outer values of $\xi_\ell/\psi_\ell$ in the silica shell can be evaluated using the scaled functions and the small factor $(a/b)^{2\ell+1}$, where $b$ is the outer shell radius. This avoids forming the large intermediate `B` and leaves the physical Mie solution unchanged. The distributed `reproduce` workflow uses Lee's original, unmodified routines.

## Output files

- `B850_aligned_MATLAB.png`, `.pdf`, `.svg` contain the same six panels. The PNG is 5100 × 2580 pixels.
- `summary.json` records the inputs, revision, couplings, means, endpoints and comparison errors.
- `sites.csv`, `contrast.csv` and `populations.csv` provide the geometry, map and both time traces. Site numbering begins at 1. Time in the CSV is in ps.
- `results.mat` contains `m` (model), `R` (Green matrices, H and Γ), `F` (complex vector fields in V/m and contrast), `D` (dynamics) and `rev`. Green tensors use consecutive xyz blocks and units m⁻¹. Hamiltonians are in eV and decay matrices in fs⁻¹. The axes of `D.wave` and `D.lindblad` are time, observable (acceptor, donor, ground), initial polarization (x,y) and environment (vacuum, particle).

## Attribution and sources

- Please cite Ming-Wei Lee and Liang-Yan Hsu, [Controllable Frequency Dependence of Resonance Energy Transfer Coupled with Localized Surface Plasmon Polaritons](https://doi.org/10.1021/acs.jpclett.0c01989), *J. Phys. Chem. Lett.* **11**, 6796–6804 (2020), as requested by the [MieDipole repository](https://github.com/CoFFeeSooDa/MieDipole). The wrappers, molecular geometry, dynamics and figure generation in this project are separate from that solver.
- Geometry from [PDB 1KZU](https://www.rcsb.org/structure/1KZU) and [Prince et al. (1997)](https://doi.org/10.1006/jmbi.1997.0966). See [wwPDB data usage](https://www.wwpdb.org/about/usage-policies). Ring placement and particle geometry are model choices.
- Pigment parameters from [Kunsel et al. (2019)](https://doi.org/10.1021/acs.jpcb.8b10176). Only the B850 electronic sites are retained.
- [Johnson and Christy (1972)](https://doi.org/10.1103/PhysRevB.6.4370), [Au optical data table](https://github.com/polyanskiy/refractiveindex.info-database/blob/main/database/data/main/Au/nk/Johnson.yml), CC0 notice preserved.
- For the weak-coupling framework see [Chuang and Hsu (2024)](https://doi.org/10.1063/5.0192704).
