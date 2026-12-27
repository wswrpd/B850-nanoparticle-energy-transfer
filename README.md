# Polarization-dependent energy transfer between B850 rings

This MATLAB code reproduces the six panels in Section 3.3. Two B850 rings, each with 18 pigments, sit on opposite sides of a silica-coated gold sphere. The donor ring starts out excited and the acceptor ring starts in its ground state. In the upper row the donor starts in its x-bright state. In the lower row it starts in its y-bright state.

## Run

Open the folder containing `reproduce.m` in MATLAB and enter this command in the Command Window.

```matlab
reproduce
```

When it finishes, open **output/B850_aligned_MATLAB.pdf** for the figure or **output/summary.json** for the numbers. Each run overwrites the files that an earlier run saved in `output/`. It also solves the dynamics in two different ways and checks that the results agree.

**You do not need Git.** If you downloaded the project as a ZIP file, extract it first. The first run needs internet access because it downloads MieDipole, which calculates how the coated sphere scatters light. Later runs use the saved copy, so they also work offline. If your computer has no internet access, see [Offline installation](#offline-installation).

A run took about a minute on our test machine. We have tested the code only on Windows with MATLAB R2027a Prerelease. No extra toolboxes are needed. Do not start MATLAB with the `-nojvm` option, because the code needs Java to check the MieDipole files.

### Online installation

The first run does the following for you.

1. It downloads the [exact version of MieDipole that we used](https://codeload.github.com/CoFFeeSooDa/MieDipole/zip/e4042dbfc0611960ffe1aa1d170499a32d240b3d) from GitHub.
2. It uses the SHA-256 checksums in `inputs/lee_sha256.txt` to check that all 28 MATLAB files are the original ones.
3. It saves MieDipole's `Functions` folder inside your MATLAB preferences folder. The location is `fullfile(prefdir,'B850_MieDipole')`.

Later runs check the saved files again and reuse them. Your MATLAB search path is restored when the run ends.

MieDipole is a separate project, and none of its source code is included here. You can browse the version we used at [https://github.com/CoFFeeSooDa/MieDipole/tree/e4042dbfc0611960ffe1aa1d170499a32d240b3d](https://github.com/CoFFeeSooDa/MieDipole/tree/e4042dbfc0611960ffe1aa1d170499a32d240b3d).

### Offline installation

If this computer has already downloaded MieDipole, simply run `reproduce`. Otherwise, download the ZIP file linked above on a computer with internet access, copy it to the offline computer and extract it anywhere you like.

In MATLAB, keep the folder containing `reproduce.m` as the current folder and paste the whole block below into the Command Window. A folder picker opens. Go into the extracted MieDipole folder until you see **`Functions`, `InputFiles` and `Tutorial`** side by side, then **select the folder you are in**. Do not select any of those three folders. If you click **Cancel**, nothing is changed and nothing runs.

```matlab
mieRoot = uigetdir(pwd, 'Select the MieDipole folder');
if ~isequal(mieRoot, 0)
    setenv('MIEDIPOLE_ROOT', mieRoot);
    reproduce
end
```

After you restart MATLAB, paste this block again instead of entering `reproduce`.

## Reading the code

| File under functions/ | What it does |
|---|---|
| [build_rings.m](functions/build_rings.m) | Builds both rings from the PDB file. Each pigment sits at its Mg atom, and its $Q_y$ direction runs from nitrogen atom NB to nitrogen atom ND. Also checks that the sphere does not overlap any atoms |
| [prepare_model.m](functions/prepare_model.m) | Finds the two bright states of each ring, the frequency used for the fields and the optical constants of gold at that frequency |
| [lee_dependency.m](functions/lee_dependency.m) | Downloads MieDipole and checks its files |
| [vacuum_3d.m](functions/vacuum_3d.m) | Calculates the field that travels directly from one point to another |
| [lee_sources.m](functions/lee_sources.m) and [lee_receive.m](functions/lee_receive.m) | Use MieDipole to calculate the field scattered by the sphere |
| [scaled_mie/](functions/scaled_mie) | Optional separate code for higher Mie orders. See [Going beyond order 54](#going-beyond-order-54) |
| [site_response.m](functions/site_response.m) | Turns both fields into the couplings and decay rates among all 36 pigments |
| [dynamics.m](functions/dynamics.m) | Calculates how the excitation moves over time, in two different ways |
| [field_maps.m](functions/field_maps.m) | Calculates the interference contrast maps |
| [write_results.m](functions/write_results.m) and [plot_panels.m](functions/plot_panels.m) | Save the numbers and draw the figure |

## The system

Both rows use the same ring geometry. We prepare each bright state using the isolated donor ring. Panels (b, e) show how the field scattered by the coated sphere interferes with the direct field. Panels (c, f) compare the dynamics with and without the sphere at the same evaluation frequency.

**Rings.** Each ring contains the 18 B850 pigments from the crystal structure 1KZU. Each pigment is treated as a point dipole at its Mg atom, with a $Q_y$ transition dipole $\boldsymbol{\mu}_ j$ of 4.481 D and a site energy of 12145 cm⁻¹. The donor ring is centered at $x=-12.5$ nm and the acceptor ring at $x=+12.5$ nm, so the centers are $d=25$ nm apart. The $x$ axis runs through both ring centers, and $y$ is the other in-plane direction.

**Bright states.** In the single-excitation model, each of the 18 pigments in a ring contributes one localized excited state. Intra-ring coupling mixes these states into 18 excitons, two of which carry about 98% of the ring's oscillator strength. We call them the bright states $|B_x\rangle$ and $|B_y\rangle$, and we orient each ring so that their total transition dipoles point along $x$ and $y$. To do this, the code starts from the PDB coordinates, rotates each ring by about 76.210906° about the $z$ axis (counterclockwise seen from $+z$), and then flips it by 180° about the $x$ axis.

**Nanoparticle.** The Au@SiO₂ nanoparticle is centered at the origin in vacuum. Its gold core has a diameter of 13.5 nm (radius 6.75 nm). Its silica shell is 1.125 nm thick and has a refractive index of $n_{\mathrm{s}}=1.45$. For gold we use the bulk data of Johnson and Christy, with no correction for the small size of the particle. Their table lists $n$ and $\kappa$ only at certain wavelengths. We interpolate each of them to the wavelength below (with MATLAB's `pchip`) and then calculate the permittivity $(n+\mathrm{i}\kappa)^2$.

**Frequency.** All fields are calculated at one frequency $\omega_{\mathrm{B}}$, for both polarizations. Its energy $\hbar\omega_{\mathrm{B}}$ is the average energy of the donor ring's two bright states, weighted by the square of each state's transition dipole. This gives $\hbar\omega_{\mathrm{B}}\approx 1.46$ eV and $\lambda_{\mathrm{B}}=2\pi c/\omega_{\mathrm{B}}\approx 849.2$ nm (849.166408 nm before rounding).

## What the six panels show

The index $e=x,y$ tells which bright state the donor ring starts in. The donor pigments $\mathrm{D}$ are numbered 1–18 and the acceptor pigments $\mathrm{A}$ are numbered 19–36.

| Initial donor state | Initial amplitude | Interference contrast | Acceptor-ring population |
|---|---|---|---|
| $\lvert B_x^{\mathrm{D}}\rangle$ | (a) $c_{xj}$ | (b) $C_x(\mathbf{r})$ | (c) $P_{\mathrm{A}}(t)$ |
| $\lvert B_y^{\mathrm{D}}\rangle$ | (d) $c_{yj}$ | (e) $C_y(\mathbf{r})$ | (f) $P_{\mathrm{A}}(t)$ |

### (a, d) Initial state

At $t=0$ the excitation is entirely on the donor ring, in one of its two bright states. The acceptor ring is in its ground state.

$$
|B_e^{\mathrm{D}}\rangle = \sum_{j\in\mathrm{D}} c_{ej}|j\rangle,
\qquad \rho_{jk}(0)=c_{ej}c_{ek}^{\ast}\quad (j,k\in\mathrm{D}).
$$

The axes show the position relative to the donor center, $x-x_{\mathrm{D}}$ and $y-y_{\mathrm{D}}$. The colors show the amplitudes $c_{ej}$, which can be positive or negative. The probability of finding the excitation on pigment $j$ is $|c_{ej}|^2$. The arrows show $c_{ej}\boldsymbol{\mu}_ j$ projected onto the $xy$ plane, so a negative amplitude reverses the arrow. In `sites.csv`, the columns `Dx` and `Dy` list $c_{xj}$ and $c_{yj}$.

### (b, e) Field interference

A pigment at $\mathbf{r}_ j$ creates a field at an observation point $\mathbf{r}$. Part of this field arrives directly through vacuum. The rest arrives after being scattered by the coated sphere. The maps show where these two parts reinforce each other and where they weaken each other.

A Green tensor is a $3\times3$ matrix that relates the dipole at $\mathbf{r}_j$ to the electric field at $\mathbf{r}$. Multiplying the tensor by the dipole vector and the factor $k_0^2/\varepsilon_0$ gives the field. We use $k_0=\omega_{\mathrm{B}}/c$ and the time dependence $\exp(-\mathrm{i}\omega t)$. The total Green tensor is the sum of the direct vacuum and scattered parts.

$$
\overline{\overline{\mathbf{G}}}(\mathbf{r},\mathbf{r}_ j;\omega_{\mathrm{B}}) =
\overline{\overline{\mathbf{G}}}_ 0(\mathbf{r},\mathbf{r}_ j;\omega_{\mathrm{B}}) +
\overline{\overline{\mathbf{G}}}_ {\mathrm{sc}}(\mathbf{r},\mathbf{r}_ j;\omega_{\mathrm{B}}).
$$

#### How the two parts are calculated

The steps and coordinate transformations below describe the **default MieDipole calculation**. The [optional scaled solver](#going-beyond-order-54) uses the spherical harmonic addition theorem to evaluate the scattered Green tensor directly in Cartesian coordinates. Both approaches use the same signed donor amplitudes and the same direct vacuum field.

**Scattered field.** Steps 1 and 2 are in [lee_sources.m](functions/lee_sources.m) and step 3 is in [lee_receive.m](functions/lee_receive.m).

1. **Describe the source.** Take the sphere center as the origin. `C2S` finds where the pigment sits: its distance $r$ from the center, its angle $\theta$ from the $+z$ axis, and its angle $\phi$ around the $z$ axis, measured from $+x$ toward $+y$. At that position, `VecTrans` splits the pigment's dipole into three parts: one pointing straight away from the sphere and two parallel to its surface. `SourCoeff` then writes the dipole's field as a sum of spherical waves centered on the sphere, with amplitudes `p` and `q`.
2. **Calculate how the sphere responds.** `MieCoreShell` works out how strongly the sphere scatters each spherical wave by matching the fields at the vacuum/silica and silica/gold boundaries. For each wave order it returns two factors, `alpha` for the electric-type waves and `beta` for the magnetic-type waves. The code multiplies `p` by `alpha` and `q` by `beta`. Including higher orders captures finer detail in the field near the sphere.
3. **Add up the scattered waves.** `TwoGR0` sums the scattered waves at the observation point. By default it also adds the direct field. We switch that off by setting `EdipS1 = zeros(3,1)`, because we calculate the direct field separately and it must not be counted twice. `VecTrans` then converts the result from the local directions at the observation point back to $x$, $y$ and $z$.

**Direct field.** In [vacuum_3d.m](functions/vacuum_3d.m), `EdipField` calculates the field that travels straight from the pigment to the observation point. Its result is also given along local directions, but here "outward" means away from the pigment, not away from the sphere center. The code converts it to $x$, $y$ and $z$ and divides by $4\pi k_0^2$, so that it has the same units and scaling as the result of `TwoGR0`.

**Why we calculate the direct field separately.** The two outward directions are usually different. For example, put a pigment at $(-10,0,0)$ nm and an observation point at $(0,10,0)$ nm, with the sphere at the origin. Seen from the pigment, the observation point lies at an azimuth $\phi$ of 45°. Seen from the sphere center, it lies at 90°. For the direct field, the default conversion in `TwoGR0` accounts for the difference in polar angles alone. For general three-dimensional geometries, the azimuthal difference must also be included. We therefore convert each part to $x$, $y$ and $z$ on its own and then add them.

**From one dipole to the full Green tensor.** [site_response.m](functions/site_response.m) repeats the calculation for unit dipoles along $x$, $y$ and $z$. The three resulting vectors are the three columns of the $3\times3$ matrix.

**`C2S` appears with two meanings.** The function `C2S(...)` converts the position of a point into $(r,\theta,\phi)$. The option in `VecTrans(...,'C2S')` converts the components of a vector, such as a dipole, at that point. The option `'S2C'` converts them back.

#### The same steps as formulas

This section gives the formulas behind the conversions above. You do not need it to run the code.

**Local directions.** Let $\mathbf{r}_ {\mathrm{c}}$ be the sphere center. For the scattered field, the pigment and the observation point are both measured from there.

$$
\mathbf{s}_ j=\mathbf{r}_ j-\mathbf{r}_ {\mathrm{c}},
\qquad
\mathbf{s}=\mathbf{r}-\mathbf{r}_ {\mathrm{c}}.
$$

For any nonzero vector $\mathbf{v}=(X,Y,Z)^{\mathrm{T}}$, `C2S` calculates

$$
r=\sqrt{X^2+Y^2+Z^2},\qquad
\theta=\arccos(Z/r),\qquad
\phi=\mathrm{atan2}(Y,X).
$$

`VecTrans` uses the two angles to build the matrix below. Its columns are the local unit vectors $\hat{\mathbf{e}}_ r$, $\hat{\mathbf{e}}_ \theta$ and $\hat{\mathbf{e}}_ \phi$, written in $x$, $y$ and $z$ components.

$$
\mathbf{T}(\mathbf{v}) =
\begin{pmatrix}
\sin\theta\cos\phi & \cos\theta\cos\phi & -\sin\phi \\
\sin\theta\sin\phi & \cos\theta\sin\phi &  \cos\phi \\
\cos\theta & -\sin\theta & 0
\end{pmatrix}.
$$

The three unit vectors are perpendicular to each other, so the inverse of this matrix is its transpose, $\mathbf{T}^{-1}=\mathbf{T}^{\mathrm{T}}$. A vector $\mathbf{w}$ at that point is converted by the option `'C2S'` (left) and converted back by `'S2C'` (right).

$$
\mathbf{w}_ {\mathrm{sph}}=\mathbf{T}^{\mathrm{T}}\mathbf{w}_ {\mathrm{cart}},
\qquad
\mathbf{w}_ {\mathrm{cart}}=\mathbf{T}\mathbf{w}_ {\mathrm{sph}}.
$$

**Scattered part.** Write $\mathbf{T}_ j=\mathbf{T}(\mathbf{s}_ j)$ for the pigment and $\mathbf{T}_ {\mathrm{obs}}=\mathbf{T}(\mathbf{s})$ for the observation point. Let $\overline{\overline{\mathbf{G}}}_ {\mathrm{sc}}^{\mathrm{sph}}$ be the Green tensor written in the local directions at these two points. In $x$, $y$ and $z$ components it becomes

$$
\boxed{
\overline{\overline{\mathbf{G}}}_ {\mathrm{sc}}^{\mathrm{cart}}(\mathbf{r},\mathbf{r}_ j)
=\mathbf{T}_ {\mathrm{obs}}\thinspace
\overline{\overline{\mathbf{G}}}_ {\mathrm{sc}}^{\mathrm{sph}}(\mathbf{r},\mathbf{r}_ j)\thinspace
\mathbf{T}_ j^{\mathrm{T}}
}.
$$

Read it from right to left: split the dipole into its local parts, apply the Green tensor, then convert the result to $x$, $y$ and $z$. The two matrices $\mathbf{T}_ j$ and $\mathbf{T}_ {\mathrm{obs}}$ are usually different, even when both points lie in the same plane.

The default MieDipole calculation builds the scattered Green tensor one column at a time. For a unit dipole $\hat{\mathbf{e}}_ \alpha$ with $\alpha=x,y,z$, `lee_sources.m` applies $\mathbf{T}_ j^{\mathrm{T}}$ and `TwoGR0` returns the vector $\mathbf{g}_ \alpha^{\mathrm{sph}}$ as `out.G`. That leaves only $\mathbf{T}_ {\mathrm{obs}}$ for `lee_receive.m` to apply.

$$
\mathbf{g}_ \alpha^{\mathrm{sph}} =
\overline{\overline{\mathbf{G}}}_ {\mathrm{sc}}^{\mathrm{sph}}\thinspace
\mathbf{T}_ j^{\mathrm{T}}\hat{\mathbf{e}}_ \alpha,
\qquad
\mathbf{g}_ \alpha^{\mathrm{cart}} =
\mathbf{T}_ {\mathrm{obs}}\thinspace\mathbf{g}_ \alpha^{\mathrm{sph}}.
$$

When the observation point is pigment $i$, `site_response.m` stores the three vectors as the columns of `R.Gsc(3*i-2:3*i,3*j-2:3*j)`.

$$
\overline{\overline{\mathbf{G}}}_ {\mathrm{sc}}^{\mathrm{cart}}(\mathbf{r}_ i,\mathbf{r}_ j)
=\begin{bmatrix}
\mathbf{g}_ x^{\mathrm{cart}} &
\mathbf{g}_ y^{\mathrm{cart}} &
\mathbf{g}_ z^{\mathrm{cart}}
\end{bmatrix}.
$$

**Direct part.** Here the local directions come from the vector that points from the pigment to the observation point, $\boldsymbol{\delta}=\mathbf{r}-\mathbf{r}_ j\ne\mathbf{0}$. Let $\mathbf{f}_ \alpha$ be the result of `EdipField(1,k,C2S(delta),dipole)` for the unit dipole $\hat{\mathbf{e}}_ \alpha$. `EdipField` takes the dipole in $x$, $y$ and $z$ components, so only its result has to be converted.

$$
\overline{\overline{\mathbf{G}}}_ 0^{\mathrm{cart}}(\mathbf{r},\mathbf{r}_ j)
\thinspace\hat{\mathbf{e}}_ \alpha =
\frac{\mathbf{T}(\boldsymbol{\delta})\thinspace\mathbf{f}_ \alpha}{4\pi k_0^2}.
$$

#### When the source and the observation point are the same pigment

The decay rate of a pigment depends on the field it creates at its own position, $\mathbf{r}=\mathbf{r}_ j$. This case needs separate treatment. It does not occur in the maps (b, e), which leave out the points close to the donor pigments.

**Direct part.** The formula for a point dipole becomes infinite at zero distance, so `vacuum_3d.m` does not call `EdipField` here. It drops the infinite real part and keeps the finite imaginary part, which gives the spontaneous decay rate in vacuum. With $\mathbf{I}$ the $3\times3$ identity matrix,

$$
\overline{\overline{\mathbf{G}}}_ 0^{\mathrm{reg}}(\mathbf{r}_ j,\mathbf{r}_ j;\omega_{\mathrm{B}})
=\frac{\mathrm{i}k_0}{6\pi}\thinspace\mathbf{I}.
$$

**Scattered part.** The field scattered back to the pigment stays finite because the pigment is outside the sphere. The code calculates $\overline{\overline{\mathbf{G}}}_ {\mathrm{sc}}(\mathbf{r}_ j,\mathbf{r}_ j;\omega_{\mathrm{B}})$ in the same way as for two different points. The imaginary part of the scattered self Green tensor modifies the vacuum decay rate. We retain this correction in $\Gamma_{jj}$ and neglect the particle-induced site energy shift by setting $(\Delta H_{\mathrm{sc}})_{jj}=0$. This is a simplification of the model and has nothing to do with the infinite vacuum term.

#### Fields and interference contrast

The label $q=0$ stands for the direct field and $q=\mathrm{sc}$ for the scattered field. It is not related to the amplitude `q` in MieDipole. For each initial state, the code adds up the fields of all 18 donor pigments, each multiplied by its amplitude $c_{ej}$ including the sign.

$$
\mathbf{E}_ e^q(\mathbf{r}) =
\frac{\omega_{\mathrm{B}}^2}{\varepsilon_0 c^2}
\sum_{j\in\mathrm{D}}
\overline{\overline{\mathbf{G}}}_ q(\mathbf{r},\mathbf{r}_ j;\omega_{\mathrm{B}})
\cdot\boldsymbol{\mu}_ j\thinspace c_{ej},
\qquad q=0,\thinspace\mathrm{sc}.
$$

For the scattered field, the default solver first weights each donor pigment's spherical-wave amplitudes `p` and `q` by $c_{ej}$ and sums them over the 18 pigments. It then evaluates the combined field once at each map point. The optional scaled solver first calculates the Cartesian field from each pigment and then weights and sums these fields using the same $c_{ej}$. The two procedures are equivalent because the field depends linearly on the source dipoles. The background color in (b, e) shows the normalized interference contrast.

$$
\begin{aligned}
C_e(\mathbf{r})
&\equiv \frac{|\mathbf{E}_ e^0(\mathbf{r})+\mathbf{E}_ e^{\mathrm{sc}}(\mathbf{r})|^2}
{|\mathbf{E}_ e^0(\mathbf{r})|^2+|\mathbf{E}_ e^{\mathrm{sc}}(\mathbf{r})|^2}-1\\
&= \frac{2\thinspace\mathrm{Re}\negthinspace\left[\mathbf{E}_ e^{0\ast}(\mathbf{r})\cdot\mathbf{E}_ e^{\mathrm{sc}}(\mathbf{r})\right]}
{|\mathbf{E}_ e^0(\mathbf{r})|^2+|\mathbf{E}_ e^{\mathrm{sc}}(\mathbf{r})|^2}.
\end{aligned}
$$

Red means that the two fields reinforce each other (positive $C_e$). Blue means that they weaken each other (negative $C_e$). In `contrast.csv`, the columns `C_x` and `C_y` list $C_x(\mathbf{r})$ and $C_y(\mathbf{r})$. The donor pigments have the same colors as in (a, d), and white circles mark the acceptor pigments.

The map covers the $z=0$ plane with 181 × 141 points. We leave out points inside the sphere or within 0.2 nm of its surface, points within 0.6 nm of a donor pigment, and points where fields are negligibly weak. The dynamics in (c, f) do not use this map. They use the actual 3D positions of the pigments.

### (c, f) Acceptor-ring population

The curves show the probability of finding the excitation anywhere on the acceptor ring, summed over its 18 pigments.

$$
P_{\mathrm{A}}(t)=\sum_{i\in\mathrm{A}}\rho_{ii}(t).
$$

The dark curve shows **No nanoparticle** and the orange curve shows **Au@SiO₂**. The excitation can also be lost by decaying to the ground state. This loss is included in the curves, and we do not rescale them to compensate for it. $P_{\mathrm{A}}(t)$ is not a trapping yield, because the model contains no trap.

#### Lindblad equation

The model has 37 states: the ground state $|\mathrm{G}\rangle$ and 36 states with one excited pigment each. With $\hat{\sigma}_ i=|\mathrm{G}\rangle\langle i|$, the density matrix follows the master equation in Section 3.3.

$$
\begin{aligned}
\frac{\mathrm{d}\hat{\rho}}{\mathrm{d}t}
&=-\frac{\mathrm{i}}{\hbar}
\left[\hat{H}_ 0+\Delta\hat{H}_ {\mathrm{sc}},\hat{\rho}\right]\\
&\quad+\sum_{i,j=1}^{36}\Gamma_{ij}
\left(\hat{\sigma}_ j\hat{\rho}\hat{\sigma}_ i^\dagger
-\frac{1}{2}\left\lbrace\hat{\sigma}_ i^\dagger\hat{\sigma}_ j,\hat{\rho}\right\rbrace\right).
\end{aligned}
$$

$\hat{H}_ 0$ describes the rings in vacuum. It contains the site energies, the electrostatic couplings within each ring and the couplings between the rings, which account for the finite speed of light. All pigments have the same site energy, so the code leaves it out when it solves the dynamics. This does not change the populations.

The nanoparticle changes the couplings between pigments through the real part of the scattered Green tensor.

$$
(\Delta H_{\mathrm{sc}})_ {ij} =
-\frac{\omega_{\mathrm{B}}^2}{\varepsilon_0 c^2}
\boldsymbol{\mu}_ i\cdot\mathrm{Re}\thinspace
\overline{\overline{\mathbf{G}}}_ {\mathrm{sc}}(\mathbf{r}_ i,\mathbf{r}_ j;\omega_{\mathrm{B}})
\cdot\boldsymbol{\mu}_ j,\qquad i\ne j.
$$

The diagonal terms $(\Delta H_{\mathrm{sc}})_ {ii}$ are set to zero, as explained above. The decay rates depend on the imaginary part of the **total** Green tensor, direct plus scattered. The diagonal terms $\Gamma_{ii}$ describe the decay of single pigments, and the other terms describe collective decay.

$$
\Gamma_{ij} =
\frac{2\omega_{\mathrm{B}}^2}{\hbar\varepsilon_0 c^2}
\boldsymbol{\mu}_ i\cdot\mathrm{Im}\thinspace
\overline{\overline{\mathbf{G}}}(\mathbf{r}_ i,\mathbf{r}_ j;\omega_{\mathrm{B}})
\cdot\boldsymbol{\mu}_ j.
$$

For the curves without the nanoparticle, we set the scattered part to zero. The pigments can still decay in vacuum, both individually and collectively. The calculations with and without the nanoparticle leave out vibrations, static disorder, pure dephasing and trapping.

#### Two ways to solve the dynamics

We start from a pure donor bright state. Every decay event takes the system to the ground state $|\mathrm{G}\rangle$, and there is no re-excitation. The excited-state block of the density matrix therefore remains an unnormalized outer product of the 36 amplitudes in $\mathbf{a}(t)$, with $\rho_{ij}(t)=a_i(t)a_j^\ast(t)$. The sum of the 36 excited-state populations falls below 1 as the excitation is lost. With $H_0$, $\Delta H_{\mathrm{sc}}$ and $\Gamma$ written as 36 × 36 matrices, the code solves

$$
\frac{\mathrm{d}\mathbf{a}}{\mathrm{d}t}
=\left[-\frac{\mathrm{i}}{\hbar}(H_0+\Delta H_{\mathrm{sc}})-\frac{\Gamma}{2}\right]\mathbf{a},
\qquad P_{\mathrm{A}}(t)=\sum_{i\in\mathrm{A}}|a_i(t)|^2.
$$

The plotted curves come from this equation. As a check, the code also solves the full Lindblad equation for all 37 states with `ode113`, using the same initial state and the same matrices. It compares the donor, acceptor and ground-state populations at 10,001 times, and every element of the density matrix at 2 and 20 ps. All differences must be smaller than $10^{-8}$, otherwise the run stops with an error.

## MATLAB results for the default parameters

| Initial state | Environment | Mean $P_{\mathrm{A}}(t)$ over 0–20 ps | $P_{\mathrm{A}}(20\thinspace\mathrm{ps})$ |
|---|---|---:|---:|
| $x$ | No nanoparticle | 0.06415328 | 0.18721546 |
| $x$ | Au@SiO₂ | 0.40569746 | 0.89764358 |
| $y$ | No nanoparticle | 0.01510675 | 0.04502258 |
| $y$ | Au@SiO₂ | 0.00081277 | 0.00235188 |

The coupling between bright states with the same polarization on the two rings is

$$
J_{ee}=\langle B_e^{\mathrm{A}}|\hat{H}_ 0+\Delta\hat{H}_ {\mathrm{sc}}|B_e^{\mathrm{D}}\rangle
=J_{ee}^{0}+J_{ee}^{\mathrm{sc}}.
$$

The nanoparticle increases $|J_{xx}|$ from 14.74 to 44.48 µeV and reduces $|J_{yy}|$ from 7.04 to 1.60 µeV. The couplings with the nanoparticle, including their signs, are given below. Rows are the acceptor polarization and columns are the donor polarization.

$$
\begin{pmatrix}
J_{xx} & J_{xy}\\
J_{yx} & J_{yy}
\end{pmatrix}
=\begin{pmatrix}
-44.47769 & 0.62817\\
0.62441 & 1.59539
\end{pmatrix}\thinspace\mu\mathrm{eV}.
$$

These four numbers help to explain the curves. The dynamics themselves use all 36 pigments, including the couplings between $x$ and $y$ and the full collective decay.

**How many spherical waves are needed.** The Mie series describes the field scattered by the nanoparticle. By default, `reproduce` uses the original MieDipole functions through **order 54** for both the dynamics and the maps. For this geometry, we compared each tested order with an order-160 calculation using the `functions/scaled_mie` solver included in this repository.

- **Couplings and populations.** At order 40, the maximum absolute difference was $5.64\times10^{-7}$ µeV across the four signed couplings above and $3.50\times10^{-9}$ in $P_{\mathrm{A}}(t)$ across both initial states and all 10,001 times from 0 to 20 ps.
- **Interference contrast maps.** The maps need higher orders because some grid points lie closer to the sphere than the pigments do. Across both maps, the maximum absolute difference in $C_e(\mathbf{r})$ was below $10^{-4}$ at order 53 and approximately $5.88\times10^{-5}$ at order 54.

Order 54 is also the highest order that the original MieDipole code can reach here. At order 55, a number inside it becomes too large for double precision. See [VALIDATION.md](VALIDATION.md#why-order-55-fails) for the reason. If you change the wavelength, the nanoparticle or the pigment positions, check again how many orders you need.

### Going beyond order 54

The folder [functions/scaled_mie](functions/scaled_mie) contains separate code for the scattered field that also works at higher orders. For this geometry, scaling the radial functions keeps the intermediate values within the range of double precision. It does not change any MieDipole files, and `reproduce` does not use it unless you switch it on.

To switch it on, make two changes in `reproduce.m`.

1. Directly below the line `addpath(upstream,'-begin')`, add this line.

   ```matlab
   addpath(fullfile(root,'functions','scaled_mie'),'-begin')
   ```

2. Change `L = 54;` to the order you want, for example `L = 160;`.

Then run `reproduce` as before. To go back, undo the two changes. You do not need to replace any files. The new folder has its own `lee_sources.m` and `lee_receive.m`, which are used in the same way as the two files in `functions/`, and the added line tells MATLAB to use them instead. MieDipole is still needed, because it calculates the direct field.

For the default parameters, order 160 gives the same couplings and populations as above, to all digits shown. Compared with the default order-54 calculation, the maximum absolute change in $C_e(\mathbf{r})$ is approximately $5.88\times10^{-5}$. Higher orders become more important when pigments or map points are closer to the surface of the sphere. The tests of this code are described in [VALIDATION.md](VALIDATION.md#tests-of-the-code-in-scaled_mie).

## Output files

- `B850_aligned_MATLAB.png`, `.pdf` and `.svg` all show the same six panels. The PNG is 5100 × 2580 pixels.
- `summary.json` lists the input parameters, the MieDipole version, the couplings, the mean and final populations, and the differences between the two ways of solving the dynamics.
- `sites.csv` lists the pigment positions, dipole directions and bright-state amplitudes. `contrast.csv` contains the interference contrast maps. `populations.csv` contains the populations over time from both ways of solving the dynamics. Pigments are numbered from 1 and time is in ps.
- `results.mat` contains the full data in five variables.

| Variable | Contents |
|---|---|
| `m` | The model: pigments, bright states, frequency and gold permittivity |
| `R` | Green tensors in m⁻¹, Hamiltonians in eV and decay matrices in fs⁻¹. Each pair of pigments takes up a 3 × 3 block of the Green tensor, in the order $x$, $y$, $z$ |
| `F` | Complex fields in V/m and the interference contrast |
| `D` | The dynamics. The dimensions of `D.wave` and `D.lindblad` are time, population (acceptor, donor, ground state), initial state ($x$, $y$) and environment (vacuum, nanoparticle) |
| `rev` | The MieDipole version |

## Attribution and sources

- Please cite Ming-Wei Lee and Liang-Yan Hsu, [Controllable Frequency Dependence of Resonance Energy Transfer Coupled with Localized Surface Plasmon Polaritons](https://doi.org/10.1021/acs.jpclett.0c01989), *J. Phys. Chem. Lett.* **11**, 6796–6804 (2020), as requested by the [MieDipole repository](https://github.com/CoFFeeSooDa/MieDipole). The rest of the code here, including the ring geometry, the dynamics and the figure, is separate from MieDipole.
- The ring geometry comes from [PDB 1KZU](https://www.rcsb.org/structure/1KZU) and [Prince et al. (1997)](https://doi.org/10.1006/jmbi.1997.0966). See [wwPDB data usage](https://www.wwpdb.org/about/usage-policies). The placement of the rings and the size of the nanoparticle are our choices for the model.
- The pigment parameters come from [Kunsel et al. (2019)](https://doi.org/10.1021/acs.jpcb.8b10176). We use only the B850 pigments.
- The optical data for gold come from [Johnson and Christy (1972)](https://doi.org/10.1103/PhysRevB.6.4370), through this [Au optical data table](https://github.com/polyanskiy/refractiveindex.info-database/blob/main/database/data/main/Au/nk/Johnson.yml). Its CC0 notice is kept in the file.
- For the weak-coupling theory, see [Chuang and Hsu (2024)](https://doi.org/10.1063/5.0192704).
