function R = site_response(m,L)
% Matrix blocks (3i-2:3i,3j-2:3j) give the full Cartesian Green tensor.
% Form three unit sources x,y,z at each site. Keep both orders of each
% source-receiver pair until reciprocity has been checked.

% Read this function in three stages:
%   1. G0 and Gsc are 108 x 108 spatial response matrices (1/m).
%   2. V0 and Vs are 36 x 36 complex dipole projections (eV).
%   3. Their real and imaginary parts enter H (eV) and Gamma (1/fs).
% All tensors are evaluated at the same bright-exciton frequency omega_*.

% 1. Translate lab points to the sphere origin. Transpose 36 rows into
% 36 columns and convert nm to m. This exterior solution requires every
% source and receiver to lie outside the silica surface.
x = (m.r-m.p.sphere_center_nm).'*1e-9;
assert(min(vecnorm(x))>m.p.outer_radius_nm*1e-9)

% Column j of U embeds the real unit Qy direction u_j in slots 3j-2:3j.
% U maps 36 site amplitudes to 108 Cartesian components. U.' projects the
% received vectors back onto the pigment axes. The common magnitude mu
% of a transition dipole is already accounted for in m.pref.
U = zeros(108,36);
for j = 1:36
    U(3*j-2:3*j,j) = m.u(j,:).';
end

% Probe each site three times, once along each Cartesian unit vector.
% For example, columns 4:6 refer to source site 2 with x,y,z inputs.
% eye(108) keeps all probes separate when lee_sources applies its weights.
eye3 = repmat(eye(3),1,36);
S = lee_sources(m,L,repelem(x,1,3),eye3,eye(108));
Gsc = complex(zeros(108)); G0 = Gsc;
for i = 1:36
    % One call returns the xyz responses at site i to all 108 probes.
    % The direct calculation below uses the same column layout. In that
    % inner loop j counts probes, so ceil(j/3) recovers the source site.
    rows = 3*i-2:3*i;
    Gsc(rows,:) = lee_receive(S,x(:,i));
    for j = 1:108
        G0(rows,j) = vacuum_3d(x(:,i),x(:,ceil(j/3)),eye3(:,j),m.k);
    end
end

% Reciprocity exchanges source and receiver and transposes the Cartesian
% block. For a complex reciprocal medium this is G = G.' (plain transpose).
% A conjugate transpose would reverse the sign of the imaginary part.
% Measure the residual before removing the small numerical asymmetry.
R.reciprocity = [norm(G0-G0.','fro')/norm(G0,'fro'),norm(Gsc-Gsc.','fro')/norm(Gsc,'fro')];
assert(all(R.reciprocity<1e-8),'Green tensor reciprocity failed.')
R.G0 = (G0+G0.')/2; R.Gsc = (Gsc+Gsc.')/2;

% 2. Project the tensor at both ends. In SI units, for q = 0 or sc,
%   Vq(i,j) = (omega_*^2 / (eps0*c^2)) mu_i^T Gq(r_i,r_j) mu_j.
% This is the field of source j dotted into the dipole of receiver i.
% Here mu_j = m.mu * u_j. m.pref = k0^2 * m.mu^2 / (eps0 * joule_per_eV)
% also converts the projected energy from joules to eV. For instance,
% Vs(19,1) uses Gsc(55:57,1:3) and projects it on u_19 and u_1.
V0 = m.pref*(U.'*R.G0*U);
Vs = m.pref*(U.'*R.Gsc*U);

% 3. The coherent interaction energy is -mu_i dot Re(E_j).
% Begin with two isolated electrostatic ring blocks in a frame where
% the common site energy is zero. Replacing only the off-block entries
% avoids counting the vacuum interaction inside each ring twice.
% Intraring H0 is electrostatic. Only the inter-ring block uses retarded G0.
R.H0 = m.Hring;
R.H0(19:36,1:18) = -real(V0(19:36,1:18));
R.H0(1:18,19:36) = R.H0(19:36,1:18).';

% The particle modifies BOTH intra-ring and inter-ring couplings:
%   (Delta H_sc)_ij = -Re Vs(i,j)   for i ~= j.
% Linear indices 1,38,75,... run down the diagonal of a 36 x 36 array.
% Setting these to zero omits particle-induced site energy shifts only.
R.deltaH = -real(Vs);
R.deltaH(1:37:end) = 0; % omit particle-induced site shifts

% For the exp(-i*omega*t) convention the dissipative part is
%   Gamma_ij = 2 Im[V0(i,j) + Vs(i,j)] / hbar.
% Keep the diagonal here. Gamma_ii describes individual decay and
% Gamma_ij for i ~= j couples decay on different sites. The wavefunction
% generator contains -Gamma/2, hence the factor of two in the rate.
% The vacuum control retains the entire Im G0, even within a ring.
R.Gamma0 = physical_rates(2*imag(V0)/m.hbar);
R.Gamma = physical_rates(2*imag(V0+Vs)/m.hbar);

% Project the inter-ring block onto the isolated bright doublets for
% interpretation. E.g. J(1,2) = <B_x^A|H|B_y^D> in micro-eV. dynamics
% uses the full 36-site H and Gamma, including all other excitons.
% Rows select the acceptor axis, columns the donor axis. Units: micro-eV.
R.J0 = 1e6*m.A.'*R.H0(19:36,1:18)*m.D;
R.Jsc = 1e6*m.A.'*R.deltaH(19:36,1:18)*m.D;
R.J = R.J0+R.Jsc;
R.order = L;
end

function G = physical_rates(G)
% Here G denotes the real rate matrix Gamma, not a Green tensor.
% A physical decay matrix is positive semidefinite. Individual off-diagonal
% entries may be negative. Check eigenvalues relative to the largest entry
% and reject appreciable negative modes before clipping roundoff near zero.
% Reconstruct in the same site basis used by the Hamiltonian.
G = (G+G.')/2;
[V,rates] = eig(G,'vector');
assert(min(rates)>-1e-9*max(abs(G(:))),'Nonphysical collective decay matrix.')
G = V*diag(max(0,rates))*V.';
G = (G+G.')/2;
end
