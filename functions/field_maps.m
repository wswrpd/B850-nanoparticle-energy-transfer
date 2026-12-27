function F = field_maps(m,L)
% Spatial maps from initial donor amplitudes, independent of propagation.
% Keep each weighted dipole signed. Squaring first would lose interference.

% These are frequency-domain fields at omega_B for two fixed source
% patterns. A pixel is an observation point, independent of any particular
% acceptor transition dipole. The plotted contrast is dimensionless.
F.x_nm = linspace(-18.5,18.5,181);
F.y_nm = linspace(-11,11,141);
[X,Y] = meshgrid(F.x_nm,F.y_nm);
p = m.p;

% Only the observation grid is restricted to z = 0. The source sites
% retain their PDB heights and all three components of their dipoles.
% Flatten X and Y in the same column order for pointwise evaluation.
T = [X(:),Y(:),zeros(numel(X),1)];
% Mask the particle and a 0.2 nm margin. Avoid sampling the divergent
% direct field near each point source by excluding a 0.6 nm neighborhood.
% These drawing masks do not affect any element of the site Hamiltonian.
use = vecnorm(T-p.sphere_center_nm,2,2)>p.outer_radius_nm+0.2;
for j = 1:18
    use = use & vecnorm(T-m.r(j,:),2,2)>0.6;
end
F.valid = reshape(use,size(X));

% Translate both sets of positions by the same sphere center, then
% convert nm to meters. The columns of m.D give signed source weights.
% lee_sources performs the sum over donors for each scattered field.
targets = (T-p.sphere_center_nm).'*1e-9;
sources = (m.r(1:18,:)-p.sphere_center_nm).'*1e-9;
dipoles = m.u(1:18,:).';
S = lee_sources(m,L,sources,dipoles,m.D);
% Every target in the equatorial plane has theta=pi/2. Reuse Lee's
% angular arrays across the grid. Radii and azimuths still vary per pixel.
equator = p.sphere_center_nm(3)==0;
if equator, angles = NormTauPiP(L,pi/2,'normal'); end

% Axes here are pixel, Cartesian component, preparation. A Green response
% has units 1/m. Multiply by k0^2*mu/eps0 to obtain the electric field
% in V/m. There is no receiver dipole in this expression.
E0 = complex(nan(numel(X),3,2)); Es = E0;
factor = m.k^2*m.mu/m.eps0;
ids = find(use); direct = complex(zeros(3,18));
for n = 1:numel(ids)
    id = ids(n);
    target = targets(:,id);
    if ~equator
        coord = C2S(target);
        angles = NormTauPiP(L,coord(2),'normal');
    end
    % For the direct term, column j gives G0(r,r_j)*u_j. Multiplication
    % by m.D sums over j for both polarizations in a single operation.
    % lee_receive returns the analogous two sums for Gsc. Both use xyz.
    for j = 1:18
        direct(:,j) = vacuum_3d(target,sources(:,j),dipoles(:,j),m.k);
    end
    E0(id,:,:) = reshape(factor*(direct*m.D),1,3,2);
    Es(id,:,:) = reshape(factor*lee_receive(S,target,angles),1,3,2);
    if mod(n,5000)==0, fprintf('Field grid %d / %d\n',n,numel(ids)); end
end
% Pixel-wise interference contrast. Sum over Cartesian components (axis 2)
% and retain the x and y preparations. A masked pixel is undefined, not zero.
% For each e, expand |E0+Esc|^2 and subtract the two separate intensities.
% The remainder is 2*Re(sum_a conj(E0_a)*Esc_a), with a = x,y,z.
% Dividing by the sum of intensities gives C_e(r) in [-1,1]. Red means
% reinforcement and blue means cancellation at the sampled point.
den = sum(abs(E0).^2+abs(Es).^2,2);
C = 2*real(sum(conj(E0).*Es,2))./den;
assert(all(isfinite(C(use,:,:)),'all'),'Nonfinite field on the exterior grid.')
% Avoid assigning a sign where the denominator is negligible relative
% to its maximum for that polarization. Restore [y,x] image indexing,
% keeping vector components in dimension 3 of the complex fields.
C(den<=1e-12*max(den,[],1,'omitnan')) = NaN;
F.contrast = reshape(C,[size(X),2]);
F.E0 = reshape(E0,[size(X),3,2]);
F.Esc = reshape(Es,[size(X),3,2]);
F.order = L;
end
