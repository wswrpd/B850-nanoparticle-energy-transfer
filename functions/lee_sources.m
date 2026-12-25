function S = lee_sources(m,L,points,dipoles,weights)
% Assemble unmodified MieDipole sources, with one column of weights for
% each desired excitation. Positions are relative to the sphere in meters.
% Fields are linear in the source. For maps we can coherently sum the
% 18 Lee source coefficients once, before visiting any observation point.

% Reading order: lee_sources -> lee_receive -> site_response or field_maps.
% points and dipoles are 3 x N Cartesian columns. weights is N x K.
% K is the number of independent responses to return at each receiver.
% For column k the desired scattered Green response is
%   sum_j G_sc(target,points(:,j)) * dipoles(:,j) * weights(j,k).
% Here dipoles contain dimensionless directions. The caller supplies the
% physical transition moment and electric-field prefactor exactly once.

% 1. Describe the interfaces from the exterior toward the center.
% Lee expects refractive indices and dimensionless vacuum size parameters
% k0*radius. The two radii are the outer silica surface and the Au surface.
% L truncates the sphere's Mie series. Each pigment remains a point dipole.
cfg = struct('nmax',L,'BC','coreshell','ModeName','wavelength','Dpstrength',1);
cfg.nr = [1,m.p.silica_refractive_index,sqrt(m.epsAu)]; % vacuum, shell, core
cfg.k0 = m.k;
cfg.rbc = 1e-9*[m.p.outer_radius_nm,m.p.core_radius_nm];
cfg.k0s = m.k*cfg.rbc;

% TwoGR0 normally includes the direct dipole field. Its default conversion
% uses a polar-angle difference with zero azimuthal rotation. In 3D the
% source-to-target and center-to-target directions can have different phi.
% Supplying a zero EdipS1 bypasses that branch. vacuum_3d handles G0 in
% its own basis, so the direct term will enter the final sum exactly once.
cfg.EdipS1 = zeros(3,1);  % ask TwoGR0 for scattering alone

% alpha and beta are the sphere's responses for each order n. Neither the
% source position nor the order's azimuthal index m changes these factors.
layer = MieCoreShell(cfg.nr,cfg.k0s,L);
assert(all(isfinite([layer.alpha,layer.beta])),'Nonfinite Mie coefficients at order %d.',L)
N = size(points,2);
assert(size(weights,1)==N && size(dipoles,2)==N);

% 2. Expand each input independently. Lee stores an L x (2L+1) array per
% family, with 2n+1 active entries at order n. Flatten both arrays in the
% same MATLAB column order so we can later combine sources by multiplication.
P = complex(zeros(L*(2*L+1),N)); Q = P;
for j = 1:N
    % C2S changes the coordinates of a POINT relative to the sphere:
    %   r = norm([x y z]), theta = acos(z/r), phi = atan2(y,x).
    % theta is measured down from +z. MATLAB cart2sph uses elevation instead.
    cfg.DPos.Cart = points(:,j);
    cfg.DPos.Sph = C2S(points(:,j));

    % VecTrans changes the COMPONENTS of a vector at that point. Define
    % T = [e_r e_theta e_phi] with Cartesian columns
    %   e_r     = [sin(theta)*cos(phi), sin(theta)*sin(phi),  cos(theta)]'
    %   e_theta = [cos(theta)*cos(phi), cos(theta)*sin(phi), -sin(theta)]'
    %   e_phi   = [-sin(phi),           cos(phi),             0         ]'.
    % VecTrans(...,'C2S') applies T.' to the Cartesian dipole. Using
    % C2S(dipole) here would give the angles of the dipole itself and lose
    % its projection on the local radial and tangential directions.
    cfg.DOri.Cart = dipoles(:,j);
    cfg.DOri.Sph = VecTrans(cfg.DOri.Cart,cfg.DPos.Sph(2:3),'C2S');

    % The outgoing radial functions depend on k0*r. Lee pairs the 'reversed'
    % source ordering of m with 'normal' at the receiver. SourCoeff includes
    % the azimuthal phase and projects the dipole onto the N and M waves.
    % The Green-only convention keeps the response in inverse meters.
    cfg.DRad = SphBessel(m.k*cfg.DPos.Sph(1),L,1,'hankel1');
    cfg.DNAng = NormTauPiP(L,cfg.DPos.Sph(2),'reversed');
    source = SourCoeff(cfg,"Green's function only");
    P(:,j) = source.p(:);
    Q(:,j) = source.q(:);
end

% 3. Combine amplitudes before forming intensities. With weights = eye(108)
% all Cartesian probes stay separate. With weights = m.D (18 x 2), each
% column represents a complete x- or y-bright donor preparation. The signs
% of c_ej matter because opposite dipoles can cancel.
P = P*weights; Q = Q*weights;
% TwoGR0 accepts cached source and layer data. For a superposition the
% positions in cfg no longer enter its evaluation once both are supplied.
S = cell(1,size(weights,2));
for j = 1:numel(S)
    % Undo the flattening. Multiplying by an L x 1 column broadcasts the
    % same Mie coefficient across all azimuthal entries of order n.
    % The resulting a and b are ready to contract with the receiver waves.
    % Lee's p,q are wave coefficients, distinct from the field label q=0,sc.
    cfg.Source.p = reshape(P(:,j),L,[]);
    cfg.Source.q = reshape(Q(:,j),L,[]);
    cfg.Layer0.a = cfg.Source.p.*layer.alpha(:);
    cfg.Layer0.b = cfg.Source.q.*layer.beta(:);
    S{j} = cfg;
end
end
