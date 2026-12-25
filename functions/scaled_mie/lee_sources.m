function S = lee_sources(m,L,points,dipoles,weights)
%LEE_SOURCES Scaled version. Prepares the sources for Mie orders above 54.
% This is separate code. It does not call or change Lee's Mie code. It has
% the same name, inputs and use as functions/lee_sources.m, so MATLAB uses it
% instead when functions/scaled_mie is put first on the search path. Always
% use it together with lee_receive.m from this folder.
%
%   points    3 x N positions in meters, relative to the sphere center
%   dipoles   3 x N dipole directions in x, y, z components (no units)
%   weights   N x K. Column k gives the amplitudes of the N dipoles in
%             combination k
%
% Every Hankel function is stored with the factor (2l-1)!!/(k0*b)^(l+1)
% taken out, where b is the outer radius of the sphere. What remains is the
% scaled function times (b/r)^(l+1), which never overflows outside the sphere.
% The factor taken out here is already included in alpha and beta.

N = size(points,2);
assert(size(weights,1)==N && size(dipoles,2)==N)
b = 1e-9*m.p.outer_radius_nm;
a = 1e-9*m.p.core_radius_nm;
r = vecnorm(points);
assert(all(r>b),'All sources must lie outside the sphere.')

S.k = m.k; S.b = b; S.L = L;
S.dipoles = dipoles; S.weights = weights;
S.er = points./r;                      % unit vectors from the sphere center
[S.alpha,S.beta] = scaled_coreshell([1,m.p.silica_refractive_index,sqrt(m.epsAu)], ...
    m.k*[b a],L);

l = (1:L).';
S.h = complex(zeros(L,N)); S.D = S.h;
for j = 1:N
    [~,h,~,S.D(:,j)] = scaled_radial(m.k*r(j),L);
    S.h(:,j) = h.*(b/r(j)).^(l+1);
end
S.H = S.h./(m.k*r);                    % radial part of the electric-type wave
assert(all(isfinite([S.alpha;S.beta;S.h(:);S.D(:)])),'Nonfinite value at order %d.',L)
end
