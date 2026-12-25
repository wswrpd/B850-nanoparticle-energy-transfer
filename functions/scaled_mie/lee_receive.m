function G = lee_receive(S,target,~)
%LEE_RECEIVE Scaled version. Scattered field of the sources in S at one point.
% This is separate code. It does not call or change Lee's Mie code. It has
% the same name and use as functions/lee_receive.m. S must come from
% lee_sources.m in this folder. target is a 3 x 1 position in meters,
% relative to the sphere center. The third input of the original function
% (stored angular functions) is not needed here and is ignored.
%
% G is 3 x K, in x, y, z components and in 1/m. Column k is
%   sum_j G_sc(target,points(:,j)) * dipoles(:,j) * weights(j,k).
%
% The Mie series is a sum over the order l and the index m = -l..l. For a
% sphere, the sum over m can be done by hand with the addition theorem of
% spherical harmonics. It leaves only the Legendre polynomial P_l(c) and its
% derivatives, where c is the cosine of the angle between the source and the
% target as seen from the sphere center. The vectors below are in x, y, z
% components throughout, so no conversion of local directions is needed.

% 1. Radial functions at the target, scaled in the same way as the sources.
L = S.L; l = (1:L).';
r = norm(target); e = target/r;
assert(r>S.b,'The target must lie outside the sphere.')
[~,h,~,D] = scaled_radial(S.k*r,L);
h = h.*(S.b/r).^(l+1);
H = h/(S.k*r);

% 2. Legendre polynomials P and their first and second derivatives P1, P2.
% Row l is order l and column j is source j.
c = max(-1,min(1,e.'*S.er));
[P,P1,P2] = legendre_derivatives(c,L);

% 3. Sum over the order l. Electric-type waves have a radial and a
% tangential part at each end, magnetic-type waves only a tangential part.
el = (2*l+1).*S.alpha; ma = (2*l+1)./(l.*(l+1)).*S.beta;
rr = sum(el.*l.*(l+1).*H.*S.H.*P,1);           % radial at target, radial at source
rt = sum(el.*H.*S.h.*S.D.*P1,1);               % radial, tangential
tr = sum(el.*h.*D.*S.H.*P1,1);                 % tangential, radial
el = el./(l.*(l+1)).*h.*D.*S.h.*S.D;           % tangential, tangential
t1 = sum(el.*P1,1); t2 = sum(el.*P2,1);
ma = ma.*h.*S.h;
m1 = sum(ma.*P1,1); m2 = sum(ma.*P2,1);

% 4. Attach the directions. u is the tangential direction at the target that
% increases c, and v is the one at the source. d is the dipole of each source.
d = S.dipoles; es = S.er; E = repmat(e,1,size(es,2));
u = es-E.*c;  v = E-es.*c;  n = cross(E,es);
dr = sum(es.*d,1); dv = sum(v.*d,1); dn = sum(n.*d,1);
dt = d-es.*dr; dt = dt-E.*sum(E.*dt,1);        % remove both radial parts
g = E.*(rr.*dr+rt.*dv) + u.*(tr.*dr+t2.*dv) + dt.*t1 ...
    - n.*(m2.*dn) - cross(E,cross(es,d)).*m1;

G = 1i*S.k/(4*pi)*(g*S.weights);
end

function [P,P1,P2] = legendre_derivatives(c,L)
% Recurrences from order 0 up. The first row of each array is order 0 here
% and is removed at the end.
P = zeros(L+1,numel(c)); P1 = P; P2 = P;
P(1,:) = 1; P(2,:) = c; P1(2,:) = 1;
for l = 1:L-1
    P(l+2,:)  = ((2*l+1)*c.*P(l+1,:)-l*P(l,:))/(l+1);
    P1(l+2,:) = P1(l,:)+(2*l+1)*P(l+1,:);
    P2(l+2,:) = P2(l,:)+(2*l+1)*P1(l+1,:);
end
P(1,:) = []; P1(1,:) = []; P2(1,:) = [];
end
