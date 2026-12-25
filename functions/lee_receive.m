function G = lee_receive(S,target,angles)
% Each column is the scattered response to one prepared source.
% Convert from the sphere-centered spherical frame via Lee's VecTrans.

% target is a 3 x 1 point in meters relative to the sphere center.
% Every entry of S shares the same geometry, frequency and truncation.
% Only the prepared Source and Layer0 arrays differ between excitations.
% APos denotes an observation point, which can also be a donor site or
% a grid pixel. It need not be a physical acceptor pigment.
s = S{1};
s.APos.Cart = target;
s.APos.Sph = C2S(target);
s.ARad = SphBessel(s.k0*s.APos.Sph(1),s.nmax,1,'hankel1');

% At a fixed polar angle theta, the angular arrays can be reused. Even
% on the equatorial cut the azimuth phi varies. TwoGR0 builds its phase
% factors from APos.Sph(3) for this target on every call.
if nargin<3
    angles = NormTauPiP(s.nmax,s.APos.Sph(2),'normal');
end
s.ANAng = angles;

% G has three Cartesian rows and one column per input superposition.
% For site_response those columns come in triples: the responses to
% unit x, y and z dipoles at one source form the three columns of G_sc.
G = complex(zeros(3,numel(S)));
for j = 1:numel(S)
    s.Source = S{j}.Source;
    s.Layer0 = S{j}.Layer0;
    % With EdipS1 set to zero, out.G is the scattered part only.
    % It is in the local (r,theta,phi) frame at the RECEIVER, in 1/m.
    % Use out.G directly. The field and intensity outputs apply different
    % prefactors or normalizations, some of which require a direct field.
    out = TwoGR0(s);
    % 'S2C' applies T(theta_A,phi_A) defined in lee_sources. Together
    % the two endpoint rotations implement T_A * G_local * T_D.'.
    % The result can be added to vacuum_3d in laboratory x,y,z axes.
    G(:,j) = VecTrans(out.G,s.APos.Sph(2:3),'S2C');
end
end
