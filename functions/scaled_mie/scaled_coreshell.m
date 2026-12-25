function [alpha,beta] = scaled_coreshell(n,x,L)
%SCALED_CORESHELL Scaled scattering factors of a coated sphere, orders 1 to L.
%   n = [outside, shell, core]   refractive indices, can be complex
%   x = [k0*outer_radius, k0*core_radius]
%
% alpha belongs to the electric-type waves and beta to the magnetic-type
% waves, as in Lee's MieCoreShell. The two versions are related by
%   alpha_Lee(l) = alpha(l) * z^(2l+2)/((2l-1)!!)^2,   z = n(1)*x(1).
% At order 55 alpha_Lee is already close to the smallest number that double
% precision can store. The scaled factor only falls slowly, about as 1/l.

l = (1:L).';
[~,~,D1core] = scaled_radial(n(3)*x(2),L);           % core side of core/shell
[ja,ha,D1a,D3a] = scaled_radial(n(2)*x(2),L);        % shell side of core/shell
[jb,hb,D1b,D3b] = scaled_radial(n(2)*x(1),L);        % shell side of shell/outside
[j0,h0,D10,D30] = scaled_radial(n(1)*x(1),L);        % outside

% In the shell the radial function is psi + t*xi. Below, s = t*xi/psi is the
% ratio of the outgoing wave to the regular wave at one boundary. Moving
% from the core/shell boundary to the shell/outside boundary multiplies s by
% this factor. It becomes small at high order, so nothing overflows.
move = (hb./jb).*(ja./ha).*(x(2)/x(1)).^(2*l+1);

out = zeros(L,2);
for type = 1:2
    % Matching the tangential fields keeps w*(logarithmic derivative)
    % continuous, with w = 1/n for electric and w = n for magnetic waves.
    if type==1, w = 1./n; else, w = n; end
    Q = D1core*w(3)/w(2);
    s = (D1a-Q)./(Q-D3a).*move;
    Q = (D1b+s.*D3b)./(1+s)*w(2)/w(1);
    s = (D10-Q)./(Q-D30);
    out(:,type) = s.*(j0./h0)./((2*l+1)*n(1)*x(1));
end
alpha = out(:,1); beta = out(:,2);
end
