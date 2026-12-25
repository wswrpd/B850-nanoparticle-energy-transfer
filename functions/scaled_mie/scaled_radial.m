function [j,h,D1,D3] = scaled_radial(z,L)
%SCALED_RADIAL Scaled spherical Bessel and Hankel functions, orders 1 to L.
% At high order l and small argument z, j_l(z) becomes extremely small and
% h_l(z) extremely large. Both soon leave the range of double precision.
% We take out the factors that cause this and calculate only the rest:
%
%   j_l(z) = z^l/(2l+1)!!     * j(l)      j(l) is close to  1 at high order
%   h_l(z) = (2l-1)!!/z^(l+1) * h(l)      h(l) is close to -1i at high order
%
% Here h_l is the Hankel function of the first kind (outgoing wave for the
% time dependence exp(-i*omega*t)). z can be complex. All outputs are L x 1.
%
% D1 and D3 are the logarithmic derivatives psi'/psi and xi'/xi of the
% Riccati-Bessel functions psi = z*j_l(z) and xi = z*h_l(z). The factors
% taken out above cancel in these ratios, so they need no scaling.

% Power series of j_l(z) divided by its first term. Orders 0 to L+1.
l = (0:L+1).';
j = ones(L+2,1); term = j;
for n = 1:500
    term = term.*(-z^2/2)./(n*(2*l+2*n+1));
    j = j+term;
    if all(abs(term)<=eps*abs(j)), break, end
end

% The recurrence h_(l+1) = (2l+1)/z*h_l - h_(l-1), written for the scaled
% functions. h(n+1) holds order n. Going up in order is stable for h_l.
h = zeros(L+1,1);
h(1) = -1i*exp(1i*z);
h(2) = -(z+1i)*exp(1i*z);
for n = 1:L-1
    h(n+2) = h(n+1)-h(n)*z^2/((2*n+1)*(2*n-1));
end

l = (1:L).';
D1 = (l+1)/z-z*j(3:L+2)./((2*l+3).*j(2:L+1));
D3 = -l/z+z*h(1:L)./((2*l-1).*h(2:L+1));
j = j(2:L+1); h = h(2:L+1);
end
