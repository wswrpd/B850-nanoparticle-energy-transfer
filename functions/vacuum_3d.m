function value = vacuum_3d(target,source,dipole,k)
% G0(target,source)*dipole in m^-1, in the laboratory Cartesian frame.
% Inputs are 3-by-1 SI columns. The source-to-target displacement and
% the sphere-to-target vector need not lie in the same meridian.

% Let O be the sphere center, D the source and A the receiver.
% The Mie waves use OD and OA. The vacuum solution is translationally
% invariant and depends on DA = OA - OD. Subtract Cartesian positions
% first. Subtracting their spherical angles would give a different frame.
% The position arguments are in meters and k = omega_*/c in 1/m.
% dipole is a dimensionless Cartesian direction or basis vector.
delta = target-source;
if all(delta==0)
    % Imaginary part of the regular vacuum self Green tensor. Its divergent
    % real part is excluded from the model. Scattering is evaluated separately.
    % For exp(-i*omega*t), Im G0(r,r) = k*I/(6*pi). This supplies the
    % finite vacuum spontaneous decay on the diagonal of Gamma. Never pass
    % r=0 to EdipField, whose inverse powers of distance are singular.
    value = (1i*k/(6*pi))*dipole;
else
    % Lee's EdipField uses a spherical basis centered on the source.
    % Rotate all three components using BOTH angles of the displacement.
    % The scattered term is independently converted to this same Cartesian
    % frame using the angles about the particle center (see lee_receive).
    local = C2S(delta);
    % EdipField expects the INPUT dipole in Cartesian components but
    % returns the OUTPUT in the basis of DA. Its first argument is the
    % vacuum refractive index. Lee's output here equals 4*pi*k^2 times
    % G0*dipole. Undo that factor to match the units of TwoGR0(...).G.
    % Use the two angles of DA here and the angles of OA in lee_receive.
    field = EdipField(1,k,local,dipole);
    value = VecTrans(field,local(2:3),'S2C')/(4*pi*k^2);
end
end
