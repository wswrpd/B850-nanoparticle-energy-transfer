function m = prepare_model(inputDir)
% Units are nm for stored positions, eV for H and fs for time.
% Convert to SI inside each electrodynamic contraction.

% This step defines the molecule-only reference states for both curves.
% The particle modifies subsequent dynamics. It does not change the
% choice of initial donor eigenvector in this model.
[r,u,p] = build_rings(inputDir);
m.r = r; m.u = u; m.p = p;
m.hbar = 0.6582119569;  % eV fs
m.eps0 = 8.8541878128e-12;
m.eV = 1.602176634e-19; % joule per eV
% One debye is 1e-21/c coulomb meters when c is in m/s.
% The physical transition dipole of site j is m.mu times u(j,:).
m.mu = p.dipole_debye*1e-21/299792458;

% 1. Build the two isolated-ring Hamiltonians. Use zero for the common
% diagonal energy here. A scalar offset changes no isolated eigenvectors.
% site_response later fills the two inter-ring blocks using retarded G0.
H = zeros(36);
for ring = 1:2
    ids = (ring-1)*18+(1:18);
    for i = ids
        % Visit each unordered pair once. In this loop e is a unit vector
        % along the site separation. Its meaning is local to the dipole sum.
        % The angular factor is u_i.u_j - 3(u_i.e)(u_j.e). Multiplication
        % by mu^2/(4*pi*eps0*d^3) gives joules, then divide by joules/eV.
        for j = ids(ids>i)
            v = (r(i,:)-r(j,:))*1e-9;
            d = norm(v); e = v/d;
            angular = dot(u(i,:),u(j,:))-3*dot(u(i,:),e)*dot(u(j,:),e);
            H(i,j) = angular*m.mu^2/(4*pi*m.eps0*d^3*m.eV);
            H(j,i) = H(i,j);
        end
    end

    % 2. Find the optically bright pair separately on each ring.
    % Columns of V are isolated-ring eigenstates. Sum site amplitudes
    % coherently for each direction FIRST, then square and sum over x,y,z.
    [V,E] = eig(H(ids,ids),'vector');
    [E,sortid] = sort(E); V = V(:,sortid);
    % Row b of V.'*u(ids,:) is sum_j V(j,b)*u_j, the vector transition
    % dipole of eigenstate b in units of one pigment dipole. Squaring
    % those three Cartesian components and summing along dimension 2
    % gives its squared length. Squaring each site first would discard
    % the relative signs responsible for bright and dark states.
    strength = sum((V.'*u(ids,:)).^2,2);
    [~,order] = sort(strength,'descend');
    % Choose the two largest strengths, then order their indices by
    % energy. The specified ring orientations make this order x then y.
    % The assertion below tests the directions, including z components.
    b = sort(order(1:2)); B = V(:,b);
    % Fix arbitrary eigenvector signs, without mixing the two eigenvectors.
    % A real eigenvector and its negative describe the same state.
    % Choose the signs so the x and y projections are positive on their
    % respective axes. This convention fixes the colors and signed J's.
    B = B.*sign(diag(B.'*u(ids,1:2))).';
    D = B.'*u(ids,:);
    assert(max(abs(D./vecnorm(D,2,2)-eye(2,3)),[],'all')<1e-6, ...
        'Isolated bright dipoles are not aligned. Check ring azimuths.')
    if ring==1
        % m.D(j,1) = c_xj and m.D(j,2) = c_yj on sites 1:18.
        % These 18 x 2 coefficients enter both dynamics and field_maps.
        m.D = B;
        % A common site energy only changes a global phase. Restore it
        % when selecting the frequency at which G and Au are evaluated.
        % E(b) are energy shifts in eV. Weight them by transition
        % strength and add the common site energy converted from cm^-1.
        % m.E = hbar*omega_B is shared by both polarizations.
        m.E = p.site_energy_cm_inv*1.2398419843320026e-4 + ...
              dot(E(b),strength(b))/sum(strength(b));
    else
        m.A = B; % used for channel analysis, not a reduction of the 36 sites
    end
end
m.Hring = H;

% 3. Use hbar*c in eV m to convert the bright energy into k0 in 1/m.
% The wavelength used for the Au lookup is the vacuum wavelength in nm.
m.k = m.E/(197.3269804e-9);
m.lambda_nm = 2*pi*1e9/m.k;

% Each optical data row contains wavelength in micrometers, n and kappa.
% Interpolate n and kappa separately before taking (n + i*kappa)^2.
% This gives the bulk relative permittivity with positive absorption for
% the exp(-i*omega*t) convention. No size correction is applied.
raw = fileread(fullfile(inputDir,'Au_Johnson_Christy.yml'));
data = regexp(raw,'(?m)^[ \t]+(\d+\.\d+)[ \t]+([\d.]+)[ \t]+([\d.]+)[ \t]*\r?$','tokens');
data = str2double(vertcat(data{:}));
nk = interp1(1000*data(:,1),data(:,2:3),m.lambda_nm,'pchip',NaN);
m.epsAu = complex(nk(1),nk(2))^2;
assert(isfinite(m.epsAu) && imag(m.epsAu)>0,'Check the Au table and wavelength.')

% site_response contracts G with two unit directions. Supply both dipole
% magnitudes here. field_maps needs just one dipole for the emitted field.
m.pref = m.k^2*m.mu^2/(m.eps0*m.eV); % G [1/m] -> projected response [eV]
end
