function D = dynamics(m,R)
% Solve the same physical problem by two routes, in this file only.
% Axis order in both arrays: time, observable [A,D,ground], polarization
% [x,y], environment [vacuum,particle]. No trace renormalization.

% Time is in fs internally. These 10001 output samples span 0 to 20 ps.
% The requested spacing is 2 fs. ode113 chooses its own internal steps.
t = (0:2:20000).';
D.time_fs = t;
D.wave = zeros(numel(t),3,2,2);
D.lindblad = D.wave;
D.max_population_error = zeros(2,2);
D.max_matrix_error = zeros(2,2);
D.max_trace_error = zeros(2,2);
names = {'vacuum','Au@SiO2'};
pol = 'xy';

% 1. Select the matrices once per environment. Here G is Gamma in 1/fs,
% not a Green tensor. H is in eV. Vacuum still includes radiative decay.
% Both initial polarizations see the same 36-site matrices.
for env = 1:2
    if env==1
        H = R.H0; G = R.Gamma0;
    else
        H = R.H0+R.deltaH; G = R.Gamma;
    end
    % No pump after t=0. With only downward jumps, any jumped trajectory
    % stays in |G>. The unnormalized no-jump amplitudes therefore give the
    % entire excited block, including its coherences, for this pure input.
    % Projecting the Lindblad equation onto the excited block removes the
    % jump term, whose output is entirely in the ground state. This leaves
    %   d rho_exc/dt = K*rho_exc + rho_exc*K',  K = -i*H/hbar - Gamma/2.
    % For rho_exc(0) = a(0)*a(0)', solving da/dt = K*a gives rho_exc = a*a'.
    % A jump within the excited manifold would invalidate this reduction.
    K = -1i*H/m.hbar-G/2;

    % 2. In the right eigenbasis each mode evolves as exp(lambda_n*t).
    % K can be non-Hermitian, so solve W*expansion = initial states rather
    % than assuming W' is the inverse. Both states start on sites 1:18.
    [W,lambda] = eig(K,'vector');
    expansion = W\[m.D;zeros(18,2)];
    for j = 1:2
        initial = [m.D(:,j);zeros(18,1)];
        % psi has 36 rows and one column per time. A column's squared norm
        % is the probability of still carrying the excitation. Normalizing
        % it would remove loss and change the observable in panels (c,f).
        psi = W*(exp(lambda*t.').*expansion(:,j));
        % P_A is the trace over orthogonal acceptor states. Sum their
        % probabilities, unlike the coherent field sum in field_maps.
        % The missing norm gives the probability in the ground state.
        PA = sum(abs(psi(19:36,:)).^2,1).';
        PD = sum(abs(psi(1:18,:)).^2,1).';
        wave = [PA,PD,1-PA-PD];
        D.wave(:,:,j,env) = wave;
        % The ODE receives only H, Gamma, times and the initial state.
        % It computes the ground population explicitly through the jump.
        [P,rho,traceError] = solve_density(H/m.hbar,G,t,initial);
        D.lindblad(:,:,j,env) = P;
        % Compare three populations at every output time. A second check
        % compares all matrix entries, including complex coherences, at two
        % times. There are no ground-excited coherences for this preparation.
        ep = max(abs(wave-P),[],'all');
        er = 0;
        for z = 1:2
            checks = [2000,20000]; idx = find(t==checks(z),1);
            expected = blkdiag(psi(:,idx)*psi(:,idx)',wave(idx,3));
            er = max(er,max(abs(expected-rho(:,:,z)),[],'all'));
        end
        D.max_population_error(j,env) = ep;
        D.max_matrix_error(j,env) = er;
        D.max_trace_error(j,env) = traceError;
        fprintf('%s %c: mean PA=%.10g, PA(20 ps)=%.10g, errors P %.2e, rho %.2e, trace %.2e\n',...
            names{env},pol(j),trapz(t,PA)/t(end),PA(end),ep,er,traceError)
        assert(all([ep er traceError]<1e-8),'Wavefunction/Lindblad comparison failed.')
    end
end
end

function [P,snap,drift] = solve_density(Omega,G,t,initial)
% Include the ground state in row/column 37. Use adaptive steps, returning
% only the requested 2 fs samples. Process blocks to bound memory.

% 3. Integrate the master equation directly, including |G> in slot 37.
% Omega = H/hbar and G = Gamma are both expressed in inverse fs. There is
% no coherent coupling to the ground state. The initial outer product
% uses a conjugate transpose. MATLAB stacks matrix columns in y.
Omega = blkdiag(Omega,0); G = blkdiag(G,0);
a = [initial;0]; y = reshape(complex(a*a'),[],1);
P = zeros(numel(t),3); drift = 0;
snap = complex(zeros(37,37,2));
options = odeset('RelTol',1e-10,'AbsTol',1e-14);
% Each block spans 1000 intervals. Its final state is the next block's
% initial condition, so the blocks share an endpoint.
for start = 1:1000:numel(t)-1
    ids = start:min(start+1000,numel(t));
    [~,Y] = ode113(@rhs,t(ids),y,options);
    assert(size(Y,1)==numel(ids),'Incomplete Lindblad integration.')
    y = Y(end,:).'; % plain transpose preserves phases
    % For a flattened 37 x 37 matrix, moving to the next diagonal entry
    % advances by 37+1 slots. The trace should stay at one even when
    % the excitation probability decreases.
    diagRho = Y(:,1:38:end);
    drift = max(drift,max(abs(sum(diagRho,2)-1)));
    P(ids,:) = real([sum(diagRho(:,19:36),2),sum(diagRho(:,1:18),2),diagRho(:,37)]);
    if t(ids(end))==2000, snap(:,:,1) = reshape(y,37,37); end
    if t(ids(end))==20000, snap(:,:,2) = reshape(y,37,37); end
end

    function derivative = rhs(~,flat)
        % sigma_j = |G><j|. The sum of recycling terms is
        % sum_ij Gamma_ij rho_ji |G><G|, including off-diagonal terms.
        % The commutator and anticommutator below act on all 37 states.
        % The last term restores probability to |G> at rate Tr(Gamma*rho).
        % Use rho.' to exchange i and j without complex conjugation.
        % Summing every pair retains the collective contribution to decay.
        rho = reshape(flat,37,37);
        d = -1i*(Omega*rho-rho*Omega)-(G*rho+rho*G)/2;
        d(37,37) = d(37,37)+sum(G.*rho.','all');
        derivative = d(:);
    end
end
