function write_results(folder,m,R,D,F,rev)
% Preserve complex arrays, units and both independent time series.

% The MAT file preserves the full tensors, complex fields and model
% metadata. The CSV files expose selected observables for plotting.
% rev identifies the MieDipole source used to compute the fields.
save(fullfile(folder,'results.mat'),'m','R','D','F','rev','-v7')

% One row per pigment in the same order as H and Gamma. Coordinates are
% in nm. ux, uy, uz are unit-vector components. Dx and Dy are the donor
% eigenvectors c_xj and c_yj. Ax and Ay are acceptor basis vectors, not
% initial excitations. Zero padding places each basis on its own ring.
site = [(1:36).',m.r,m.u,[m.D;zeros(18,2)],[zeros(18,2);m.A]];
names = {'site','x_nm','y_nm','z_nm','ux','uy','uz','Dx','Dy','Ax','Ay'};
writetable(array2table(site,'VariableNames',names),fullfile(folder,'sites.csv'))

% Export time in ps. For example, particle_y_PA_wave means the acceptor
% population from wavefunction propagation, with the coated sphere and
% the donor y-bright initial state. The matching _lindblad column comes
% from the density matrix for the same physical preparation.
T = table(D.time_fs/1000,'VariableNames',{'time_ps'});
names = {'vacuum','particle'}; pol = 'xy'; obs = {'A','D','ground'};
means = zeros(2); endpoints = means;
for env = 1:2
    for j = 1:2
        % The first observable is P_A(t). Its time average is the integral
        % over [0,T] divided by T. trapz gives half weight to the endpoints.
        % The ratio is dimensionless, so fs and ps yield the same average.
        a = D.wave(:,1,j,env);
        means(j,env) = trapz(D.time_fs,a)/D.time_fs(end);
        endpoints(j,env) = a(end);
        for c = 1:3
            key = sprintf('%s_%c_P%s',names{env},pol(j),obs{c});
            T.([key '_wave']) = D.wave(:,c,j,env);
            T.([key '_lindblad']) = D.lindblad(:,c,j,env);
        end
    end
end
writetable(T,fullfile(folder,'populations.csv'))

% Flatten both contrast arrays and coordinate grids in the same order.
% For each row, C_x and C_y refer to the same observation point at z=0.
[X,Y] = meshgrid(F.x_nm,F.y_nm);
cx = F.contrast(:,:,1); cy = F.contrast(:,:,2);
writetable(table(X(:),Y(:),cx(:),cy(:),'VariableNames',{'x_nm','y_nm','C_x','C_y'}), ...
    fullfile(folder,'contrast.csv'))

% Keep the matrix conventions explicit. Couplings have acceptor rows and
% donor columns. Population summaries have polarization rows and environment
% columns. JSON stores the real and imaginary parts of epsilon_Au as a pair.
s = struct('matlab_release',version('-release'),'MieDipole_commit',rev, ...
    'Mie_order',R.order,'lambda_nm',m.lambda_nm,'Au_nk_squared',[real(m.epsAu) imag(m.epsAu)],...
    'parameters',m.p,'coupling_axes','rows acceptor x,y and columns donor x,y', ...
    'J0_micro_eV',R.J0,'Jsc_micro_eV',R.Jsc,'J_total_micro_eV',R.J, ...
    'population_axes','rows x,y and columns vacuum,particle','mean_PA',means,'end_PA',endpoints,...
    'max_population_error',D.max_population_error,'max_density_error_at_2_20ps',D.max_matrix_error,...
    'max_trace_error',D.max_trace_error,'relative_reciprocity_error',R.reciprocity);
% Close the file when this function returns, including on a write error.
fid = fopen(fullfile(folder,'summary.json'),'wt');
assert(fid>=0,'Cannot write summary.json.')
clean = onCleanup(@() fclose(fid));
fprintf(fid,'%s\n',jsonencode(s,'PrettyPrint',true));
end
