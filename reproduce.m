function reproduce
%REPRODUCE Recompute the aligned B850 figure from the PDB and optical table.
% Run "reproduce" in the directory containing this file.
% First use downloads the pinned MieDipole Functions to a user cache.

% A guide to the calculation in Section 3.3:
%   m   pigment coordinates, transition axes and bright states (a,d)
%   R   vacuum and scattered Green tensors, H and collective decay
%   D   time-dependent populations from two propagation methods (c,f)
%   F   complex fields and interference contrast on the xy cut (b,e)
% The same m is used throughout. Changing the initial polarization
% selects another column of m.D while keeping the particle fixed.

% Resolve files relative to this entry point. onCleanup restores the
% user's MATLAB search path even if the computation stops at an error.
root = fileparts(mfilename('fullpath'));
oldPath = path;
restore = onCleanup(@() path(oldPath));
addpath(fullfile(root,'functions'),'-begin')

% Use the verified upstream solver. Check which file MATLAB will call
% so a different installation cannot silently supply a core routine.
[upstream,rev] = lee_dependency(root);
addpath(upstream,'-begin')
for f = {'TwoGR0','MieCoreShell','EdipField','VecTrans','SourCoeff','C2S'}
    assert(strcmpi(fileparts(which(f{1})),upstream),'Another file shadows %s.',f{1})
end
timer = tic;
out = fullfile(root,'output');
if ~isfolder(out), mkdir(out); end

% Read build_rings first for the physical orientation of each ring.
% prepare_model then diagonalizes each isolated ring to obtain c_ej.
% The common bright frequency sets both k0 and the optical constants.
fprintf('1/5  Reconstructing the two rings and the isolated bright states\n')
m = prepare_model(fullfile(root,'inputs'));
fprintf('lambda = %.9f nm, bulk Au permittivity = %.8f + %.8fi\n', ...
    m.lambda_nm,real(m.epsAu),imag(m.epsAu))
% This order is specific to the manuscript geometry. The original unscaled
% upstream radial functions lose numerical range at higher orders here.
L = 54;

% Follow one Green block from lee_sources to lee_receive for scattering,
% and through vacuum_3d for direct propagation. site_response combines
% these Cartesian blocks after projection onto all 36 pigment dipoles.
% The printed 2 x 2 matrix is a diagnostic projection in the bright basis.
fprintf('2/5  Computing the full 36 x 36 Cartesian Green blocks (Mie order %d)\n',L)
R = site_response(m,L);
fprintf('Bright couplings in micro-eV (rows A, columns D; x then y):\n')
disp(R.J)

% Use all pigments for the dynamics. dynamics compares a 36-component
% wavefunction with an independent 37-state density matrix calculation.
fprintf('3/5  Comparing wavefunction and full Lindblad dynamics\n')
D = dynamics(m,R);

% The maps show fields from the initial preparation. They do not use
% time-averaged populations. Both maps and time traces can therefore be
% computed independently once the geometry and frequency are known.
fprintf('4/5  Summing the two initial donor fields over the map\n')
F = field_maps(m,L);

% Save numerical arrays before drawing. To adjust the layout alone, load
% m, F and D from output/results.mat and call plot_panels with that folder.
write_results(out,m,R,D,F,rev)
fprintf('5/5  Rendering the six panels\n')
plot_panels(m,F,D,out)
fprintf('Finished in %.1f s. Results in %s\n',toc(timer),out)
end
