function [r,u,p] = build_rings(inputDir)
% Reconstruct PDB 1KZU from the asymmetric unit and REMARK 350.
% r(i,:) is an Mg center in nm. u(i,:) is the unit Qy direction NB -> ND.

% Positions, directions and the atomic envelope have different roles.
% Only Mg sites and the Qy axes enter the 36-state Hamiltonian. The larger
% set of atomic positions is used to check the particle clearance.

% 1. Read the model settings. r is in the laboratory frame. The sphere
% center is kept separately so the same geometry can be expressed later
% in the sphere-centered coordinates required by MieDipole.
p = jsondecode(fileread(fullfile(inputDir,'parameters.json')));
assert(strcmp(p.bright_state_basis,'aligned_eigenstates'),'Use the aligned B850 configuration.')
p.outer_radius_nm = p.core_radius_nm + p.shell_thickness_nm;
p.sphere_center_nm = reshape(p.sphere_center_nm,1,3);

% 2. Read the fixed-width PDB records. BIOMT gives three operations that
% generate the biological assembly from one asymmetric unit. For each
% operation, columns 1:3 hold a rotation and column 4 a translation.
lines = regexp(fileread(fullfile(inputDir,'1KZU.pdb')),'\r?\n','split');
ops = zeros(3,4,3);
xyz = zeros(numel(lines),3); count = 0;
sites = struct();
for k = 1:numel(lines)
    line = lines{k};
    if startsWith(line,'REMARK 350   BIOMT')
        b = sscanf(line,'REMARK 350 BIOMT%d %d %f %f %f %f');
        ops(b(1),:,b(2)) = b(3:6).';
    end
    % Keep blank or A alternate locations and skip water. Atom positions
    % enter the envelope before the narrower B850 selection below.
    if ~(startsWith(line,'ATOM  ') || startsWith(line,'HETATM')), continue; end
    if ~ismember(line(17),' A') || strcmp(line(18:20),'HOH'), continue; end
    count = count+1;
    xyz(count,:) = sscanf(line(31:54),'%f',3).'/10; % Angstrom -> nm
    % For 1KZU, residue 56 belongs to B800. Of the remaining BCL atoms,
    % store Mg and the two nitrogens that define the transition axis.
    % Chain ID plus residue number distinguishes different pigments.
    if strcmp(line(18:20),'BCL') && str2double(line(23:26))~=56
        atom = strtrim(line(13:16));
        if ismember(string(atom),["MG","NB","ND"])
            label = sprintf('%s%04d',line(22),str2double(line(23:26)));
            sites.(label).(atom) = xyz(count,:);
        end
    end
end

% 3. Fix the site order before replicating six B850 pigments three times.
% Rows of the eigenvector matrices and rows of sites.csv use this order.
names = sort(fieldnames(sites));
assert(numel(names)==6,'Expected six B850 sites in the 1KZU asymmetric unit.')
mg = zeros(18,3); axesQ = mg; envelope = zeros(3*count,3);
for op = 1:3
    % The PDB rotations are rounded. Project each onto an orthogonal matrix.
    [U,~,V] = svd(ops(:,1:3,op));
    R = U*V.'; shift = ops(:,4,op).'/10;
    assert(abs(det(R)-1)<1e-10 && rank(ops(:,1:3,op))==3)
    % PDB coordinates are stored here as rows. The column-vector rule
    % r_new = R*r_old + shift therefore becomes r_old*R.' + shift.
    % NB and ND translate together, so only the rotation acts on ND-NB.
    envelope((op-1)*count+(1:count),:) = xyz(1:count,:)*R.'+shift;
    for i = 1:6
        b = sites.(names{i});
        n = (op-1)*6+i;
        mg(n,:) = b.MG*R.' + shift;
        q = b.ND-b.NB;
        axesQ(n,:) = (q/norm(q))*R.';
    end
end

% 4. Set the origin at the Mg centroid, using the same origin for the
% atomic envelope. This does not flatten the ring. The two Mg heights
% in 1KZU are 18.167 and 18.200 angstrom. After centering, conversion
% to nm and the rotation below, each ring has nine sites at +0.00165 nm
% and nine at -0.00165 nm. The mean z is zero to numerical precision.
envelope = envelope-mean(mg,1);
mg = mg-mean(mg,1);
r = zeros(36,3); u = r; gap = Inf;
for ring = 1:2
    % The azimuths in parameters.json align the two bright eigenstates.
    % In column-vector order first rotate about z, then rotate by pi about
    % x to fix the ring face. Both operations act on the positions AND
    % dipole directions. prepare_model checks the resulting optical axes.
    phi = p.ring_azimuth_degrees(ring)*pi/180;
    R = diag([1 -1 -1])*[cos(phi) -sin(phi) 0;sin(phi) cos(phi) 0;0 0 1];
    % For d = 25 nm the centers are (-12.5,0,0) and (+12.5,0,0) nm.
    % Translation affects positions alone. The dipoles retain their z
    % components even when their collective bright dipole lies in xy.
    shift = [(ring-1.5)*p.ring_center_distance_nm 0 0];
    ids = (ring-1)*18+(1:18);
    r(ids,:) = mg*R.'+shift;
    u(ids,:) = axesQ*R.';
    gap = min(gap,min(vecnorm(envelope*R.'+shift-p.sphere_center_nm,2,2)));
end

% Subtract the coated radius and a 0.17 nm clearance allowance from the
% nearest atom-center distance. This is a geometric overlap check.
p.atom_clearance_nm = gap-p.outer_radius_nm-0.17;
assert(p.atom_clearance_nm>0,'Nanoparticle intersects the model atomic envelope.')
end
