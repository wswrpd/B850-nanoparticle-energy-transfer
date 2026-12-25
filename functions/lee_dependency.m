function [folder,rev] = lee_dependency(root)
% Keep the upstream solver outside the distributable tree. A local checkout
% is useful on machines without internet. The same file hashes apply to both.

% Return the absolute Functions directory and the exact upstream revision.
% Using a fixed commit keeps the field conventions and function signatures
% reproducible if the authors update their default branch.
rev = 'e4042dbfc0611960ffe1aa1d170499a32d240b3d';
% MIEDIPOLE_ROOT points to an extracted checkout containing Functions.
% A nonempty override selects local files directly, including offline.
% B850_MIE_CACHE instead chooses where automatic downloads are stored.
base = getenv('MIEDIPOLE_ROOT');
manifest = fullfile(root,'inputs','lee_sha256.txt');
if isempty(base)
    parent = getenv('B850_MIE_CACHE');
    if isempty(parent), parent = fullfile(prefdir,'B850_MieDipole'); end
    base = fullfile(parent,['MieDipole-' rev]);
    % Each revision has a separate directory. A cache hit skips network
    % access but still passes through the verification below.
    if ~isfolder(fullfile(base,'Functions'))
        if ~isfolder(parent), mkdir(parent); end
        % Extract into a temporary directory. The cleanup object owns only
        % this newly created directory. Existing installations are separate.
        work = tempname(parent);
        mkdir(work);
        clean = onCleanup(@() rmdir(work,'s'));
        address = ['https://codeload.github.com/CoFFeeSooDa/MieDipole/zip/' rev];
        fprintf('Downloading unmodified MieDipole from %s\n',address)
        try
            % MATLAB downloads a ZIP directly over HTTPS. Git is unnecessary.
            % Check the files before copying the Functions folder to the cache
            % and before reproduce adds the directory to the search path.
            websave(fullfile(work,'source.zip'),address,weboptions('Timeout',90));
            unzip(fullfile(work,'source.zip'),work);
            src = fullfile(work,['MieDipole-' rev],'Functions');
            validateFiles(src,manifest)
            if ~isfolder(base), mkdir(base); end
            movefile(src,fullfile(base,'Functions'));
        catch err
            error('B850:dependency',['Could not install MieDipole: %s\n' ...
                'Download %s separately. Set MIEDIPOLE_ROOT to the folder containing Functions.'],err.message,address)
        end
    end
end

% Apply the same checks to a manual installation and a cached download.
% A changed file triggers an error so the reader can inspect the checkout.
folder = fullfile(base,'Functions');
validateFiles(folder,manifest)
[ok,info] = fileattrib(folder);
assert(ok,'Cannot access the MieDipole Functions directory.')
folder = info.Name;
fprintf('Verified upstream MieDipole %s\n',rev)
end

function validateFiles(folder,manifest)
% Compare SHA-256 after normalizing CRLF checkouts to LF. Read raw bytes
% to avoid changes in non-ASCII comments on different operating systems.
lines = regexp(strtrim(fileread(manifest)),'\r?\n','split');
% The manifest has one expected digest and filename per upstream .m file.
% Check the count as well as each named file to catch extra MATLAB files.
items = dir(fullfile(folder,'*.m'));
assert(numel(items)==numel(lines),'Expected the pinned MieDipole Functions folder at %s.',folder)
for n = 1:numel(lines)
    parts = strsplit(lines{n});
    name = fullfile(folder,parts{2});
    fid = fopen(name,'rb');
    assert(fid>=0,'Missing upstream file %s.',name)
    bytes = fread(fid,Inf,'*uint8'); fclose(fid);
    % Discard only the CR byte of CRLF pairs in the in-memory buffer.
    % typecast preserves the underlying bits for the Java digest API.
    % Convert the result to two hexadecimal digits per byte for comparison.
    bytes(find(bytes(1:end-1)==13 & bytes(2:end)==10)) = [];
    md = java.security.MessageDigest.getInstance('SHA-256');
    md.update(typecast(bytes,'int8'));
    hex = reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]);
    assert(strcmpi(hex,parts{1}),'Unexpected MieDipole file %s. See README.',name)
end
end
