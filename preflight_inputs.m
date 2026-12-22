%% preflight_inputs.m — verify reusable metadata and externally referenced drone TIFFs
clear; clc;
repoDir=fileparts(mfilename('fullpath'));
ids=[11 12 13 21 22 23 24 31 32 33 34];
% Locate original PANGAEA drone orthomosaics.
% Priority: repository input -> environment variable -> Downloads.

tiffDir = fullfile(repoDir,'input','orthomosaics');

if ~isfile(fullfile(tiffDir,'11.tif'))
    tiffDir = getenv('PS149_TIFF_DIR');
end

if isempty(tiffDir) || ~isfile(fullfile(tiffDir,'11.tif'))
    userHome = getenv('USERPROFILE');

    if isempty(userHome)
        userHome = getenv('HOME');
    end

    candidate = fullfile(userHome,'Downloads', ...
        'PS149_IceStation_maps_allfiles');

    if isfile(fullfile(candidate,'11.tif'))
        tiffDir = candidate;
    end
end

assert(isfile(fullfile(tiffDir,'11.tif')), ...
    'Cannot locate drone TIFFs. Set PS149_TIFF_DIR.');

% Make the resolved location available to A06-A10.
setenv('PS149_TIFF_DIR',tiffDir);

fprintf('Source TIFF directory: %s\n',tiffDir);
missing=strings(0,1);
needed={fullfile(repoDir,'input','A06_final_transformations.mat'), ...
        fullfile(repoDir,'input','PS149_IceStation_maps.tab'), ...
        fullfile(repoDir,'input','xy_coord_PS149_CONTRASTS_expedition.tab')};
for j=1:numel(needed)
    if ~isfile(needed{j}),missing(end+1,1)=string(needed{j});end
end
for id=ids
    f={fullfile(tiffDir,sprintf('%d.tif',id)), ...
       fullfile(repoDir,'input','annotations',sprintf('%d_annotations.mat',id)), ...
       fullfile(repoDir,'input','station_registrations', ...
           sprintf('survey_%d_station_map_registration.mat',id))};
    for j=1:numel(f)
        if ~isfile(f{j}),missing(end+1,1)=string(f{j});end
    end
end
if ~isempty(missing)
    fprintf('CLEAN-RUN INPUTS MISSING (%d):\n',numel(missing));
    for j=1:numel(missing),fprintf('  %s\n',missing(j));end
    error('Preflight failed: missing original TIFF(s) or frozen input metadata.');
end
fprintf('PREFLIGHT PASS: 11 externally referenced drone TIFFs, 11 annotations, 11 frozen registrations, two TABs, A06 registry.\n');
