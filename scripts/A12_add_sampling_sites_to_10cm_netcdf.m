%% A12_add_sampling_sites_to_10cm_netcdf.m
% PS149 / CONTRASTS: add named sampling-site positions to the 10-cm RGB+
% classification NetCDFs, using manually verified A11 registrations.
%
% A11 registers a STATION THEMATIC MAP (EPSG:3413 projected metres) to the
% floe-relative x/y grid in the 10-cm A09 NetCDF. The TAB's UTM east/north
% are the corresponding projected map coordinates. DO NOT use the TAB's
% local x/y columns: those are offsets from Polarstern, not map coordinates.
%
% Adds ONLY four variables to copies of each original A09 NetCDF:
%   site_name                 [name_strlen, site]  string as NC_CHAR
%   site_x                    [site]               floe-relative metres
%   site_y                    [site]               floe-relative metres
%   station_map_to_floe_H     [matrix_row, matrix_column] 3 x 3
% Site names are preserved in original TAB order; points outside the
% orthomosaic's bounding rectangle are kept (they are still valid sites).
%
% Does NOT resample/alter RGB, class, x, y or source_to_floe_H.
% Input NetCDFs stay unchanged. Publication-ready copies go to output/A12_*.
% Prerequisite: completed and inspected A11 registrations for chosen IDs.
clear;

%% USER SETTINGS
scriptDir = fileparts(mfilename('fullpath'));
repoDir = fileparts(scriptDir);
tabFile = fullfile(repoDir,'input','xy_coord_PS149_CONTRASTS_expedition.tab');
ncDir = fullfile(repoDir,'output','A09_netcdf_10cm');
regDir = fullfile(repoDir,'input','station_registrations');
outDir = fullfile(repoDir,'output','A12_netcdf_with_sites');

surveyIDs = [11 12 13 21 22 23 24 31 32 33 34];
overwriteExisting = false;  % Set true ONLY after inspecting existing A12 output.

IDs    = [11 12 13 21 22 23 24 31 32 33 34];
Events = ["PS149_13-1" "PS149_21-1" "PS149_32-1" ...
          "PS149_16-1" "PS149_25-1" "PS149_36-1" "PS149_46-1" ...
          "PS149_18-1" "PS149_30-1" "PS149_41-1" "PS149_47-1"];
Labels = ["1a" "1b" "1c" "2a" "2b" "2c" "2d" "3a" "3b" "3c" "3d"];

assert(isfile(tabFile),'Missing sampling-site TAB: %s',tabFile);
assert(isfolder(ncDir),'Missing A09 NetCDF directory: %s',ncDir);
assert(isfolder(regDir),'Missing A11 registration directory: %s',regDir);
if ~isfolder(outDir), mkdir(outDir); end
T = readStationTab(tabFile);
Inventory = table('Size',[numel(surveyIDs) 6], ...
    'VariableTypes',{'double','string','double','double','double','string'}, ...
    'VariableNames',{'Survey','Station','Sites','InsideGrid','A11_RMSE_m','OutputFile'});

for i = 1:numel(surveyIDs)
    id = surveyIDs(i);
    q = find(IDs==id,1);
    assert(isscalar(q),'Unknown survey ID %d.',id);
    event = Events(q);
    label = Labels(q);

    % All rows for this event, including positions outside the drone image.
    s = T(T.Event==event,:);
    assert(~isempty(s),'No sampling sites for %s.',event);
    assert(all(strlength(strtrim(s.Team))>0), ...
        'A blank site name occurs for %s.',event);
    assert(all(isfinite(s.Easting) & isfinite(s.Northing)), ...
        'Missing projected source coordinates for %s.',event);
    nSites = height(s);

    % Registration must be the manually accepted result of A11.
    regFile = fullfile(regDir,sprintf('survey_%d_station_map_registration.mat',id));
    assert(isfile(regFile),'Missing A11 registration: %s',regFile);
    J = load(regFile,'reg');
    assert(isfield(J,'reg'),'A11 file does not contain struct reg: %s',regFile);
    reg = J.reg;
    assert(double(reg.surveyID)==id && strcmp(string(reg.event),event), ...
        'A11 survey/event does not match TAB for survey %d.',id);
    assert(strcmpi(string(reg.stationLabel),label), ...
        'A11 station label inconsistent for survey %d.',id);
    assert(isfield(reg,'sourceDatasetDOI') && ...
        strcmp(string(reg.sourceDatasetDOI),'10.1594/PANGAEA.992627'), ...
        'Unexpected source dataset in A11 registration.');
    H = double(reg.H_station_map_to_floe);
    assert(isequal(size(H),[3 3]) && all(isfinite(H(:))) && ...
        max(abs(H(3,:)-[0 0 1]))<1e-10 && abs(det(H(1:2,1:2)))>1e-12, ...
        'Invalid A11 station-map-to-floe transform for survey %d.',id);
    assert(isfield(reg,'RMSE_m') && isfinite(reg.RMSE_m), ...
        'Missing registration fit RMSE for survey %d.',id);

    expectedMapNames = unique(s.GeoTIFF(strlength(s.GeoTIFF)>0));
    assert(numel(expectedMapNames)==1 && ...
        strcmpi(string(reg.stationTiff),expectedMapNames), ...
        'A11 registration station GeoTIFF differs from TAB for survey %d.',id);

    % Transform EPSG:3413 map metres -> A09 floe-relative metres.
    src = [s.Easting.';s.Northing.';ones(1,nSites)];
    dest = H*src;
    siteX = dest(1,:).';
    siteY = dest(2,:).';
    assert(all(isfinite(siteX) & isfinite(siteY)), ...
        'Nonfinite transformed sites for survey %d.',id);

    % Identify the exact A09 file without guessing an unrelated file.
    ncFile = fullfile(ncDir,sprintf( ...
        'PS149_survey_%d_RGB_classification_10cm.nc',id));
    assert(isfile(ncFile),'Missing A09 10-cm file: %s',ncFile);
    ncInfo = ncinfo(ncFile);
    ncVars = string({ncInfo.Variables.Name});
    assert(all(ismember(["red","green","blue","class", ...
        "x","y","source_to_floe_H"],ncVars)), ...
        'A09 file is missing required variables: %s',ncFile);
    assert(double(ncreadatt(ncFile,'/','survey_id'))==id, ...
        'A09 NetCDF has a different survey ID.');
    assert(abs(double(ncreadatt(ncFile,'/','grid_spacing_m'))-0.1)<1e-10, ...
        'Expected 10-cm grid.');
    assert(~any(ismember(["site_name","site_x","site_y", ...
        "station_map_to_floe_H"],ncVars)), ...
        'Input A09 already has site variables; refusing to duplicate them.');

    x = double(ncread(ncFile,'x')); x=x(:);
    y = double(ncread(ncFile,'y')); y=y(:);
    inside = siteX>=min(x)-0.05 & siteX<=max(x)+0.05 & ...
             siteY>=min(y)-0.05 & siteY<=max(y)+0.05;
    fprintf('\nSurvey %d / %s / %s: %d sites, %d within NetCDF grid; A11 RMSE %.2f m\n', ...
        id,label,event,nSites,nnz(inside),double(reg.RMSE_m));
    if nnz(~inside)>0
        fprintf('  NOTE: %d sites lie outside the RGB raster bounding box; retained.\n', ...
            nnz(~inside));
    end
    if double(reg.RMSE_m)>3
        warning('A11 RMSE for survey %d is %.2f m; inspect fit/overlay before publication.', ...
            id,double(reg.RMSE_m));
    end

    dst = fullfile(outDir,sprintf( ...
        'PS149_survey_%d_RGB_classification_sites_10cm.nc',id));
    assert(overwriteExisting || ~isfile(dst), ...
        'Output exists; set overwriteExisting=true only after inspection: %s',dst);
    % Work on a copy: original A09 NetCDF is never modified, even on failure.
    partial = [dst '.partial'];
    assert(~isfile(partial),'Stale partial output: %s (inspect/remove it).',partial);
    [ok,msg] = copyfile(ncFile,partial);
    assert(ok,'Unable to copy NetCDF for safe editing: %s',msg);
    try
        % NC_CHAR, name length x number of sites. Pad shorter names with
        % spaces; site(i) corresponds to column i of this text variable.
        names = cellstr(s.Team);
        nameLen = max(cellfun(@numel,names));
        chars = repmat(' ',nameLen,nSites);
        for j=1:nSites
            chars(1:numel(names{j}),j) = names{j}(:);
        end
        nccreate(partial,'site_name','Dimensions', ...
            {'name_strlen',nameLen,'site',nSites},'Datatype','char');
        ncwrite(partial,'site_name',chars);
        nccreate(partial,'site_x','Dimensions',{'site',nSites}, ...
            'Datatype','double');
        nccreate(partial,'site_y','Dimensions',{'site',nSites}, ...
            'Datatype','double');
        ncwrite(partial,'site_x',siteX);
        ncwrite(partial,'site_y',siteY);
        nccreate(partial,'station_map_to_floe_H','Dimensions', ...
            {'matrix_row',3,'matrix_column',3},'Datatype','double');
        ncwrite(partial,'station_map_to_floe_H',H);

        ncwriteatt(partial,'site_name','long_name','Sampling site / team name from PANGAEA.992627');
        for nm={'site_x','site_y'}
            ncwriteatt(partial,nm{1},'units','m');
            ncwriteatt(partial,nm{1},'coordinate_system', ...
                'Same local floe-relative coordinate system as x/y raster axes');
        end
        ncwriteatt(partial,'station_map_to_floe_H','long_name', ...
            'A11 fitted similarity transform: station EPSG:3413 projected map to A09 floe coordinates');
        ncwriteatt(partial,'station_map_to_floe_H','application', ...
            '[site_x;site_y;1] = station_map_to_floe_H * [UTM_east;UTM_north;1]');
        ncwriteatt(partial,'/','sampling_sites_source_doi','10.1594/PANGAEA.992627');
        ncwriteatt(partial,'/','sampling_sites_source_event',char(event));
        ncwriteatt(partial,'/','sampling_sites_station_label',char(label));
        ncwriteatt(partial,'/','sampling_sites_source_tab', ...
            'xy_coord_PS149_CONTRASTS_expedition.tab');
        ncwriteatt(partial,'/','sampling_sites_source_map',char(reg.stationTiff));
        ncwriteatt(partial,'/','sampling_sites_source_coordinates', ...
            'UTM east [m], UTM north [m] from PANGAEA.992627, EPSG:3413');
        ncwriteatt(partial,'/','sampling_sites_transform_rmse_m',double(reg.RMSE_m));
        ncwriteatt(partial,'/','sampling_sites_count',int32(nSites));
        ncwriteatt(partial,'/','sampling_sites_within_grid_rectangle_count',int32(nnz(inside)));
        ncwriteatt(partial,'/','sampling_sites_outside_grid_note', ...
            'All TAB sites retained. Within-grid count is rectangular bounds only, not a valid RGB/class footprint test.');

        % Read-back validation for added variables and unchanged base raster
        % structure. Pixel arrays are not read/reprocessed unnecessarily.
        gotX = double(ncread(partial,'site_x'));
        gotY = double(ncread(partial,'site_y'));
        gotH = double(ncread(partial,'station_map_to_floe_H'));
        gotNames = char(ncread(partial,'site_name'));
        assert(isequal(gotX(:),siteX) && isequal(gotY(:),siteY), ...
            'Site coordinates failed NetCDF read-back.');
        assert(isequal(gotH,H),'A11 transform failed NetCDF read-back.');
        assert(isequal(size(gotNames),size(chars)) && isequal(gotNames,chars), ...
            'Site names failed NetCDF read-back.');
        assert(isequal(double(ncread(partial,'x')),x) && ...
               isequal(double(ncread(partial,'y')),y), ...
            'A09 raster x/y axes changed unexpectedly.');
        outInfo=ncinfo(partial);
        for nm={'red','green','blue','class'}
            a=ncInfo.Variables(strcmp({ncInfo.Variables.Name},nm{1}));
            b=outInfo.Variables(strcmp({outInfo.Variables.Name},nm{1}));
            assert(isequal(a.Size,b.Size) && strcmp(a.Datatype,b.Datatype), ...
                'Original A09 raster variable metadata changed: %s',nm{1});
        end
    catch ME
        if isfile(partial), delete(partial); end
        rethrow(ME);
    end

    if isfile(dst) && overwriteExisting, delete(dst); end
    [ok,msg]=movefile(partial,dst);
    assert(ok,'Cannot finalize A12 output: %s',msg);
    Inventory.Survey(i)=id;
    Inventory.Station(i)=label;
    Inventory.Sites(i)=nSites;
    Inventory.InsideGrid(i)=nnz(inside);
    Inventory.A11_RMSE_m(i)=double(reg.RMSE_m);
    Inventory.OutputFile(i)=string(dst);
    fprintf('  SAVED: %s\n',dst);
end

writetable(Inventory,fullfile(outDir,'A12_site_inventory.csv'));
fprintf('\nA12 finished: %d files. Original A09 NetCDFs were not modified.\n',height(Inventory));
disp(Inventory(:,{'Survey','Station','Sites','InsideGrid','A11_RMSE_m'}));

%% LOCAL FUNCTION
function T=readStationTab(path)
    fid=fopen(path,'r');
    assert(fid>0,'Cannot open TAB file: %s',path);
    clean=onCleanup(@()fclose(fid)); %#ok<NASGU>
    found=false;
    while ~feof(fid)
        line=fgetl(fid);
        if startsWith(line,['Event' char(9) 'Team' char(9)])
            found=true;
            break
        end
    end
    assert(found,'PANGAEA TAB data header not found.');
    C=textscan(fid,'%s%s%f%f%f%f%s%s','Delimiter','\t', ...
        'MultipleDelimsAsOne',false,'ReturnOnError',false);
    T=table(string(C{1}),string(C{2}),C{3},C{4},C{5},C{6}, ...
        string(C{7}),string(C{8}), ...
        'VariableNames',{'Event','Team','Easting','Northing','x','y','GeoTIFF','Comment'});
end
