%% run_clean_reproduction.m
% Reproducible replay with frozen inputs and an externally referenced original drone TIFF directory.
% Does NOT rerun interactive registration A11; station TIFFs are unnecessary.
% Set PS149_TIFF_DIR to the existing original TIFF folder; no TIFF duplication.
% Each processing script invokes CLEAR; recompute the root on every RUN.
run(fullfile(fileparts(mfilename('fullpath')),'preflight_inputs.m'));
run(fullfile(fileparts(mfilename('fullpath')),'scripts','A06_final_drone_colocation.m'));
run(fullfile(fileparts(mfilename('fullpath')),'scripts','A07_import_drone_classifications.m'));
run(fullfile(fileparts(mfilename('fullpath')),'scripts','A08_plot_colocated_optical_classes.m'));
run(fullfile(fileparts(mfilename('fullpath')),'scripts','A09_export_RGB_classification_10cm.m'));
run(fullfile(fileparts(mfilename('fullpath')),'scripts','A10_validate_publication_dataset_10cm.m'));
run(fullfile(fileparts(mfilename('fullpath')),'scripts','A12_add_sampling_sites_to_10cm_netcdf.m'));
run(fullfile(fileparts(mfilename('fullpath')),'scripts','A13_plot_sampling_sites_10cm.m'));

%% Remove intermediate A09 NetCDF files after successful reproduction
% A09 files are temporary. Final A12 NetCDFs contain the same
% RGB/classification rasters plus sampling-site coordinates.
% Delete intermediate files only after all checks pass.

repoDir = fileparts(mfilename('fullpath'));

IDs = [11 12 13 21 22 23 24 31 32 33 34];

a09Dir = fullfile(repoDir,'output','A09_netcdf_10cm');
a12Dir = fullfile(repoDir,'output','A12_netcdf_with_sites');
auditFile = fullfile(repoDir,'output', ...
    'A10_publication_audit_10cm','A10_10cm_validation.csv');

%% Check A10 audit

assert(isfile(auditFile), ...
    'A10 audit missing. Intermediate files will not be deleted.');

audit = readtable(auditFile);

assert(height(audit)==numel(IDs) && ...
    isequal(sort(audit.Survey(:)),sort(IDs(:))) && ...
    all(string(audit.Status)=="PASS") && ...
    all(audit.ClassPixelErrors==0), ...
    'A10 validation incomplete or failed. Cleanup cancelled.');

%% Check all final NetCDFs before deleting anything

intermediateFiles = cell(numel(IDs),1);

requiredVars = ["red","green","blue","class","x","y", ...
    "source_to_floe_H","site_name","site_x","site_y", ...
    "station_map_to_floe_H"];

for k = 1:numel(IDs)

    id = IDs(k);

    intermediateFiles{k} = fullfile(a09Dir,sprintf( ...
        'PS149_survey_%d_RGB_classification_10cm.nc',id));

    finalFile = fullfile(a12Dir,sprintf( ...
        'PS149_survey_%d_RGB_classification_sites_10cm.nc',id));

    assert(isfile(intermediateFiles{k}), ...
        'Missing A09 intermediate for survey %d. Cleanup cancelled.',id);

    assert(isfile(finalFile), ...
        'Missing A12 final file for survey %d. Cleanup cancelled.',id);

    info09 = ncinfo(intermediateFiles{k});
    info12 = ncinfo(finalFile);

    names12 = string({info12.Variables.Name});

    assert(all(ismember(requiredVars,names12)), ...
        'Incomplete A12 NetCDF for survey %d. Cleanup cancelled.',id);

    assert(double(ncreadatt(finalFile,'/','survey_id'))==id, ...
        'Survey ID mismatch in final NetCDF %d.',id);

    % A12 must retain the original raster dimensions and data types.
    for name = ["red","green","blue","class"]

        v09 = info09.Variables(strcmp( ...
            {info09.Variables.Name},char(name)));

        v12 = info12.Variables(strcmp( ...
            {info12.Variables.Name},char(name)));

        assert(isscalar(v09) && isscalar(v12) && ...
            isequal(v09.Size,v12.Size) && ...
            strcmp(v09.Datatype,v12.Datatype), ...
            'Raster metadata mismatch for survey %d, variable %s.', ...
            id,char(name));

    end

    % Confirm identical recorded class statistics.
    count09 = ncreadatt(intermediateFiles{k},'/', ...
        'class_counts_0_to_5_10cm');

    count12 = ncreadatt(finalFile,'/', ...
        'class_counts_0_to_5_10cm');

    assert(isequal(count09,count12), ...
        'Class-count metadata mismatch for survey %d.',id);

end

%% All checks passed: delete only known A09 intermediate files

fprintf('\nA10 and final A12 checks passed for all 11 surveys.\n');

for k = 1:numel(IDs)

    delete(intermediateFiles{k});

    fprintf('Removed intermediate A09 NetCDF: survey %d\n',IDs(k));

end

fprintf('\nCLEAN REPRODUCTION COMPLETED.\n');
fprintf('Final NetCDFs: output/A12_netcdf_with_sites/\n');
fprintf('A10 validation: output/A10_publication_audit_10cm/\n');
fprintf('Intermediate A09 NetCDFs removed.\n');

