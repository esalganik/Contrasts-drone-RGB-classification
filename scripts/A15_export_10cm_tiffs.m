
%% A15_export_10cm_tiffs.m
% Export RGB and palette-indexed classification TIFFs from final A12 NetCDFs.
%
% For each survey:
%   *_RGB.tif                 8-bit RGB image
%   *_classification.tif      8-bit class IDs with embedded color palette
%   Corresponding *.tfw       Local floe-relative positioning (metres)
%
% Optional:
%   Small PNG previews, for quick inspection only.
%
% IMPORTANT:
% - Reads only final A12 NetCDF files.
% - No interpolation, reclassification or transformation.
% - Preserves class IDs 0-5 exactly.
% - RGB and class rasters are always oriented together.
% - Does not modify NetCDF files.
% - World files use LOCAL coordinates, not a geographic CRS.

clearvars;

%% Settings

repoDir = fileparts(fileparts(mfilename('fullpath')));

inputDir = fullfile(repoDir,'output','A12_netcdf_with_sites');
outputDir = fullfile(repoDir,'output','A15_tiffs_10cm');

IDs = [11 12 13 21 22 23 24 31 32 33 34];

writeWorldFiles = true;
writePNGPreviews = false;  % Set true for small preview PNGs
previewMaxPixels = 1800;

if ~isfolder(outputDir)
    mkdir(outputDir);
end

%% Classification colormap
% Each palette row corresponds to one uint8 class ID.
%
% 0: NoData
% 1: Ice
% 2: Melt pond
% 3: Open water
% 4: Uncertain
% 5: Ship
%
% These colors are for display only.
% The TIFF stores the original numerical class IDs.

classColors = [
      0   0   0;    % 0 NoData: black
    235 235 220;    % 1 Ice: light ivory
     45 185 235;    % 2 Melt pond: cyan
     20  55 135;    % 3 Open water: dark blue
    245 175  45;    % 4 Uncertain: orange
    220  55 115     % 5 Ship: magenta
];

% Full 256-entry palette for uint8 indexed TIFF.
% Class 0 maps to row 1, class 1 to row 2, etc.
map = zeros(256,3);
map(1:6,:) = double(classColors)/255;

%% Export

for id = IDs

    fprintf('\n========== Survey %d ==========\n',id);

    ncFile = fullfile(inputDir, ...
        sprintf('PS149_survey_%d_RGB_classification_sites_10cm.nc',id));

    assert(isfile(ncFile), ...
        'Missing input NetCDF: %s',ncFile);

    base = sprintf('PS149_survey_%d_10cm',id);

    rgbFile = fullfile(outputDir,[base '_RGB.tif']);
    classFile = fullfile(outputDir,[base '_classification.tif']);

    %% Coordinates

    x = double(ncread(ncFile,'x'));
    y = double(ncread(ncFile,'y'));

    x = x(:);
    y = y(:);

    nRows = numel(y);
    nCols = numel(x);

    assert(nRows > 1 && nCols > 1, ...
        'Invalid coordinate vectors: survey %d',id);

    assert(all(isfinite(x)) && all(isfinite(y)), ...
        'Nonfinite coordinates: survey %d',id);

    % Use consistent display orientation:
    % columns increase in x, rows decrease in y.
    flipX = x(1) > x(end);
    flipY = y(1) < y(end);

    if flipX
        x = flipud(x);
    end

    if flipY
        y = flipud(y);
    end

    dx = median(diff(x));
    dy = median(diff(y));

    assert(all(diff(x)>0) && all(diff(y)<0), ...
        'Invalid coordinate orientation: survey %d',id);

    assert(abs(dx-0.1)<1e-4 && abs(dy+0.1)<1e-4, ...
        'Unexpected grid resolution: survey %d',id);

    assert(max(abs(diff(x)-dx))<1e-4 && ...
           max(abs(diff(y)-dy))<1e-4, ...
        'Nonuniform coordinate spacing: survey %d',id);

    %% RGB export

    fprintf('  Reading RGB...\n');

    RGB = zeros(nRows,nCols,3,'uint8');

    bandNames = {'red','green','blue'};

    for k = 1:3

        band = ncread(ncFile,bandNames{k});

        assert(isequal(size(band),[nRows nCols]), ...
            'Incorrect %s dimensions: survey %d', ...
            bandNames{k},id);

        assert(isa(band,'uint8'), ...
            'Expected uint8 RGB band: survey %d',id);

        if flipX
            band = fliplr(band);
        end

        if flipY
            band = flipud(band);
        end

        RGB(:,:,k) = band;
        clear band;

    end

    fprintf('  Writing RGB TIFF...\n');

    imwrite(RGB,rgbFile,'tif','Compression','lzw');

    %% Optional RGB preview

    if writePNGPreviews

        step = max(1,ceil(max(nRows,nCols)/previewMaxPixels));

        rgbPreview = RGB(1:step:end,1:step:end,:);

        imwrite(rgbPreview, ...
            fullfile(outputDir,[base '_RGB_preview.png']));

        clear rgbPreview;

    end

    clear RGB;

    %% Classification export

    fprintf('  Reading classification...\n');

    C = ncread(ncFile,'class');

    assert(isa(C,'uint8'), ...
        'Expected uint8 class variable: survey %d',id);

    assert(isequal(size(C),[nRows nCols]), ...
        'Incorrect class dimensions: survey %d',id);

    if flipX
        C = fliplr(C);
    end

    if flipY
        C = flipud(C);
    end

    assert(all(C(:)<=5), ...
        'Unexpected class IDs: survey %d',id);

    %% Write palette-indexed classification TIFF
    % One raster band + embedded color table.
    % Pixel values remain 0-5, not RGB colors.

    fprintf('  Writing palette-indexed classification TIFF...\n');

    imwrite(C,map,classFile,'tif','Compression','lzw');

    %% Validate TIFF class values and palette

    [Ccheck,mapCheck] = imread(classFile);

    assert(isequal(Ccheck,C), ...
        'CLASS VALUE MISMATCH: survey %d',id);

    assert(~isempty(mapCheck), ...
        'Missing TIFF palette: survey %d',id);

    assert(size(mapCheck,1)>=6, ...
        'Incomplete TIFF palette: survey %d',id);

    clear Ccheck mapCheck;

    %% Optional class preview
    % Indexed PNG preserves the class IDs and palette.
    % It is downsampled for visual inspection only.

    if writePNGPreviews

        step = max(1,ceil(max(nRows,nCols)/previewMaxPixels));

        classPreview = C(1:step:end,1:step:end);

        imwrite(classPreview,map, ...
            fullfile(outputDir, ...
            [base '_classification_preview.png']),'png');

        clear classPreview;

    end

    %% World files
    % The two TIFFs share identical pixel geometry.
    % World file coordinates refer to pixel centres.

    if writeWorldFiles

        writeWorldFile( ...
            fullfile(outputDir,[base '_RGB.tfw']), ...
            dx,dy,x(1),y(1));

        writeWorldFile( ...
            fullfile(outputDir,[base '_classification.tfw']), ...
            dx,dy,x(1),y(1));

    end

    %% MPF verification

    nIce = nnz(C==1);
    nPond = nnz(C==2);

    assert(nIce+nPond>0, ...
        'No ice or pond pixels: survey %d',id);

    mpf = 100*nPond/(nIce+nPond);

    fprintf('  Grid: %d x %d pixels\n',nRows,nCols);
    fprintf('  Resolution: %.3f m\n',dx);
    fprintf('  MPF: %.4f%%\n',mpf);
    fprintf('  Class IDs preserved: PASS\n');
    fprintf('  Palette embedded: PASS\n');

    clear C;

end

fprintf('\nEXPORT COMPLETE: %d surveys.\n',numel(IDs));
fprintf('Output directory: %s\n',outputDir);


%% Local function

function writeWorldFile(filename,dx,dy,x0,y0)

    fid = fopen(filename,'w');

    assert(fid>0, ...
        'Cannot create world file: %s',filename);

    cleaner = onCleanup(@()fclose(fid));

    % World-file format:
    % 1. Pixel width
    % 2. Row rotation
    % 3. Column rotation
    % 4. Pixel height (negative for north-up)
    % 5. Upper-left pixel centre x
    % 6. Upper-left pixel centre y

    fprintf(fid,'%.12f\n',dx);
    fprintf(fid,'0\n');
    fprintf(fid,'0\n');
    fprintf(fid,'%.12f\n',dy);
    fprintf(fid,'%.12f\n',x0);
    fprintf(fid,'%.12f\n',y0);

end
