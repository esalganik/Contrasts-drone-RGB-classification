%% A09_export_RGB_classification_10cm.m
% PS149 / CONTRASTS: ONE 10-cm RGB + classification NetCDF per survey.
% Inputs: unchanged original GeoTIFFs, frozen A06 registry and A07 MAT files.
% Outputs: NetCDF-4 files under output/A09_netcdf_10cm, plus inventory CSV.
% RGB and classes share EXACTLY the same floe-relative x/y pixel centres.
% NetCDF raster variables: red, green, blue, class.
% Also contains x, y and source_to_floe_H, and provenance attributes.
% This does NOT create additional confidence, probability or mask variables.
% Original A07 classification resolution is retained in metadata; classes
% are resampled NEAREST; RGB is antialiased.
% Source inputs and older A09 exports are never modified.
clear; 

%% USER SETTINGS
scriptDir = fileparts(mfilename('fullpath'));
repoDir = fileparts(scriptDir);
sourceDir = fullfile(repoDir,'input','orthomosaics');
if ~isfile(fullfile(sourceDir,'11.tif'))
    sourceDir = getenv('PS149_TIFF_DIR');
end

assert(~isempty(sourceDir) && isfile(fullfile(sourceDir,'11.tif')), ...
    'Set PS149_TIFF_DIR to the directory containing the original TIFFs.');
registry = fullfile(repoDir,'input','A06_final_transformations.mat');
classDir = fullfile(repoDir,'output','A07_classification');
metadataFile = fullfile(repoDir,'input','PS149_IceStation_maps.tab');
outDir = fullfile(repoDir,'output','A09_netcdf_10cm');
if ~isfolder(outDir), mkdir(outDir); end
surveyIDs = [11 12 13 21 22 23 24 31 32 33 34];
resolution = 0.10;                % metres per output pixel
outputTile = 256;                 % rows/columns per NetCDF write
compressionLevel = 4;
overwriteExisting = false;       % deliberate safeguard
computeSourceSHA256 = false;     % expensive for very large TIFFs

Q = load(registry,'IDs','refIDs','H','sourceMode');
assert(all(isfield(Q,{'IDs','refIDs','H','sourceMode'})), ...
    'Incomplete frozen A06 registry.');
assert(isfile(metadataFile),'Missing PANGAEA source metadata table.');
P = readPangaeaTable(metadataFile);

N = numel(surveyIDs);
Inventory = table('Size',[N 14], ...
    'VariableTypes',{'double','string','string','string', ...
                     'double','double','double','double', ...
                     'double','double','double','double', ...
                     'double','string'}, ...
    'VariableNames',{'Survey','IceStation','Event', ...
        'AcquisitionUTC','Latitude','Longitude', ...
        'Reference','Rows10cm','Cols10cm', ...
        'NativeMPF_percent','GridMPF_percent', ...
        'ValidPixels','OutputMB','OutputFile'});

for i = 1:N
    id = surveyIDs(i);
    q = find(Q.IDs==id,1);
    assert(isscalar(q),'Missing survey %d in registry.',id);
    H = double(Q.H(:,:,q));
    assert(max(abs(H(3,:)-[0 0 1]))<1e-12 && ...
        abs(det(H(1:2,1:2)))>1e-12, 'Invalid affine H for %d.',id);
    refID = Q.refIDs(q);
    tif = fullfile(sourceDir,sprintf('%d.tif',id));
    mat = fullfile(classDir,sprintf('%d_colocated_class.mat',id));
    assert(isfile(tif) && isfile(mat),'Missing TIFF or A07 MAT for %d.',id);
    S = load(mat);
    assert(max(abs(double(S.H(:))-H(:)))<1e-9, ...
        'A07 registry mismatch for survey %d.',id);
    assert(double(S.referenceID)==double(refID), ...
        'A07 reference mismatch for survey %d.',id);
    assert(isfield(S,'metadata') && S.metadata.trainedFromManualAnnotations, ...
        'Survey %d A07 is not annotated/RF trained.',id);
    assert(isequal(size(S.classMap),size(S.validMask)), ...
        'A07 class/valid dimensions disagree for %d.',id);
    % A07 nativeRows/nativeCols metadata can be reversed for survey 21,
    % even though its classMap was classified directly in native TIFF order.
    % Preserve original data; handle the inconsistent metadata explicitly.
    st = double(S.metadata.previewStep);
    nativeRowsA07 = double(S.nativeRows(:));
    nativeColsA07 = double(S.nativeCols(:));
    expectedRows = double((1:st:double(S.metadata.originalRows))');
    expectedCols = double((1:st:double(S.metadata.originalCols))');
    assert(numel(nativeRowsA07)==size(S.classMap,1) && ...
           numel(nativeColsA07)==size(S.classMap,2), ...
           'Survey %d A07 native coordinate lengths disagree with classMap.',id);
    assert((isequal(nativeRowsA07,expectedRows) || ...
            isequal(nativeRowsA07,flipud(expectedRows))) && ...
           (isequal(nativeColsA07,expectedCols) || ...
            isequal(nativeColsA07,flipud(expectedCols))), ...
           'Survey %d A07 native positions are neither forward nor reversed.',id);
    assert(numel(nativeRowsA07)>1 && numel(nativeColsA07)>1, ...
           'Survey %d A07 has insufficient coordinate samples.',id);
    row0 = nativeRowsA07(1);
    col0 = nativeColsA07(1);
    rowStride = nativeRowsA07(2)-nativeRowsA07(1);
    colStride = nativeColsA07(2)-nativeColsA07(1);
    assert(abs(rowStride)==st && abs(colStride)==st, ...
           'Survey %d A07 source sampling stride is inconsistent.',id);
    if rowStride<0 || colStride<0
        fprintf('  A07 saved preview metadata: row stride %+g, column stride %+g\n', ...
            rowStride,colStride);
    end
    if id==21
        assert(isequal(double(S.sourceX(:)),expectedCols) && ...
               isequal(double(S.sourceY(:)),expectedRows), ...
               'Survey 21 A07 source coordinates changed; review native TIFF convention.');
    end

    ti = imfinfo(tif); ti=ti(1);
    nativeH=double(ti.Height); nativeW=double(ti.Width);
    assert(nativeH==double(S.metadata.originalRows) && ...
        nativeW==double(S.metadata.originalCols), ...
        'Survey %d source TIFF dimensions disagree with A07.',id);

    % All surveys use the TIFF's native raster order. Survey 21's native
    % 1-based pixel col/row -> floe transform is ALREADY in frozen A06 H.
    if id==21
        R=[];
        sourceCorners=[1 nativeW 1 nativeW;1 1 nativeH nativeH];
        mPerNativePx=sqrt(abs(det(H(1:2,1:2))));
    else
        geo=georasterinfo(tif); R=geo.RasterReference;
        assert(~isempty(R) && isprop(R,'XWorldLimits') && ...
            isprop(R,'YWorldLimits'), ...
            'Survey %d source TIFF needs a planar reference.',id);
        [cx,cy]=intrinsicToWorld(R,[1 nativeW 1 nativeW],[1 1 nativeH nativeH]);
        sourceCorners=[cx;cy];
        mPerNativePx=sqrt(abs(det(H(1:2,1:2))) * ...
            abs(R.CellExtentInWorldX*R.CellExtentInWorldY));
    end
    assert(isfinite(mPerNativePx) && mPerNativePx>0, ...
        'Invalid source pixel resolution for %d.',id);

    xy=H*[sourceCorners;ones(1,4)];
    % Pixel CENTRES lie on a global 0.1-m lattice with origin (0,0).
    % Thus every survey referencing the same floe uses identical centres.
    kx0=floor(min(xy(1,:))/resolution);
    kx1=ceil(max(xy(1,:))/resolution);
    ky0=floor(min(xy(2,:))/resolution);
    ky1=ceil(max(xy(2,:))/resolution);
    x=(kx0:kx1)'*resolution;
    y=(ky0:ky1)'*resolution;
    nx=numel(x); ny=numel(y);

    dst=fullfile(outDir,sprintf('PS149_survey_%d_RGB_classification_10cm.nc',id));
    assert(overwriteExisting || ~isfile(dst), ...
        'Output exists; set overwriteExisting=true only after inspecting it: %s',dst);
    if isfile(dst), delete(dst); end
    fprintf('\nSurvey %d -> ref %d: %d x %d pixels (%.1f MP)\n', ...
        id,refID,ny,nx,nx*ny/1e6);

    nccreate(dst,'x','Dimensions',{'x',nx},'Datatype','double', ...
        'Format','netcdf4');
    nccreate(dst,'y','Dimensions',{'y',ny},'Datatype','double');
    ncwrite(dst,'x',x); ncwrite(dst,'y',y);
    ncwriteatt(dst,'x','long_name','Floe-relative x coordinate of pixel centre');
    ncwriteatt(dst,'y','long_name','Floe-relative y coordinate of pixel centre');
    ncwriteatt(dst,'x','units','m'); ncwriteatt(dst,'y','units','m');
    ncwriteatt(dst,'x','comment','Local Cartesian floe coordinates, not longitude.');
    ncwriteatt(dst,'y','comment','Local Cartesian floe coordinates, not latitude.');
    dims={'y',ny,'x',nx}; chunks=[min(outputTile,ny) min(outputTile,nx)];
    names={'red','green','blue','class'};
    for z=1:numel(names)
        nccreate(dst,names{z},'Dimensions',dims,'Datatype','uint8', ...
            'DeflateLevel',compressionLevel,'Shuffle',true, ...
            'ChunkSize',chunks);
    end
    nccreate(dst,'source_to_floe_H','Dimensions', ...
        {'matrix_row',3,'matrix_column',3},'Datatype','double');
    ncwrite(dst,'source_to_floe_H',H);
    ncwriteatt(dst,'class','flag_values',uint8(0:5));
    ncwriteatt(dst,'class','flag_meanings', ...
        'no_data ice melt_pond open_water uncertain ship');
    ncwriteatt(dst,'class','resampling','nearest neighbour from native A07 preview classification');
    ncwriteatt(dst,'source_to_floe_H','long_name', ...
        'Homogeneous affine transform from original source coordinates to floe-relative metres');
    ncwriteatt(dst,'source_to_floe_H','source_coordinates', ...
        'Original GeoTIFF local metres; survey 21 uses 1-based original TIFF column and row');
    for name={'red','green','blue'}
        ncwriteatt(dst,name{1},'long_name',sprintf('Original optical %s band',name{1}));
        ncwriteatt(dst,name{1},'resampling', ...
            'Masked Gaussian anti-aliasing followed by bilinear resampling');
    end

    % Source downsample stride retains at least ~3 samples/target pixel.
    % Blurring before sampling reduces aliasing of high-resolution imagery.
    sourceStep=max(1,floor(resolution/(3*mPerNativePx)));
    sigma=max(0.5,(resolution/2.355)/(mPerNativePx*sourceStep));
    countClass=zeros(1,6);
    countValid=0;

    for y0=1:outputTile:ny
        y1=min(ny,y0+outputTile-1);
        for x0=1:outputTile:nx
            x1=min(nx,x0+outputTile-1);
            [XX,YY]=meshgrid(x(x0:x1),y(y0:y1));
            source=H\[XX(:)';YY(:)';ones(1,numel(XX))];
            sx=reshape(source(1,:),size(XX));
            sy=reshape(source(2,:),size(YY));
            if id==21
                col=sx; row=sy;
            else
                [col,row]=worldToIntrinsic(R,sx,sy);
            end
            inside=col>=1 & col<=nativeW & row>=1 & row<=nativeH;
            nRows=size(XX,1); nCols=size(XX,2);
            RGB=zeros(nRows,nCols,3,'uint8');
            valid=false(nRows,nCols);
            cls=zeros(nRows,nCols,'uint8');
            if any(inside(:))
                % TIFF tile bounds padded for the anti-aliasing Gaussian.
                pad=ceil(4*sigma*sourceStep)+2*sourceStep;
                rMin=max(1,floor(min(row(inside)))-pad);
                rMax=min(nativeH,ceil(max(row(inside)))+pad);
                cMin=max(1,floor(min(col(inside)))-pad);
                cMax=min(nativeW,ceil(max(col(inside)))+pad);
                % Read bounded region only, never the whole TIFF.
                src=imread(tif,'PixelRegion', ...
                    {[rMin sourceStep rMax],[cMin sourceStep cMax]});
                assert(size(src,3)>=3,'Survey %d TIFF has fewer than 3 bands.',id);
                pixRows=double(rMin:sourceStep:rMax);
                pixCols=double(cMin:sourceStep:cMax);
                cQ=(col-pixCols(1))/sourceStep+1;
                rQ=(row-pixRows(1))/sourceStep+1;
                if size(src,3)>=4
                    alpha=single(src(:,:,4)>0);
                else
                    alpha=ones(size(src,1),size(src,2),'single');
                end
                smoothAlpha=imgaussfilt(alpha,sigma,'Padding','replicate');
                cover=interp2(double(smoothAlpha),cQ,rQ,'linear',0);
                valid=inside & cover>=0.5;
                for b=1:3
                    channel=single(im2uint8(src(:,:,b)));
                    num=imgaussfilt(channel.*alpha,sigma,'Padding','replicate');
                    smooth=num./max(smoothAlpha,1e-5);
                    data=interp2(double(smooth),cQ,rQ,'linear',0);
                    data(~valid)=0;
                    RGB(:,:,b)=uint8(round(max(0,min(255,data))));
                end
                clear src

                % Map TIFF pixel coordinates into the stored A07 classMap.
                % Survey 21's saved nativeRows/nativeCols are reversed
                % metadata, while the actual A07 classMap remains in
                % original TIFF pixel order (see A07 classification read).
                if id==21
                    % A07 classMap was computed directly from the native TIFF
                    % preview (rows/columns 1:step:end), with NO rotation.
                    % Its saved nativeRows/nativeCols metadata were reversed
                    % without reversing classMap; do NOT use those reversed
                    % metadata vectors to index the class array.
                    cA=(col-1)/st+1;
                    rA=(row-1)/st+1;
                else
                    cA=(col-col0)/colStride+1;
                    rA=(row-row0)/rowStride+1;
                end
                cls=uint8(interp2(double(S.classMap),cA,rA,'nearest',0));
                cls(~valid)=uint8(0);
            end
            start=[y0 x0];
            ncwrite(dst,'red',RGB(:,:,1),start);
            ncwrite(dst,'green',RGB(:,:,2),start);
            ncwrite(dst,'blue',RGB(:,:,3),start);
            ncwrite(dst,'class',cls,start);
            countValid=countValid+nnz(valid);
            for z=0:5, countClass(z+1)=countClass(z+1)+nnz(cls==z); end
        end
        fprintf('  rows %d-%d / %d\n',y0,y1,ny);
    end

    nIce=countClass(2); nPond=countClass(3);
    gridMPF=100*nPond/max(nIce+nPond,1);
    originalMPF=double(S.MPF_percent);
    kk=find(strcmpi(P.fileName,sprintf('%d.tif',id)),1);
    assert(isscalar(kk),'Survey %d missing source metadata.',id);
    ncwriteatt(dst,'/','title',sprintf('PS149 survey %d: colocated optical RGB and surface classification at 10 cm',id));
    ncwriteatt(dst,'/','Conventions','CF-1.10');
    ncwriteatt(dst,'/','summary', ...
        ['Native PANGAEA orthomosaic and its independently trained A07 RF ' ...
         'classification resampled to identical 10-cm floe-relative pixels. ' ...
         'Categorical class data retain their coarser effective A07 resolution.']);
    ncwriteatt(dst,'/','coordinate_system_type','non_geographic_local_floe_cartesian');
    ncwriteatt(dst,'/','coordinate_system_warning', ...
        'Local floe metres; not geographic longitude, latitude, or projection coordinates.');
    ncwriteatt(dst,'/','grid_spacing_m',resolution);
    ncwriteatt(dst,'/','grid_lattice_origin_xy_m',[0 0]);
    ncwriteatt(dst,'/','reference_survey',int32(refID));
    ncwriteatt(dst,'/','survey_id',int32(id));
    ncwriteatt(dst,'/','source_coordinate_mode',char(Q.sourceMode(q)));
    if id~=21
        ncwriteatt(dst,'/','original_geotiff_x_world_limits_m',double(R.XWorldLimits));
        ncwriteatt(dst,'/','original_geotiff_y_world_limits_m',double(R.YWorldLimits));
        ncwriteatt(dst,'/','original_geotiff_cell_extent_x_m',double(R.CellExtentInWorldX));
        ncwriteatt(dst,'/','original_geotiff_cell_extent_y_m',double(R.CellExtentInWorldY));
        ncwriteatt(dst,'/','original_geotiff_rows_start_from',char(R.RowsStartFrom));
        ncwriteatt(dst,'/','original_geotiff_columns_start_from',char(R.ColumnsStartFrom));
    end
    ncwriteatt(dst,'/','source_dataset_doi','10.1594/PANGAEA.996057');
    ncwriteatt(dst,'/','source_dataset_citation', ...
        'Blei, T.; Fuchs, N.; Birnbaum, G.; Neckel, N. (2026), PANGAEA, doi:10.1594/PANGAEA.996057');
    ncwriteatt(dst,'/','source_dataset_license','CC BY 4.0');
    ncwriteatt(dst,'/','derived_dataset_license','CC BY 4.0');
    ncwriteatt(dst,'/','derived_dataset_authors', ...
    'Evgenii Salganik; Ran Tao; Torben Blei; Marcel Nicolaus');
    ncwriteatt(dst,'/','survey_acquisition_utc',char(P.dateText(kk)));
    ncwriteatt(dst,'/','source_event',char(P.event(kk)));
    ncwriteatt(dst,'/','station_latitude_degrees_north',P.latitude(kk));
    ncwriteatt(dst,'/','station_longitude_degrees_east',P.longitude(kk));
    ncwriteatt(dst,'/','source_tiff_filename',sprintf('%d.tif',id));
    ncwriteatt(dst,'/','source_tiff_rows',int32(nativeH));
    ncwriteatt(dst,'/','source_tiff_columns',int32(nativeW));
    ncwriteatt(dst,'/','source_tiff_native_resolution_m',mPerNativePx);
    ncwriteatt(dst,'/','source_tiff_sha256', ...
        conditionalHash(computeSourceSHA256,tif));
    ncwriteatt(dst,'/','source_tiff_revision_note', ...
        'PANGAEA replaced 11.tif and 21.tif on 2026-10-08 due to incorrect CRS stamps.');
    ncwriteatt(dst,'/','rgb_processing',sprintf( ...
        'Native RGB tiles sampled every %d source pixels; masked Gaussian sigma %.4g sampled pixels; interpolated bilinearly onto 10 cm.', ...
        sourceStep,sigma));
    ncwriteatt(dst,'/','source_to_floe_H_interpretation', ...
        ['Affine H converts source TIFF local metres to floe metres except ' ...
         'survey 21, where source is native 1-based TIFF pixel column/row.']);
    ncwriteatt(dst,'/','A07_preview_step',int32(S.metadata.previewStep));
    ncwriteatt(dst,'/','A07_original_effective_pixel_resolution_m', ...
        double(S.metadata.previewStep)*mPerNativePx);
    ncwriteatt(dst,'/','mpf_definition', ...
        '100 * N(class==2)/(N(class==1)+N(class==2)); class 0,3,4,5 excluded.');
    ncwriteatt(dst,'/','A07_native_mpf_percent',originalMPF);
    ncwriteatt(dst,'/','mpf_10cm_nearest_percent',gridMPF);
    ncwriteatt(dst,'/','class_counts_0_to_5_10cm',int64(countClass));
    ncwriteatt(dst,'/','valid_pixel_count_10cm',int64(countValid));
    ncwriteatt(dst,'/','effective_classification_resolution_note', ...
        'Class labels are nearest-neighbour replicated from the A07 preview grid; no new 10-cm classification is inferred.');
    ncwriteatt(dst,'/','is_separate_new_floe',uint8(id==13));
    ncwriteatt(dst,'/','registration_accuracy_statement', ...
        'Saved A06 affine registration; co-grid sampling is exact but manual inter-survey registration has independent uncertainty.');

    rd=ncinfo(dst); assert(~isempty(rd.Variables),'NetCDF creation failed.');
    assert(all(ismember({'red','green','blue','class','x','y'}, ...
        {rd.Variables.Name})), 'NetCDF missing essential variables.');
    stationIDs = [11 12 13 21 22 23 24 31 32 33 34];
stationNames = ["1a","1b","1c","2a","2b","2c","2d", ...
                "3a","3b","3c","3d"];

    Inventory.Survey(i) = id;
    Inventory.IceStation(i) = stationNames(stationIDs==id);
    Inventory.Event(i) = string(P.event(kk));
    Inventory.AcquisitionUTC(i) = string(P.dateText(kk));
Inventory.Latitude(i) = P.latitude(kk);
    Inventory.Longitude(i) = P.longitude(kk);
    Inventory.Reference(i) = refID;
    Inventory.Rows10cm(i)=ny;Inventory.Cols10cm(i)=nx;
    Inventory.NativeMPF_percent(i)=originalMPF;
    Inventory.GridMPF_percent(i)=gridMPF;
    Inventory.ValidPixels(i)=countValid;
    bytes=dir(dst); Inventory.OutputMB(i)=bytes.bytes/1e6;
    Inventory.OutputFile(i)=string(dst);
    fprintf('  SAVED: %.1f MB | A07 MPF %.3f%% | 10cm MPF %.3f%%\n', ...
        bytes.bytes/1e6,originalMPF,gridMPF);
end
writetable(Inventory,fullfile(outDir,'A09_10cm_inventory.csv'));
fprintf('\nA09 COMPLETE: %d merged RGB+class NetCDF files.\n',height(Inventory));

%% Local functions
function T=readPangaeaTable(file)
    fid=fopen(file,'r');assert(fid>0,'Cannot open PANGAEA metadata.');
    cleanup=onCleanup(@()fclose(fid)); found=false;
    while ~feof(fid)
        line=fgetl(fid);
        if startsWith(line,['Event' char(9)]),found=true;break;end
    end
    assert(found,'PANGAEA table header not found.');
    C=textscan(fid,repmat('%s',1,12), ...
        'Delimiter','\t','MultipleDelimsAsOne',false,'ReturnOnError',false);
    T=struct();T.event=string(C{1});
    T.latitude=str2double(C{2});T.longitude=str2double(C{3});
    T.dateText=string(C{4});T.fileName=string(C{11});
end
function hash=conditionalHash(shouldCompute,path)
    if ~shouldCompute,hash='not_computed';return;end
    md=java.security.MessageDigest.getInstance('SHA-256');
    stream=java.io.FileInputStream(java.io.File(path));
    guard=onCleanup(@()stream.close());
    bytes=zeros(1,1024*1024,'int8');
    while true
        nr=stream.read(bytes);
        if nr<0,break;end
        md.update(bytes(1:nr));
    end
    hash=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
