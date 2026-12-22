%% A06_final_drone_colocation.m
% CONTRASTS / PS149: REPRODUCIBLE FINAL FLOE-RELATIVE COLOCATION
%
% Set PS149_TIFF_DIR to the existing original drone GeoTIFF directory; do not copy imagery.
% No annotation, new point fitting, optimization or coring-site positions.
%
% FINAL POLICY (requested):
%   11: revised GeoTIFF local metres -> original Floe 1 coordinates
%   13,22,31,32,33,34: retain original GeoTIFF local coordinates
%   12: use EXACT SAVED 12->11 transformation (NO extra shift)
%   21: use EXACT SAVED 21->22 transformation (NO extra shift)
%   23,24: use ORIGINAL saved similarity transformations into survey 22
%          (Rot23/24, scale23/24, trans23/24 from maps_2.m)
%   13 is a separate floe, never aligned to 11/12.
%
% Reproducibility:
%   1) The self-contained 'A06_final_transformations.mat' stores matrices.
%   2) 'A06_final_transformations.csv' stores all matrix entries and conventions.
%   3) PNG figures show each survey in its final floe-relative coordinates.
%   4) This version saves geometry and plots; it does not resample TIFFs.
%
% IMPORTANT: Matrices in the saved MAT are sufficient to reproduce colocation
% WITHOUT the original alignment MAT files. This publication version
% loads the validated frozen registry; it never estimates new matrices.
%
% Coordinate conventions:
%   Surveys other than 21: P_final = H * [original_local_X_m; original_local_Y_m; 1]
%   Survey 21 only:       P_final = H * [native_column; native_row; 1]
%   Col/row are MATLAB 1-based ORIGINAL full-resolution raster indices.
%
% This script never modifies original TIFFs.
clear; close all

%% SETTINGS
scriptDir = fileparts(mfilename('fullpath'));
projectDir = fileparts(scriptDir);
assert(isfolder(fullfile(projectDir,'input')), 'Expected sibling input/ folder beside scripts/.');
% Original TIFFs are referenced externally through PS149_TIFF_DIR (no copying).
inputDir = fullfile(projectDir,'input','orthomosaics');
if ~isfile(fullfile(inputDir,'11.tif'))
    inputDir = getenv('PS149_TIFF_DIR');
end

assert(~isempty(inputDir) && isfile(fullfile(inputDir,'11.tif')), ...
    'PS149 source TIFFs missing: set PS149_TIFF_DIR to the source directory.');
outputDir = fullfile(projectDir,'output','A06_final_colocation');
if ~isfolder(outputDir), mkdir(outputDir); end

previewTargetSide = 1800; % only affects PNG previews
figureDPI = 250;

% Read authoritative, already validated manual registration from input/.
registryFile = fullfile(projectDir,'input','A06_final_transformations.mat');

IDs = [11 12 13 21 22 23 24 31 32 33 34]';
refIDs = [11 11 13 22 22 22 22 31 31 31 31]';

% Use only the packaged, finalized manual colocation registry.
assert(isfile(registryFile),'Missing frozen registry: %s',registryFile);
Q = load(registryFile,'H','IDs','refIDs','sourceMode','special21');
assert(isequal(Q.IDs(:),IDs) && isequal(Q.refIDs(:),refIDs), ...
    'Frozen registry has incorrect survey/reference IDs.');
H = Q.H;
sourceMode = Q.sourceMode;
special21 = Q.special21;
fprintf('Using FINAL frozen A06 registry: %s\n',registryFile);

% Validate dimensions and original TIFF availability.
assert(isequal(size(H),[3 3 numel(IDs)]) && all(isfinite(H(:))), ...
    'Invalid homogeneous matrices in final registry.');
for k=1:numel(IDs)
    assert(isfile(fullfile(inputDir,sprintf('%d.tif',IDs(k)))), ...
        'Missing original %d.tif in %s',IDs(k),inputDir);
end

% CSV is human-readable, while the MAT is the authoritative 3-D matrix.
T = table(IDs,refIDs,sourceMode, ...
    'VariableNames',{'Survey','Reference','SourceCoordinates'});
for i=1:3
    for j=1:3
        T.(sprintf('H%d%d',i,j)) = reshape(H(i,j,:),[],1);
    end
end
writetable(T,fullfile(outputDir,'A06_final_transformations.csv'));
copyfile(registryFile,fullfile(outputDir,'A06_final_transformations.mat'));

fprintf('\nFINAL TRANSFORMS: (x_ref,y_ref,1) = H*(x_source,y_source,1)\n');
for k=1:numel(IDs)
    fprintf('%d -> %d | %s\n',IDs(k),refIDs(k),sourceMode(k));
    disp(H(:,:,k));
end

%% LOAD PREVIEWS: transform only geometric coordinates, not image RGB.
V = cell(numel(IDs),1);
for k=1:numel(IDs)
    file = fullfile(inputDir,sprintf('%d.tif',IDs(k)));
    info = imfinfo(file); nr=info.Height; nc=info.Width;
    if IDs(k)==21
        % Preserve original survey-21 sampling exactly when reading preview.
        d = special21.decim;
    else
        d = max(1,ceil(max(nr,nc)/previewTargetSide));
    end
    rows=1:d:nr; cols=1:d:nc;
    A=imread(file,'Index',1,'PixelRegion',{[1 d nr],[1 d nc]});
    rgb=A(:,:,1:3);
    if size(A,3)>=4
        valid=A(:,:,4)>0;
    else
        valid=true(size(rgb,1),size(rgb,2));
    end
if IDs(k)==21
    % Current native TIFF pixel coordinates.
    sourceCorners=[cols(1) rows(1); ...
                   cols(end) rows(1); ...
                   cols(1) rows(end); ...
                   cols(end) rows(end)];
    else
        geoInfo=georasterinfo(file);
        R=geoInfo.RasterReference;
        assert(~isempty(R) && isprop(R,'XWorldLimits') && ...
            isprop(R,'YWorldLimits'), ...
            'Survey %d has no planar GeoTIFF coordinates.',IDs(k));
        % Pixel centers, north-up GeoTIFF, columns increase rightward.
        x1=R.XWorldLimits(1)+(cols(1)-0.5)*R.CellExtentInWorldX;
        x2=R.XWorldLimits(1)+(cols(end)-0.5)*R.CellExtentInWorldX;
        y1=R.YWorldLimits(2)-(rows(1)-0.5)*R.CellExtentInWorldY;
        y2=R.YWorldLimits(2)-(rows(end)-0.5)*R.CellExtentInWorldY;
        sourceCorners=[x1 y1;x2 y1;x1 y2;x2 y2];
    end
    tmp=H(:,:,k)*[sourceCorners ones(4,1)]';
    finalCorners=tmp(1:2,:)';
    V{k}=struct('rgb',rgb,'valid',valid,'corners',finalCorners, ...
        'sourceCorners',sourceCorners,'id',IDs(k));
end

%% PLOT FINAL COLOCATED IMAGES ONLY; NO ORIGINAL/REFINED COMPARISON.
plotGroup(V,IDs,[11 12],outputDir,figureDPI,'Floe1_AB');
plotGroup(V,IDs,13,outputDir,figureDPI,'Separate_13');
plotGroup(V,IDs,[21 22 23 24],outputDir,figureDPI,'Floe2_ABCD');
plotGroup(V,IDs,[31 32 33 34],outputDir,figureDPI,'Floe3_ABCD');

fprintf('\nSaved 4 colocated PNGs + portable MAT/CSV matrices in %s\n',outputDir);
fprintf('Original TIFFs have NOT been modified.\n');

%% FUNCTIONS
function plotGroup(V,IDs,subset,outputDir,dpi,label)
    n=numel(subset);
    if n==1,rows=1;cols=1;
    elseif n==2,rows=1;cols=2;
    else,rows=2;cols=2;end
    P=[];
    for a=1:n
        k=find(IDs==subset(a),1);
        P=[P; V{k}.corners]; %#ok<AGROW>
    end
    xx=[min(P(:,1)) max(P(:,1))];
    yy=[min(P(:,2)) max(P(:,2))];
    gap=0.02*max([diff(xx) diff(yy)]);
    xx=xx+[-gap gap]; yy=yy+[-gap gap];
    fig=figure('Color','w','Units','inches', ...
        'Position',[1 1 11.6 max(5.2,rows*4.5)]);
    tiledlayout(fig,rows,cols,'TileSpacing','compact','Padding','compact');
    for a=1:n
        k=find(IDs==subset(a),1);S=V{k};
        ax=nexttile;hold(ax,'on');box(ax,'on');
        C=S.corners;
        X=[C(1,1) C(2,1);C(3,1) C(4,1)];
        Y=[C(1,2) C(2,2);C(3,2) C(4,2)];
        s=surface(ax,X,Y,zeros(2),S.rgb, ...
            'FaceColor','texturemap','EdgeColor','none');
        set(s,'AlphaData',double(S.valid),'FaceAlpha','texturemap', ...
            'AlphaDataMapping','none');
        view(ax,2);set(ax,'YDir','normal');axis(ax,'image');
        xlim(ax,xx);ylim(ax,yy);grid(ax,'off');
        title(ax,sprintf('Survey %d',subset(a)),'FontWeight','normal');
        xlabel(ax,'Floe-relative x (m)');ylabel(ax,'Floe-relative y (m)');
    end
    dst=fullfile(outputDir,sprintf('A06_%s_colocated.png',label));
    drawnow;exportgraphics(fig,dst,'Resolution',dpi);
    assert(isfile(dst),'Figure export failed: %s',dst);
    close(fig);
    fprintf('SAVED: %s\n',dst);
end
