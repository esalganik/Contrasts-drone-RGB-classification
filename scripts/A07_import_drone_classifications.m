%% A07_reclassify_colocated_drone.m
% Re-train RF FROM SAVED HUMAN ANNOTATIONS, classify ORIGINAL RGB TIFFs,
% and attach EXACT A06 floe-coordinate transforms. Old RF maps/models are
% NEVER used for classification. No interactive re-annotation is performed.
%
% Manual training inputs: repository input/annotations/NN_annotations.mat.
% Classes: 0 NoData; 1 ice; 2 melt pond; 3 open water; 4 uncertain; 5 ship.
% Inside manually selected ocean extent: ICE versus WATER.
% Outside ocean extent: ICE versus POND.
% MPF = ponds / (ice + ponds), excludes water/uncertain/ship.
%
% Require exact packaged manual annotation file for every survey;
% never infer training labels from an existing classified map.
%
% Requires Image Processing + Statistics and Machine Learning Toolboxes.
clear; close all;

%% USER SETTINGS
scriptDir = fileparts(mfilename('fullpath'));
projectDir = fileparts(scriptDir);
assert(isfolder(fullfile(projectDir,'input')), 'Expected sibling input/ folder beside scripts/.');
% Original TIFFs are referenced externally through PS149_TIFF_DIR (no copying).
tiffDir = fullfile(projectDir,'input','orthomosaics');
if ~isfile(fullfile(tiffDir,'11.tif'))
    tiffDir = getenv('PS149_TIFF_DIR');
end

assert(~isempty(tiffDir) && isfile(fullfile(tiffDir,'11.tif')), ...
    'PS149 source TIFFs missing: set PS149_TIFF_DIR to the source directory.');
annotationDir = fullfile(projectDir,'input','annotations');
registryFile = fullfile(projectDir,'input','A06_final_transformations.mat');
outDir = fullfile(projectDir,'output','A07_classification');
if ~isfolder(outDir), mkdir(outDir); end

IDsToProcess = [11 12 13 21 22 23 24 31 32 33 34];
% Keep 12 from your validated 12->11 transform; keep all A06 H unchanged.
previewStepDefault = 12;
nTrees = 50;
minLeafSize = 5;
maxTrainingPerClass = 6000;
confidenceThreshold = 0.55;
waterBoundaryBuffer = 3; % native A01 preview pixels
chunkSize = 100000;

%% A06 registry (never refitted)
Q = load(registryFile,'IDs','refIDs','H','sourceMode','special21');
assert(isequal(size(Q.H),[3 3 numel(Q.IDs)]),'Invalid A06 matrix registry.');
assert(all(ismember(IDsToProcess,Q.IDs)),'Survey not found in A06 registry.');

summary = table('Size',[numel(IDsToProcess),9], ...
    'VariableTypes',{'double','double','double','double','double','double','double','string','string'}, ...
    'VariableNames',{'Survey','Reference','PreviewStep','IcePixels','PondPixels', ...
    'OpenWaterPixels','MPF_percent','TrainingSource','Status'});

for i = 1:numel(IDsToProcess)
    id = IDsToProcess(i);

    % Independent, reproducible random seed for each survey
    rng(42 + double(id), 'twister');

    ik = find(Q.IDs==id,1);
    refID = Q.refIDs(ik);
    summary.Survey(i)=id;
    summary.Reference(i)=refID;
    summary.Status(i)="not processed";
    ticSurvey = tic;
    fprintf('\n========== Survey %d -> reference %d ==========\n',id,refID);

    tifFile = fullfile(tiffDir,sprintf('%d.tif',id));
    assert(isfile(tifFile),'Missing original TIFF: %s',tifFile);
    info=imfinfo(tifFile);
    fullRows=info(1).Height; fullCols=info(1).Width;

    % Annotation previewStep must match the pixel indices on which the
    % manual polygons were drawn. Discover from saved annotations first.
    [annotation,trainingSource] = findManualAnnotations(annotationDir,id,[fullRows fullCols],previewStepDefault);
    if isempty(annotation)
        warning(['Survey %d has NO saved manual training polygons. ', ...
            'Cannot reclassify from scratch; this survey is skipped. ', ...
            'Restore NN_annotations.mat (or a training backup) and rerun.'],id);
        summary.Status(i)="missing manual annotations";
        continue
    end
    step=double(annotation.previewStep);
    nr=numel(1:step:fullRows); nc=numel(1:step:fullCols);
    assert(isequal(size(annotation.labels),[nr nc]), ...
        'Survey %d annotation pixel grid differs from TIFF sampling.',id);
    summary.PreviewStep(i)=step;
    summary.TrainingSource(i)=string(trainingSource);

% Read source pixels directly from ORIGINAL TIFF (not A01 results).
A=imread(tifFile,'PixelRegion', ...
    {[1 step fullRows],[1 step fullCols]});

assert(size(A,3)>=3, ...
    'Survey %d TIFF has fewer than three channels.',id);

rgb=A(:,:,1:3);

if size(A,3)>=4
    validMask=logical(A(:,:,4)>0);
else
    validMask=true(nr,nc);
end

clear A

    labels=uint8(annotation.labels);
    if ~isfield(annotation,'openWaterArea'), annotation.openWaterArea=false(nr,nc); end
    if ~isfield(annotation,'shipMask'), annotation.shipMask=false(nr,nc); end
    assert(isequal(size(annotation.openWaterArea),[nr nc]) && ...
        isequal(size(annotation.shipMask),[nr nc]), ...
        'Survey %d saved water/ship mask geometry differs.',id);
    assert(all(ismember(unique(labels(:)),uint8(0:3))), ...
        'Survey %d has invalid manual training labels.',id);

    includeOpenWater=any(labels(:)==3) || any(annotation.openWaterArea(:));
    includeShip=any(annotation.shipMask(:));
    if includeOpenWater
        % A01 treated training pixels and water extent as distinct inputs.
        if ~any(labels(:)==3) || ~any(annotation.openWaterArea(:))
            warning('Survey %d requires BOTH water training and water extent; skipping.',id);
            summary.Status(i)="incomplete water annotation";
            continue
        end
        activeClasses=[1 2 3];
    else
        activeClasses=[1 2];
    end
    shipMask=logical(annotation.shipMask) & validMask;
    if includeOpenWater
        manualWaterArea=logical(annotation.openWaterArea) & validMask & ~shipMask;
        if waterBoundaryBuffer>0
            allowedWaterArea=imdilate(manualWaterArea,strel('disk',waterBoundaryBuffer,0));
        else
            allowedWaterArea=manualWaterArea;
        end
        allowedWaterArea=allowedWaterArea & validMask & ~shipMask;
    else
        manualWaterArea=false(nr,nc);
        allowedWaterArea=false(nr,nc);
    end
    trainingMask=labels;
    trainingMask(~validMask | shipMask)=0;
    if ~all(arrayfun(@(k)any(trainingMask(:)==k),activeClasses))
        warning('Survey %d missing valid ice/pond/water training pixels; skipping.',id);
        summary.Status(i)="incomplete training classes";
        continue
    end

    %% EXACT original A01 feature set
    rgbFloat=im2single(rgb);
    rr=rgbFloat(:,:,1); gg=rgbFloat(:,:,2); bb=rgbFloat(:,:,3);
    hsvImage=rgb2hsv(rgbFloat);
    denomRGB=rr+gg+bb+eps('single');
    texture=stdfilt(rgb2gray(rgbFloat),true(3));
    features=cat(3,rr,gg,bb, ...
        hsvImage(:,:,1),hsvImage(:,:,2),hsvImage(:,:,3), ...
        rr./denomRGB,gg./denomRGB,bb./denomRGB,texture);
    X=reshape(features,[],size(features,3));
    clear features hsvImage rgbFloat rr gg bb denomRGB texture

    %% Re-train a NEW RF using only manually labeled pixels
    trainIdx=[]; trainLabels=[];
    for c=activeClasses
        idx=find(trainingMask(:)==c);
        take=min(maxTrainingPerClass,numel(idx));
        idx=idx(randperm(numel(idx),take));
        trainIdx=[trainIdx;idx(:)]; %#ok<AGROW>
        trainLabels=[trainLabels;repmat(c,take,1)]; %#ok<AGROW>
        fprintf('Class %d: %d manually labeled training pixels\n',c,take);
    end
    RF=TreeBagger(nTrees,X(trainIdx,:),cellstr(string(trainLabels)), ...
        'Method','classification','OOBPrediction','on', ...
        'MinLeafSize',minLeafSize);
    classIDs=str2double(string(RF.ClassNames));
    assert(all(ismember(activeClasses,classIDs)),'RF dropped a training class.');

    %% Predict fresh class probabilities in manageable chunks
    classifyMask=validMask & ~shipMask;
    pix=find(classifyMask(:));
    rawLabels=zeros(nr*nc,1,'uint8');
    classProb=zeros(nr*nc,3,'single');
    for p=1:chunkSize:numel(pix)
        ix=pix(p:min(p+chunkSize-1,numel(pix)));
        [prediction,scores]=predict(RF,X(ix,:));
        rawLabels(ix)=uint8(str2double(string(prediction)));
        for c=activeClasses
            classProb(ix,c)=single(scores(:,find(classIDs==c,1)));
        end
    end
    clear X
    rawMap=reshape(rawLabels,nr,nc);
    probIce=reshape(classProb(:,1),nr,nc);
    probPond=reshape(classProb(:,2),nr,nc);
    probWater=reshape(classProb(:,3),nr,nc);
    clear classProb rawLabels

    %% EXACT original A01 spatial classification rule
    classMap=zeros(nr,nc,'uint8');
    confidenceMap=zeros(nr,nc,'single');
    insideOcean=classifyMask & allowedWaterArea;
    outsideOcean=classifyMask & ~allowedWaterArea;
    if includeOpenWater
        waterWins=probWater>=probIce;
        classMap(insideOcean & waterWins)=3;
        classMap(insideOcean & ~waterWins)=1;
        conditional=max(probIce,probWater)./(probIce+probWater+eps('single'));
        confidenceMap(insideOcean)=conditional(insideOcean);
    end
    pondWins=probPond>=probIce;
    classMap(outsideOcean & pondWins)=2;
    classMap(outsideOcean & ~pondWins)=1;
    conditional=max(probIce,probPond)./(probIce+probPond+eps('single'));
    confidenceMap(outsideOcean)=conditional(outsideOcean);
    classMap(classifyMask & confidenceMap<confidenceThreshold)=4;
    classMap(shipMask)=5;
    classMap(~validMask)=0;
    clear conditional

    iceCount=nnz(classMap==1);
    pondCount=nnz(classMap==2);
    waterCount=nnz(classMap==3);
    MPF_percent=100*pondCount/max(iceCount+pondCount,1);

    %% Coordinate metadata: EXACT A06 H, no image registration here
nativeRows=(1:step:fullRows)';
nativeCols=(1:step:fullCols)';
H=Q.H(:,:,ik);
sourceMode=Q.sourceMode(ik);
referenceID=refID;

if id==21
    % Coordinates expected by the original 21-to-22 registration.
    % The classMap retains native TIFF array order.
    % The stored nativeRows/nativeCols vectors use the reversed
    % coordinate convention of the legacy survey 21 registration.
    % A09 explicitly handles this metadata inconsistency.
    sourceX=double(nativeCols);
    sourceY=double(nativeRows);

    % Actual current TIFF pixel indices corresponding to each
    % row and column of the rotated classification array.
    nativeCols=flipud(nativeCols);
    nativeRows=flipud(nativeRows);

    sourceUnit='legacy_registration_pixel_coordinates';
    else
        G=georasterinfo(tifFile); R=G.RasterReference;
        assert(~isempty(R) && isprop(R,'XWorldLimits') && ...
            isprop(R,'YWorldLimits'),'Survey %d missing planar coordinates.',id);
        [sourceX,~]=intrinsicToWorld(R,double(nativeCols),ones(numel(nativeCols),1));
        [~,sourceY]=intrinsicToWorld(R,ones(numel(nativeRows),1),double(nativeRows));
        sourceX=double(sourceX(:));sourceY=double(sourceY(:));
        sourceUnit='original_local_metres';
    end
    inputTiff=sprintf('%d.tif',id);
    metadata=struct('survey',id,'reference',refID, ...
        'originalRows',fullRows,'originalCols',fullCols, ...
        'previewStep',step,'sourceUnit',sourceUnit, ...
        'sourceTiff',inputTiff,'trainingSource',trainingSource, ...
        'classCodes',{{'0 NoData','1 Ice','2 Pond','3 Open water', ...
                        '4 Uncertain','5 Ship'}}, ...
        'trainedFromManualAnnotations',true, ...
        'nTrees',nTrees,'minLeafSize',minLeafSize, ...
        'confidenceThreshold',confidenceThreshold, ...
        'waterBoundaryBuffer',waterBoundaryBuffer);
    trainingLabels=labels;
    oceanExtentMask=logical(annotation.openWaterArea);
    annotationShipMask=logical(annotation.shipMask);
    dst=fullfile(outDir,sprintf('%d_colocated_class.mat',id));
    modelDst=fullfile(outDir,sprintf('%d_new_RF_model.mat',id));
    save(dst,'classMap','rawMap','confidenceMap', ...
        'probIce','probPond','probWater','validMask','shipMask', ...
        'trainingLabels','oceanExtentMask','annotationShipMask', ...
        'manualWaterArea','allowedWaterArea', ...
        'sourceX','sourceY','nativeRows','nativeCols','H', ...
        'referenceID','sourceMode','metadata','MPF_percent','-v7.3');
    save(modelDst,'RF','activeClasses','nTrees','minLeafSize','step','-v7.3');

    summary.IcePixels(i)=iceCount;
    summary.PondPixels(i)=pondCount;
    summary.OpenWaterPixels(i)=waterCount;
    summary.MPF_percent(i)=MPF_percent;
    summary.Status(i)="retrained and classified";
    fprintf('NEW classification: %s | MPF %.2f%% | %.1f s\n', ...
        dst,MPF_percent,toc(ticSurvey));
end

inventoryFile=fullfile(outDir,'A07_classification_inventory.csv');
writetable(summary,inventoryFile);
fprintf('\nSaved inventory: %s\n',inventoryFile);
fprintf('Source TIFFs, annotations, A06 transforms and older RF results unchanged.\n');
disp(summary);

%% LOCAL FUNCTION: load the EXACT packaged human annotation for this survey
function [a,path]=findManualAnnotations(annotationDir,id,fullSize,~)
    path=fullfile(annotationDir,sprintf('%d_annotations.mat',id));
    a=[];
    if ~isfile(path), return; end
    L=load(path,'annotation');
    assert(isfield(L,'annotation'), ...
        'Packaged manual annotation missing annotation struct: %s',path);
    b=L.annotation;
    assert(all(isfield(b,{'labels','previewStep','fullSize'})), ...
        'Incomplete manual annotation: %s',path);
    step=double(b.previewStep);
    assert(isscalar(step) && step>=1 && step==fix(step), ...
        'Invalid manual previewStep in %s',path);
    assert(isequal(double(b.fullSize(:)),double(fullSize(:))), ...
        'Annotation full raster dimensions differ for survey %d.',id);
    assert(isequal(size(b.labels), ...
        [numel(1:step:fullSize(1)),numel(1:step:fullSize(2))]), ...
        'Annotation preview dimensions differ for survey %d.',id);
    assert(any(b.labels(:)==1) && any(b.labels(:)==2), ...
        'Manual annotation missing required ice/pond labels for %d.',id);
    a=b;
    fprintf('LOADED PACKAGED MANUAL ANNOTATIONS: %s\n',path);
end
