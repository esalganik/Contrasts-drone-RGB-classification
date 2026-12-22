%% A08_plot_colocated_optical_classes.m
% FINAL FLOE-RELATIVE CLASSIFICATION FIGURES
% Optical and newly RETRAINED RF classification for each visit, using the same
% original-pixel -> final-coordinate matrices as A06. No refitting/warping.
% Each panel is one survey. Rows: optical / RF classification.
% Survey 13 is shown alongside 11/12, but is a DIFFERENT ice floe.
% 11/12 share coordinate limits; 13 retains its independent local limits.
clear; close all

%% SETTINGS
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
classDir = fullfile(projectDir,'output','A07_classification');
% Only display surveys confirmed to be newly retrained by the latest A07.
inventoryPath = fullfile(classDir,'A07_classification_inventory.csv');
assert(isfile(inventoryPath),'Run corrected A07 before A08.');
inv = readtable(inventoryPath,'TextType','string');
assert(all(ismember({'Survey','Status'},inv.Properties.VariableNames)), ...
    'Invalid A07 inventory. Rerun corrected A07.');
newlyClassifiedIDs = inv.Survey(inv.Status=="retrained and classified");
figDir = fullfile(projectDir,'output','A08_optical_classification');
if ~isfolder(figDir), mkdir(figDir); end
DPI = 250;

% Classes: 0 NoData, 1 ice, 2 pond, 3 open water, 4 uncertain, 5 ship.
% Each color is RGB in [0 1].
classColors = [1 1 1; ...           % 0 outside/NoData
               0.88 0.91 0.92; ...  % 1 ice
               0.10 0.53 0.84; ...  % 2 pond
               0.06 0.15 0.26; ...  % 3 water
               0.72 0.58 0.69; ...  % 4 uncertain
               0.90 0.36 0.23];     % 5 ship

IDs = [11 12 13 21 22 23 24 31 32 33 34]';
registryFile = fullfile(projectDir,'input','A06_final_transformations.mat');
Q = load(registryFile,'IDs','H','special21');
assert(isequal(Q.IDs(:),IDs),'Unexpected A06 registry survey order.');

% Read class previews and optical RGB from EXACT SAME pixel indices.
V = cell(numel(IDs),1);
for k=1:numel(IDs)
    id = IDs(k);
    if ~ismember(id,newlyClassifiedIDs)
        warning('Skipping survey %d: not newly classified by A07.',id);
        continue
    end
    p = fullfile(classDir,sprintf('%d_colocated_class.mat',id));
    if ~isfile(p)
        warning('Skipping %d (missing A07 class MAT).',id);
        continue
    end
    S=load(p);
    assert(max(abs(S.H(:)-reshape(Q.H(:,:,k),[],1)))<1e-8, ...
        'Survey %d: class map registry differs from A06.',id);

    file=fullfile(tiffDir,sprintf('%d.tif',id));
    assert(isfile(file),'Missing GeoTIFF %s',file);
    stride = S.metadata.previewStep;
    I=imread(file,'PixelRegion', ...
        {[1 stride S.metadata.originalRows], ...
         [1 stride S.metadata.originalCols]});
    rgb=I(:,:,1:3);
    valid = logical(S.validMask);
    cls = S.classMap;
    assert(size(rgb,1)==size(cls,1) && size(rgb,2)==size(cls,2), ...
        'RGB/classification grid mismatch for %d.',id);
    assert(all(cls(:)<=5),'Unexpected class code for %d.',id);
    crgb=reshape(classColors(double(cls(:))+1,:),size(cls,1),size(cls,2),3);
    % Surface texture uses original image grid; do not shift these pixel
    % coordinates independently of their classifications.
    X=S.sourceX(:); Y=S.sourceY(:); H=S.H;
    % Coordinates of the upper-left / upper-right / lower-left / lower-right
    % PREVIEW PIXEL CENTERS in native source units, mapped by A06 H.
    origin=[X(1) Y(1); X(end) Y(1); X(1) Y(end); X(end) Y(end)];
    P=(H*[origin ones(4,1)]')';
    corners=P(:,1:2);
    V{k}=struct('id',id,'rgb',rgb,'crgb',crgb, ...
        'valid',valid,'corners',corners, ...
        'mpf',S.MPF_percent);
    fprintf('Loaded survey %d: RGB and class grid %dx%d\n', ...
        id,size(cls,1),size(cls,2));
end

plotFloe([11 12 13], 'Floe1_ABC', V,IDs,figDir,DPI,classColors);
plotFloe([21 22 23 24],'Floe2_ABCD',V,IDs,figDir,DPI,classColors);
plotFloe([31 32 33 34],'Floe3_ABCD',V,IDs,figDir,DPI,classColors);
fprintf('\nA08 finished. TIFF, annotations and transformations unchanged.\n');

%% LOCAL FUNCTIONS
function plotFloe(group,label,V,IDs,figDir,DPI,classColors)
    indices=nan(numel(group),1);
    for i=1:numel(group)
        indices(i)=find(IDs==group(i),1);
    end
    has=cellfun(@(v)~isempty(v),V(indices));
    if ~any(has)
        warning('No classifications available for %s.',label);return
    end

    % Coordinate limits shared only among visits of the SAME ice floe.
    % Survey 13 is a DIFFERENT floe and keeps its own original coordinates.
    sharedIndices = find(has);
    if any(group==13) && numel(group)>1
        sharedIndices = find(has & group(:)~=13);
    end
    if isempty(sharedIndices)
        sharedIndices=find(has);
    end
    P=[];
    for i=sharedIndices(:)'
        P=[P; V{indices(i)}.corners]; %#ok<AGROW>
    end
    [xxShared,yyShared] = paddedLimits(P);

    n=numel(group);
    fig=figure('Color','w','Units','inches', ...
        'Position',[1 1 max(12,n*4.05) 6.6]);
    tl=tiledlayout(fig,2,n,'TileSpacing','compact','Padding','compact');

    % Short figure heading; put no long descriptions above the panels.
    switch label
        case 'Floe1_ABC'
            heading='Floe 1 | Optical (top) and classification (bottom)';
        case 'Floe2_ABCD'
            heading='Floe 2 | Optical (top) and classification (bottom)';
        otherwise
            heading='Floe 3 | Optical (top) and classification (bottom)';
    end
    title(tl,heading,'FontWeight','normal','FontSize',11);
    legendAx=[];

    for i=1:n
        k=indices(i);
        id=group(i);
        [xx,yy]=individualLimits(id,k,V,xxShared,yyShared);
        coordText = coordinateDescription(id);

        % Upper row: optical orthomosaic.
        a=nexttile(tl,i); hold(a,'on');box(a,'on');
        if ~isempty(V{k}), surfaceLayer(a,V{k},V{k}.rgb); end
        formatAx(a,xx,yy);
        title(a,sprintf('%d | %s',id,coordText), ...
            'FontWeight','normal','FontSize',9,'Interpreter','none');
        if i==1, ylabel(a,'Local y (m)');end

        % Lower row: classification computed from the same raw TIFF pixels.
        b=nexttile(tl,n+i);hold(b,'on');box(b,'on');
        if ~isempty(V{k})
            surfaceLayer(b,V{k},V{k}.crgb);
            title(b,sprintf('%d | MPF %.1f%%', ...
                id,V{k}.mpf),'FontWeight','normal','FontSize',9);
        else
            text(b,0.5,0.5,'No new RF classification', ...
                'Units','normalized','HorizontalAlignment','center');
            title(b,sprintf('%d | No RF map',id), ...
                'FontWeight','normal','FontSize',9);
        end
        formatAx(b,xx,yy);
        if i==1, legendAx=b; end
        xlabel(b,'Local x (m)');
        if i==1, ylabel(b,'Local y (m)');end
    end

    % One self-explanatory classification legend for the whole figure.
    % The classification uses 0 NoData, 1 ice, 2 pond, 3 open water,
    % 4 uncertain and 5 ship. NoData/outside is intentionally white.
    % Do not request another tile: that replaces an existing plot.
    % Anchor the shared legend to the first classification panel.
    axLegend=legendAx;
    legendHandles=gobjects(1,6);
    classNames={'Outside / NoData','Ice','Melt pond', ...
        'Open water','Uncertain','Ship'};
    for c=1:6
        legendHandles(c)=patch(axLegend,NaN,NaN,classColors(c,:), ...
            'EdgeColor',[0.35 0.35 0.35], ...
            'DisplayName',classNames{c});
    end
    lg=legend(axLegend,legendHandles,classNames, ...
        'Orientation','horizontal','Box','off','FontSize',9);
    lg.Layout.Tile='south';

    dst=fullfile(figDir,sprintf('A08_%s_optical_classification.png',label));
    drawnow;
    exportgraphics(fig,dst,'Resolution',DPI);
    assert(isfile(dst),'Failed to save %s',dst);
    fprintf('SAVED: %s\n',dst);
    close(fig);
end

function [xx,yy]=individualLimits(id,k,V,xxShared,yyShared)
    if id==13 && ~isempty(V{k})
        % A separate floe cannot share a physically meaningful common local
        % position with 11/12. It is included in the SAME FIGURE, not warped.
        [xx,yy]=paddedLimits(V{k}.corners);
    else
        xx=xxShared; yy=yyShared;
    end
end

function [xx,yy]=paddedLimits(P)
    xx=[min(P(:,1)),max(P(:,1))];
    yy=[min(P(:,2)),max(P(:,2))];
    pad=0.02*max([diff(xx),diff(yy)]);
    xx=xx+[-pad pad]; yy=yy+[-pad pad];
end

function description=coordinateDescription(id)
    % Brief, accurate captions for the FINAL frozen A06 transformations.
    switch id
        case 11
            description='Revised map to original 11';
        case 12
            description='Registered to 11';
        case 13
            description='Separate floe';
        case 21
            description='Registered to 22';
        case {23,24}
            description='Manually registered to 22';
        case {22,31}
            description='Reference';
        otherwise
            description='Original coordinates';
    end
end

function surfaceLayer(ax,V,rgb)
    C=V.corners;
    X=[C(1,1) C(2,1);C(3,1) C(4,1)];
    Y=[C(1,2) C(2,2);C(3,2) C(4,2)];
    h=surface(ax,X,Y,zeros(2),rgb, ...
        'FaceColor','texturemap','EdgeColor','none');
    set(h,'AlphaData',double(V.valid),'FaceAlpha','texturemap', ...
        'AlphaDataMapping','none');
end

function formatAx(ax,xx,yy)
    view(ax,2);set(ax,'YDir','normal');axis(ax,'image');
    xlim(ax,xx);ylim(ax,yy);grid(ax,'off');
    set(ax,'FontSize',9);
end
