%% A14_plot_optical_classification_from_netcdf.m
% PS149 / CONTRASTS: Reproduce A08-style RGB/classification panel figures
% using ONLY final A12 NetCDF files (no original TIFF, A07 MAT, A06 registry).
% A08 figure layout, class palette, MPF captions, shared floe limits.
% The maps are on the final 10-cm floe-relative grid, not the native A08 grid.
% INPUT: output/A12_netcdf_with_sites/*.nc
% OUTPUT: output/A14_netcdf_optical_classification/*.png
% READ-ONLY for all NetCDF files.
clear; close all;

%% Settings
scriptDir = fileparts(mfilename('fullpath'));
repoDir = fileparts(scriptDir);
ncDir = fullfile(repoDir,'output','A12_netcdf_with_sites');
figDir = fullfile(repoDir,'output','A14_netcdf_optical_classification');
if ~isfolder(figDir), mkdir(figDir); end
DPI = 250;
maxPreviewDimension = 1800; % Limits RAM and reproduces convenient A08-sized panels

IDs = [11 12 13 21 22 23 24 31 32 33 34];
classColors = [1 1 1; ...           % 0 Outside/NoData
               .88 .91 .92; ...     % 1 Ice
               .10 .53 .84; ...     % 2 Melt pond
               .06 .15 .26; ...     % 3 Open water
               .72 .58 .69; ...     % 4 Uncertain
               .90 .36 .23];       % 5 Ship

D = cell(numel(IDs),1);
for k=1:numel(IDs)
    id = IDs(k);
    f = fullfile(ncDir,sprintf( ...
        'PS149_survey_%d_RGB_classification_sites_10cm.nc',id));
    assert(isfile(f),'Final A12 NetCDF missing: %s',f);
    x = double(ncread(f,'x')); x=x(:);
    y = double(ncread(f,'y')); y=y(:);
    assert(numel(x)>1 && numel(y)>1,'Invalid x/y for survey %d',id);
    assert(all(diff(x)>0) && all(diff(y)>0), ...
        'A14 expects increasing x/y from the A09 10-cm exporter (survey %d).',id);
    nx=numel(x); ny=numel(y);
    step=max(1,ceil(max(nx,ny)/maxPreviewDimension));
    xi=1:step:nx; yi=1:step:ny;
    counts=[numel(yi) numel(xi)];
    rgb=zeros([counts 3],'uint8');
    channels={'red','green','blue'};
    for c=1:3
        a=ncread(f,channels{c},[1 1],counts,[step step]);
        assert(isequal(size(a),counts), ...
            'RGB variable %s dimensions wrong for survey %d',channels{c},id);
        if isa(a,'uint8')
            rgb(:,:,c)=a;
        elseif isfloat(a) && all(isfinite(a(:))) && ...
                all(a(:)>=0 & a(:)<=1)
            rgb(:,:,c)=uint8(round(a*255));
        else
            rgb(:,:,c)=uint8(a);
        end
    end
    cls=uint8(ncread(f,'class',[1 1],counts,[step step]));
    assert(isequal(size(cls),counts) && all(cls(:)<=5), ...
        'Unexpected class data in survey %d',id);
    % A09 class code 0 denotes outside/NoData. Match A08's white background.
    valid=cls~=0;
    % Convert invalid RGB pixels to white without relying on alpha support.
    for c=1:3
        a=rgb(:,:,c); a(~valid)=255; rgb(:,:,c)=a;
    end
    lookup=uint8(round(255*classColors));
    crgb=zeros([counts 3],'uint8');
    for c=1:3
        crgb(:,:,c)=reshape(lookup(double(cls)+1,c),counts);
    end
    originalMPF=NaN;
    try
        originalMPF=double(ncreadatt(f,'/','A07_native_mpf_percent'));
    catch
        % Fall back to the full 10-cm classification's archived statistic.
        try
            originalMPF=double(ncreadatt(f,'/','mpf_10cm_nearest_percent'));
        catch
            warning('Survey %d has no MPF metadata; caption will show N/A.',id);
        end
    end
    D{k}=struct('id',id,'rgb',rgb,'crgb',crgb, ...
        'xRange',[x(1) x(end)],'yRange',[y(1) y(end)], ...
        'mpf',originalMPF,'step',step);
    fprintf('Survey %d: read %d x %d preview from NetCDF (stride %d)\n', ...
        id,counts(1),counts(2),step);
end

plotGroup([11 12 13],'Floe1_ABC',IDs,D,figDir,DPI,classColors);
plotGroup([21 22 23 24],'Floe2_ABCD',IDs,D,figDir,DPI,classColors);
plotGroup([31 32 33 34],'Floe3_ABCD',IDs,D,figDir,DPI,classColors);
fprintf('\nA14 finished: A08-style figures reproduced from final A12 NetCDF only.\n');

%% Local functions
function plotGroup(group,label,IDs,D,figDir,DPI,classColors)
    ix=arrayfun(@(id)find(IDs==id,1),group);
    % Like A08, Floe 1 surveys 11 and 12 share limits, while 13 has a
    % separate local coordinate frame and receives independent limits.
    common=ix;
    if ismember(13,group),common=ix(group~=13);end
    xmin=Inf; xmax=-Inf; ymin=Inf; ymax=-Inf;
    for k=common
        v=D{k};
        xmin=min(xmin,v.xRange(1)); xmax=max(xmax,v.xRange(2));
        ymin=min(ymin,v.yRange(1)); ymax=max(ymax,v.yRange(2));
    end
    [xxShared,yyShared]=padLimits([xmin xmax],[ymin ymax]);
    n=numel(group);
    fig=figure('Color','w','Units','inches', ...
        'Position',[1 1 max(12,n*4.05) 6.6]);
    t=tiledlayout(fig,2,n,'TileSpacing','compact','Padding','compact');
    title(t,sprintf('Floe %d | Optical (top) and classification (bottom)', ...
        floor(group(1)/10)), 'FontWeight','normal','FontSize',11);
    legendAx=[];
    for j=1:n
        id=group(j); v=D{ix(j)};
        if id==13
            [xx,yy]=padLimits(v.xRange,v.yRange);
        else
            xx=xxShared; yy=yyShared;
        end
        ax=nexttile(t,j);
        drawImage(ax,v.rgb,v.xRange,v.yRange,xx,yy);
        title(ax,sprintf('%d | %s',id,coordinateDescription(id)), ...
            'FontWeight','normal','FontSize',9,'Interpreter','none');
        if j==1,ylabel(ax,'Local y (m)');end

        ax=nexttile(t,n+j);
        drawImage(ax,v.crgb,v.xRange,v.yRange,xx,yy);
        if isfinite(v.mpf)
            title(ax,sprintf('%d | MPF %.1f%%',id,v.mpf), ...
                'FontWeight','normal','FontSize',9);
        else
            title(ax,sprintf('%d | MPF unavailable',id), ...
                'FontWeight','normal','FontSize',9);
        end
        xlabel(ax,'Local x (m)');
        if j==1, ylabel(ax,'Local y (m)'); legendAx=ax;end
    end
    names={'Outside / NoData','Ice','Melt pond', ...
        'Open water','Uncertain','Ship'};
    h=gobjects(1,6);
    for c=1:6
        h(c)=patch(legendAx,NaN,NaN,classColors(c,:), ...
            'EdgeColor',[.35 .35 .35], 'DisplayName',names{c});
    end
    lg=legend(legendAx,h,names,'Orientation','horizontal', ...
        'Box','off','FontSize',9);
    lg.Layout.Tile='south';
    outfile=fullfile(figDir,sprintf('A14_%s_optical_classification_from_NC.png',label));
    drawnow;
    exportgraphics(fig,outfile,'Resolution',DPI);
    fprintf('SAVED: %s\n',outfile);
    close(fig);
end

function drawImage(ax,rgb,xr,yr,xx,yy)
    image(ax,xr,yr,rgb);
    view(ax,2);
    set(ax,'YDir','normal','FontSize',9);
    axis(ax,'image');
    xlim(ax,xx);ylim(ax,yy);grid(ax,'off');box(ax,'on');
end

function [xx,yy]=padLimits(xr,yr)
    pad=.02*max([diff(xr),diff(yr)]);
    xx=xr+[-pad pad]; yy=yr+[-pad pad];
end

function txt=coordinateDescription(id)
    switch id
        case 11,txt='Revised map to original 11';
        case 12,txt='Registered to 11';
        case 13,txt='Separate floe';
        case 21,txt='Registered to 22';
        case {23,24},txt='Manually registered to 22';
        case {22,31},txt='Reference';
        otherwise,txt='Original coordinates';
    end
end
