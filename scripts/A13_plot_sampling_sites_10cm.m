%% A13_plot_sampling_sites_10cm.m
% PS149 / CONTRASTS: named sampling sites near their actual positions.
% All site names shown, small markers and text, collision-aware local layout.
% Short leader arrows are drawn only when the text cannot sit next to a point.
% READ ONLY for input A12 NetCDFs. Saves figure PNGs only.
clear; close all;

%% USER SETTINGS
scriptDir = fileparts(mfilename('fullpath'));
repoDir = fileparts(scriptDir);
ncDir = fullfile(repoDir,'output','A12_netcdf_with_sites');
figDir = fullfile(repoDir,'output','A13_sampling_site_maps');
if ~isfolder(figDir), mkdir(figDir); end
surveyIDs = [11 12 13 21 22 23 24 31 32 33 34];
maxPreviewDimension = 2400;
saveFigures = true;
figureDPI = 300;
figureSize_px = [1750 1350];
labelFontSize = 4.5;         % Smaller labels than previous A13
markerArea_pt2 = 9;         % Small circles, scatter area in points^2
labelGap_px = 8;            % Desired initial gap from site marker
maxSearchRadius_px = 125;   % Only crowded sites should need this
showLeaderAfter_px = 15;    % Short arrows only for displaced labels

allIDs = [11 12 13 21 22 23 24 31 32 33 34];
allStations = ["1a" "1b" "1c" "2a" "2b" "2c" "2d" "3a" "3b" "3c" "3d"];
% Subtle colours by site type (visualisation only, no legend).
colors = [0.00 .64 .82; .93 .41 .13; .83 .60 .09; ...
          .58 .38 .76; .13 .59 .32; .33 .35 .37];

for k=1:numel(surveyIDs)
    id=surveyIDs(k);
    station=allStations(allIDs==id);
    file=fullfile(ncDir,sprintf( ...
        'PS149_survey_%d_RGB_classification_sites_10cm.nc',id));
    assert(isfile(file),'Missing A12 NetCDF: %s',file);

    x=double(ncread(file,'x')); x=x(:);
    y=double(ncread(file,'y')); y=y(:);
    assert(numel(x)>1 && numel(y)>1,'Invalid x/y coordinates.');
    ncol=numel(x); nrow=numel(y);
    step=max(1,ceil(max(ncol,nrow)/maxPreviewDimension));
    ci=1:step:ncol; ri=1:step:nrow;
    counts=[numel(ri) numel(ci)];
    rgb=zeros([counts 3],'uint8');
    bands={'red','green','blue'};
    for c=1:3
        b=ncread(file,bands{c},[1 1],counts,[step step]);
        assert(isequal(size(b),counts),'Unexpected %s dimensions.',bands{c});
        if isa(b,'uint8')
            rgb(:,:,c)=b;
        elseif isfloat(b) && all(isfinite(b(:))) && ...
                all(b(:)>=0 & b(:)<=1)
            rgb(:,:,c)=uint8(round(255*b));
        else
            rgb(:,:,c)=uint8(b);
        end
    end
    sx=double(ncread(file,'site_x')); sx=sx(:);
    sy=double(ncread(file,'site_y')); sy=sy(:);
    names=readSiteNames(file,numel(sx));
    assert(numel(sy)==numel(sx),'Site coordinate length mismatch.');
    n=numel(sx);
    categories=zeros(n,1);
    for j=1:n, categories(j)=siteCategory(names(j)); end

    xmin=min(x); xmax=max(x); ymin=min(y); ymax=max(y);
    W=xmax-xmin; H=ymax-ymin;
    % Include modest peripheral space, not distant columns of labels.
    px=.09*W; py=.075*H;
    limX=[xmin-px xmax+px]; limY=[ymin-py ymax+py];
    inside=isfinite(sx) & isfinite(sy) & ...
           sx>=xmin & sx<=xmax & sy>=ymin & sy<=ymax;
    finite=isfinite(sx) & isfinite(sy);

    fig=figure('Color','w','Name',sprintf('Survey %d site positions',id), ...
        'Position',[60 60 figureSize_px],'InvertHardcopy','off');
    ax=axes(fig,'Position',[.085 .075 .875 .86]);
    image(ax,[x(ci(1)) x(ci(end))],[y(ri(1)) y(ri(end))],rgb);
    set(ax,'YDir','normal','FontSize',10,'LineWidth',.7, ...
        'TickDir','out','Box','on','Layer','top');
    axis(ax,'image'); hold(ax,'on');
    xlim(ax,limX); ylim(ax,limY);
    xlabel(ax,'Floe-relative x (m)','FontSize',10);
    ylabel(ax,'Floe-relative y (m)','FontSize',10);
    title(ax,sprintf('PS149  |  Station %s  |  Survey %d',station,id), ...
        'FontSize',12,'FontWeight','normal');

    % Keep all physical markers, even where we have very close groups.
    for c=1:6
        ii=inside & categories==c;
        if any(ii)
            scatter(ax,sx(ii),sy(ii),markerArea_pt2,colors(c,:), ...
                'filled','MarkerEdgeColor','w','LineWidth',.35, ...
                'HandleVisibility','off');
        end
    end

    % Estimate scale in data units per displayed pixel. MATLAB axis image
    % may letterbox axes: use the smaller of the two figure-axis scales.
    drawnow;
    ap=getpixelposition(ax);
    dataPerPixel=max(diff(limX)/ap(3),diff(limY)/ap(4));
    gap=labelGap_px*dataPerPixel;
    radii=unique([gap (gap+[7 15 25 40 60 85 115]*dataPerPixel)]);
    radii=radii(radii<=maxSearchRadius_px*dataPerPixel + gap);
    % Label candidates in all compass directions, with horizontal bias.
    dirs=[0 pi 3*pi/2 pi/2 pi/4 3*pi/4 5*pi/4 7*pi/4 ...
          pi/8 7*pi/8 9*pi/8 15*pi/8];

    % Create text objects invisibly to obtain actual rendered extents.
    % Their positions are later chosen by rectangle-overlap testing.
    tx=gobjects(n,1);
    widths=zeros(n,1); heights=zeros(n,1);
    for j=find(finite(:))'
        label=char(strip(names(j)));
        if isempty(label), label=sprintf('Site %d',j); end
        if ~inside(j), label=[label ' (outside)']; end
        tx(j)=text(ax,0,0,label,'FontSize',labelFontSize, ...
            'FontWeight','normal','Interpreter','none', ...
            'Color',colors(categories(j),:),'BackgroundColor','none', ...
            'Margin',.5,'HorizontalAlignment','left', ...
            'VerticalAlignment','middle','Clipping','on', ...
            'Visible','off','HandleVisibility','off');
    end
    drawnow;
    for j=find(finite(:))'
        ex=get(tx(j),'Extent');
        widths(j)=ex(3); heights(j)=ex(4);
        % Some MATLAB releases report a zero extent for invisible text.
        if widths(j)<=0 || heights(j)<=0
            set(tx(j),'Visible','on'); drawnow;
            ex=get(tx(j),'Extent');
            widths(j)=ex(3); heights(j)=ex(4);
            set(tx(j),'Visible','off');
        end
    end

    % Dense regions are placed first, to reduce displacement around groups.
    valid=find(finite);
    localCrowding=zeros(n,1);
    neighbourRadius=65*dataPerPixel;
    for j=valid(:)'
        localCrowding(j)=sum(hypot(sx(valid)-sx(j), ...
            sy(valid)-sy(j))<neighbourRadius)-1;
    end
    [~,order]=sortrows([-localCrowding(valid),-widths(valid)]);
    placeOrder=valid(order);
    rectangles=zeros(0,4); % [xmin ymin xmax ymax] for placed labels
    labelRect=nan(n,4);
    displacement=nan(n,1);
    leaders=gobjects(0);

    % Keep labels inside axes; image features remain visible where possible.
    border=4*dataPerPixel;
    reserve=[limX(1)+border limY(1)+border ...
             limX(2)-border limY(2)-border];
    for j=reshape(placeOrder,1,[])
        w=widths(j); h=heights(j);
        % A few TAB sites are beyond the image; place their text near the
        % nearest map edge rather than allowing it to disappear off canvas.
        anchorX=min(max(sx(j),reserve(1)+w/2),reserve(3)-w/2);
        anchorY=min(max(sy(j),reserve(2)+h/2),reserve(4)-h/2);
        bestScore=Inf; bestRect=[];
        for r=radii
            for a=dirs
                % Position the *centre* of the candidate text rectangle.
                cx=anchorX+r*cos(a);
                cy=anchorY+r*sin(a);
                rect=[cx-w/2 cy-h/2 cx+w/2 cy+h/2];
                if rect(1)<reserve(1) || rect(2)<reserve(2) || ...
                        rect(3)>reserve(3) || rect(4)>reserve(4)
                    continue
                end
                % Avoid covering any site marker, including its own.
                q=valid(inside(valid));
                pad=3*dataPerPixel;
                onMarker=any(sx(q)>rect(1)-pad & sx(q)<rect(3)+pad & ...
                             sy(q)>rect(2)-pad & sy(q)<rect(4)+pad);
                if onMarker, continue; end
                if ~isempty(rectangles)
                    overlap=rectangles(:,1)<rect(3)+pad & ...
                            rectangles(:,3)>rect(1)-pad & ...
                            rectangles(:,2)<rect(4)+pad & ...
                            rectangles(:,4)>rect(2)-pad;
                    if any(overlap),continue;end
                end
                % Prefer closest position and a minimal white area over ice.
                % A small right/left offset is less visually disruptive.
                score=r/dataPerPixel + 2.5*abs(sin(a));
                if score<bestScore
                    bestScore=score; bestRect=rect;
                end
            end
            if ~isempty(bestRect), break; end
        end
        if isempty(bestRect)
            % Cannot fit another text box without overlap. Keep every
            % label, but identify these hard cases explicitly in console.
            % Search a finer, larger radius, allowing a small border overflow.
            for r=(maxSearchRadius_px+10):10:250
                rr=r*dataPerPixel;
                for a=linspace(0,2*pi,32)
                    cx=anchorX+rr*cos(a); cy=anchorY+rr*sin(a);
                    rect=[cx-w/2 cy-h/2 cx+w/2 cy+h/2];
                    if rect(1)<limX(1) || rect(2)<limY(1) || ...
                            rect(3)>limX(2) || rect(4)>limY(2), continue; end
                    if ~isempty(rectangles)
                        overlap=rectangles(:,1)<rect(3)+2*dataPerPixel & ...
                                rectangles(:,3)>rect(1)-2*dataPerPixel & ...
                                rectangles(:,2)<rect(4)+2*dataPerPixel & ...
                                rectangles(:,4)>rect(2)-2*dataPerPixel;
                        if any(overlap),continue;end
                    end
                    bestRect=rect; break;
                end
                if ~isempty(bestRect),break;end
            end
        end
        if isempty(bestRect)
            warning('Survey %d site %d: insufficient label space; place manually.',id,j);
            % Last resort: directly next to its marker (may overlap).
            bestRect=[anchorX+gap anchorY anchorX+gap+w anchorY+h];
        end
        rectangles(end+1,:)=bestRect; %#ok<SAGROW>
        labelRect(j,:)=bestRect;
        displacement(j)=hypot(mean(bestRect([1 3]))-sx(j), ...
                              mean(bestRect([2 4]))-sy(j));
        % Semi-transparent white background covering the label rectangle.
hBg = patch(ax, ...
    [bestRect(1) bestRect(3) bestRect(3) bestRect(1)], ...
    [bestRect(2) bestRect(2) bestRect(4) bestRect(4)], ...
    'w', ...
    'FaceAlpha',0.55, ...
    'EdgeColor','none', ...
    'HandleVisibility','off');

% Position the text above its background.
set(tx(j),'Position',[bestRect(1) mean(bestRect([2 4])) 0], ...
    'Visible','on');

uistack(tx(j),'top');
    end

    % Draw short, understated leaders only where text is displaced.
    for j=find(inside(:))'
        rect=labelRect(j,:);
        if any(isnan(rect)),continue;end
        tipX=max(rect(1),min(sx(j),rect(3)));
        tipY=max(rect(2),min(sy(j),rect(4)));
        dx=tipX-sx(j); dy=tipY-sy(j);
        d=hypot(dx,dy);
        if d>showLeaderAfter_px*dataPerPixel
            % Direction toward nearest label edge, no long cross-map arrows.
            quiver(ax,sx(j),sy(j),dx,dy,0, ...
                'Color',[.33 .33 .33],'LineWidth',.45, ...
                'MaxHeadSize',.3,'HandleVisibility','off');
        end
    end

    % Keep exact site markers above the short leaders.
    for c=1:6
        ii=inside & categories==c;
        if any(ii)
            scatter(ax,sx(ii),sy(ii),markerArea_pt2,colors(c,:), ...
                'filled','MarkerEdgeColor','w','LineWidth',.35, ...
                'HandleVisibility','off');
        end
    end
    fprintf('Survey %d: %d sites, %d within map bbox, %d outside. Max label offset %.1f m.\n', ...
        id,n,nnz(inside),nnz(~inside),max(displacement,[],'omitnan'));
    if saveFigures
        out=fullfile(figDir,sprintf('A13_survey_%d_sampling_sites.png',id));
        exportgraphics(fig,out,'Resolution',figureDPI);
        fprintf('  Saved: %s\n',out);
    end
end
fprintf('\nA13 finished. No NetCDF input files were modified.\n');

%% LOCAL FUNCTIONS
function c=siteCategory(name)
    s=lower(char(name));
    if contains(s,'rov') || contains(s,'underwater')
        c=1;
    elseif contains(s,'cor') || contains(s,'core') || contains(s,'drill')
        c=2;
    elseif contains(s,'radiat') || contains(s,'light') || contains(s,'albedo')
        c=3;
    elseif contains(s,'meteo') || contains(s,'simba') || ...
            contains(s,'buoy') || contains(s,'weather') || contains(s,'imb')
        c=4;
    elseif contains(s,'pond') || contains(s,'snow')
        c=5;
    else
        c=6;
    end
end

function names=readSiteNames(path,n)
    raw=ncread(path,'site_name');
    if isstring(raw)
        names=raw(:);
    elseif iscell(raw)
        names=string(raw(:));
    else
        raw=char(raw);
        if size(raw,2)==n
            names=string(cellstr(raw'));
        elseif size(raw,1)==n
            names=string(cellstr(raw));
        else
            error('Cannot identify site_name dimensions in %s',path);
        end
    end
    names=strip(names(:));
    assert(numel(names)==n,'Site names and site coordinates mismatch');
end
