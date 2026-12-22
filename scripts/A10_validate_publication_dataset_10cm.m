%% A10_validate_publication_dataset_10cm.m
% READ-ONLY audit of merged optical RGB + class NetCDFs at 10 cm.
% Validates class pixels against the frozen A06 transform and A07 map;
% checks that RGB and class use identical dimensions and x/y grid.
% Does NOT independently assess surface class accuracy or registration RMSE.
clear;
scriptDir=fileparts(mfilename('fullpath'));
repoDir=fileparts(scriptDir);
outDir=fullfile(repoDir,'output','A09_netcdf_10cm');
reportDir=fullfile(repoDir,'output','A10_publication_audit_10cm');
if ~isfolder(reportDir),mkdir(reportDir);end
sourceDir=fullfile(repoDir,'input','orthomosaics');
if ~isfile(fullfile(sourceDir,'11.tif'))
    sourceDir = getenv('PS149_TIFF_DIR');
end

assert(~isempty(sourceDir) && isfile(fullfile(sourceDir,'11.tif')), ...
    'Set PS149_TIFF_DIR to the directory containing the original TIFFs.');
classDir=fullfile(repoDir,'output','A07_classification');
Q=load(fullfile(repoDir,'input','A06_final_transformations.mat'), ...
    'IDs','refIDs','H','sourceMode');
ids=[11 12 13 21 22 23 24 31 32 33 34]';
refs=[11 11 13 22 22 22 22 31 31 31 31]';
res=0.10;tile=512;
n=numel(ids);
Audit=table(ids,refs,repmat("NOT_CHECKED",n,1),repmat("",n,1), ...
    nan(n,1),nan(n,1),nan(n,1),nan(n,1),nan(n,1), ...
    'VariableNames',{'Survey','Reference','Status','Problems', ...
    'Rows','Cols','NativeMPF_percent','GridMPF_percent','ClassPixelErrors'});
issues=strings(0,1);

for i=1:n
    id=ids(i);problems=strings(0,1);
    file=fullfile(outDir,sprintf('PS149_survey_%d_RGB_classification_10cm.nc',id));
    tif=fullfile(sourceDir,sprintf('%d.tif',id));
    mat=fullfile(classDir,sprintf('%d_colocated_class.mat',id));
    fprintf('\nAUDIT %d\n',id);
    try
        assert(isfile(file)&&isfile(tif)&&isfile(mat),'Missing output or source.');
        q=find(Q.IDs==id,1);
        assert(isscalar(q) && Q.refIDs(q)==refs(i), ...
            'Unexpected A06 registry survey/reference.');
        S=load(mat,'classMap','validMask','metadata','MPF_percent','H','referenceID','nativeRows','nativeCols');
        H=double(Q.H(:,:,q));
        assert(max(abs(double(S.H(:))-H(:)))<1e-9, ...
            'A07 H differs from A06.');
        assert(S.referenceID==refs(i),'A07 reference mismatch.');
        meta=ncinfo(file);
        vars=string({meta.Variables.Name});
        required=["x","y","red","green","blue","class", ...
            "source_to_floe_H"];
        assert(isequal(sort(vars(:)),sort(required(:))), ...
            'Unexpected NetCDF variables or missing required variables.');
        x=double(ncread(file,'x'));x=x(:);
        y=double(ncread(file,'y'));y=y(:);
        nx=numel(x);ny=numel(y);
        assert(nx>1 && ny>1,'Invalid output grid.');
        assert(all(abs(diff(x)-res)<1e-8) && ...
            all(abs(diff(y)-res)<1e-8), ...
            'Grid is not uniformly spaced at 10 cm.');
        assert(max(abs(x/res-round(x/res)))<1e-7 && ...
            max(abs(y/res-round(y/res)))<1e-7, ...
            'Grid is not aligned to the shared floe lattice.');
        assert(double(ncreadatt(file,'/','reference_survey'))==refs(i), ...
            'Wrong reference survey metadata.');
        assert(abs(double(ncreadatt(file,'/','grid_spacing_m'))-res)<1e-12, ...
            'Wrong 10cm spacing attribute.');
        assert(isequal(double(ncread(file,'source_to_floe_H')),H), ...
            'NetCDF H differs from frozen registry.');
        for v = {'red','green','blue','class'}
            vv = meta.Variables(strcmp({meta.Variables.Name},v{1}));
            assert(isequal(double(vv.Size),[ny nx]), ...
                'Raster variable %s dimensions differ from shared y/x grid.',v{1});
        end
        assert(strcmp(string(ncreadatt(file,'/','source_dataset_doi')), ...
            "10.1594/PANGAEA.996057"),'Wrong source DOI.');

        if id==21
            R=[];
        else
            R=georasterinfo(tif).RasterReference;
        end
        ti=imfinfo(tif);nativeH=double(ti(1).Height);
        nativeW=double(ti(1).Width);
        assert(nativeH==double(S.metadata.originalRows) && ...
            nativeW==double(S.metadata.originalCols), ...
            'Source TIFF dimensions disagree with A07.');
        st=double(S.metadata.previewStep);
        rrA07=double(S.nativeRows(:)); ccA07=double(S.nativeCols(:));
        expectedRows=double((1:st:nativeH)');
        expectedCols=double((1:st:nativeW)');
        assert((isequal(rrA07,expectedRows) || isequal(rrA07,flipud(expectedRows))) && ...
               (isequal(ccA07,expectedCols) || isequal(ccA07,flipud(expectedCols))), ...
               'A07 saved pixel mapping is not forward or reversed.');
        row0=rrA07(1); col0=ccA07(1);
        rowStride=rrA07(2)-rrA07(1);
        colStride=ccA07(2)-ccA07(1);
        classCount=zeros(1,6);
        mismatches=0;
        for r0=1:tile:ny
            r1=min(ny,r0+tile-1);
            for c0=1:tile:nx
                c1=min(nx,c0+tile-1);
                cnt=[r1-r0+1 c1-c0+1];
                cls=uint8(ncread(file,'class',[r0 c0],cnt));
                rr=uint8(ncread(file,'red',[r0 c0],cnt));
                gg=uint8(ncread(file,'green',[r0 c0],cnt));
                bb=uint8(ncread(file,'blue',[r0 c0],cnt));
                val=rr~=0 | gg~=0 | bb~=0; % diagnostic only; dark valid RGB may be zero
                assert(all(ismember(unique(cls(:)),uint8(0:5))), ...
                    'Invalid classification code.');
                [XX,YY]=meshgrid(x(c0:c1),y(r0:r1));
                sx=H\[XX(:)';YY(:)';ones(1,numel(XX))];
                if id==21
                    col=reshape(sx(1,:),size(XX));
                    row=reshape(sx(2,:),size(XX));
                else
                    [col,row]=worldToIntrinsic(R, ...
                        reshape(sx(1,:),size(XX)), ...
                        reshape(sx(2,:),size(XX)));
                end
                if id==21
                    % Independent from A09's saved metadata convention:
                    % A07 classified TIFF pixels directly in native order.
                    % Reversed nativeRows/nativeCols metadata do not rotate
                    % the stored classMap, so use native sampled indices.
                    cc=(col-1)/st+1;
                    rrr=(row-1)/st+1;
                else
                    cc=(col-col0)/colStride+1;
                    rrr=(row-row0)/rowStride+1;
                end
                expect=uint8(interp2(double(S.classMap),cc,rrr,'nearest',0));
                % Source alpha filtering is verified in A09. A true black
                % pixel is indistinguishable from RGB fill=(0,0,0).
                % Only compare class where RGB has nonzero signal.
                mismatches=mismatches+nnz((cls~=expect) & val);
                for z=0:5,classCount(z+1)=classCount(z+1)+nnz(cls==z);end
            end
        end
        assert(mismatches==0,'Class grid differs from A07 at %d pixels with RGB signal.',mismatches);
        storedCounts=double(ncreadatt(file,'/','class_counts_0_to_5_10cm'));
        assert(isequal(storedCounts(:),classCount(:)), ...
            'Class-count attribute differs from exported map.');
        gridMPF=100*classCount(3)/max(classCount(2)+classCount(3),1);
        nativeMPF=100*nnz(S.classMap==2)/ ...
            max(nnz(S.classMap==1)+nnz(S.classMap==2),1);
        assert(abs(nativeMPF-double(S.MPF_percent))<1e-5, ...
            'Original A07 MPF differs from class map.');
        assert(abs(nativeMPF-double(ncreadatt(file,'/','A07_native_mpf_percent')))<1e-5, ...
            'A07 MPF metadata differs.');
        assert(abs(gridMPF-double(ncreadatt(file,'/','mpf_10cm_nearest_percent')))<1e-5, ...
            '10cm MPF metadata differs.');
        Audit.Rows(i)=ny;Audit.Cols(i)=nx;
        Audit.NativeMPF_percent(i)=nativeMPF;
        Audit.GridMPF_percent(i)=gridMPF;
        Audit.ClassPixelErrors(i)=mismatches;
        Audit.Status(i)="PASS";
        fprintf('PASS %d: %d x %d; class map 0 errors; A07 MPF %.3f%%, 10cm MPF %.3f%%\n', ...
            id,ny,nx,nativeMPF,gridMPF);
    catch ME
        Audit.Status(i)="FAIL";
        Audit.Problems(i)=string(ME.message);
        issues(end+1)=sprintf('Survey %d: %s',id,ME.message);
        fprintf('FAIL %d: %s\n',id,ME.message);
    end
end
writetable(Audit,fullfile(reportDir,'A10_10cm_validation.csv'));
issueCount=numel(issues);
if issueCount==0,issueText="None";else,issueText=issues(:);end
lines=["A10 PS149 MERGED 10-CM RGB+CLASS AUDIT"; ...
    sprintf('PASS: %d / %d',nnz(Audit.Status=="PASS"),n); ...
    sprintf('FAIL: %d / %d',nnz(Audit.Status=="FAIL"),n); ...
    sprintf('Issues: %d',issueCount); ""; "ISSUES:";issueText; ...
    "";"NOT ESTABLISHED BY THIS AUDIT:"; ...
    "- Independent positional accuracy of manual optical colocation."; ...
    "- Independent accuracy of RF surface classification."; ...
    "- Independent photometric quality of Gaussian RGB downsampling."; ...
    "- Author approval, final licensing or publisher revision identity."];
fid=fopen(fullfile(reportDir,'A10_10cm_report.txt'),'w');
assert(fid>0,'Cannot open audit report.');
for j=1:numel(lines),fprintf(fid,'%s\n',char(lines(j)));end
fclose(fid);
fprintf('\nFINAL: %d / %d PASS; %d issues.\n', ...
    nnz(Audit.Status=="PASS"),n,issueCount);
disp(Audit(:,{'Survey','Status','NativeMPF_percent', ...
    'GridMPF_percent','ClassPixelErrors','Problems'}));
