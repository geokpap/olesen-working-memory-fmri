function [report,seconds]=dicom_evidence(action,varargin)
% Bind Siemens mosaics to every reoriented voxel before adopting a slice schedule.
% inspect_bound_series(folder,series,reor,output[,span]); inspect_original_candidates
% (folder,reor,yyyymmdd,output,expectedTR[,span]). All series are checked in full.
switch action
    case 'grid_mapping'
        report=gridmap(varargin{:}); seconds=[]; return
    case 'mapped_times'
        [report,seconds]=timemap(varargin{:}); return
    case 'map_values'
        report=mapvolume(varargin{:}); seconds=[]; return
    case 'load_mosaic'
        [report,seconds]=mosaic(varargin{:}); return
    case {'inspect_bound_series','inspect_series','inspect_original_candidates'}
    otherwise, error('Unknown DICOM evidence operation');
end
folder=varargin{1}; out=varargin{4}; transferred=strcmp(action,'inspect_original_candidates');
span=[]; date=''; expected=[]; declared=[];
if transferred
    img=varargin{2}; date=erase(char(string(varargin{3})),'-'); expected=varargin{5};
    if numel(varargin)>=6, span=varargin{6}; end
else
    declared=varargin{2}; img=varargin{3};
    if numel(varargin)>=5, span=varargin{5}; end
end
if ~isempty(span), assert(isscalar(span) && isfinite(span) && span>0); end
assert(isempty(out) || (~isfile(out) && ~isfolder(out)),'Refusing to overwrite an existing evidence destination');
report=struct('status','UNRESOLVED','errors',{{}},'acquisition_slice_order_certified',false,'all_volume_identity_certified',false,...
    'task_first_image_alignment_certified',false,'slice_timing_correction_certified',false,'active_model_adoption_certified',false); seconds=[];
try
    if transferred, assert(validDate(date) && (isempty(expected) || (isfinite(expected) && expected>0)),'Invalid supplied date or TR'); end
    before=stamp(img); files=listfiles(folder); assert(~isempty(files),'No immediate DICOM files');
    inventory=cell(1,numel(files)); sig=cell(1,numel(files));
    for j=1:numel(files)
        sig{j}=stamp(files{j});
        d=dicominfo(files{j}); inventory{j}=row(files{j},d); assert(isequal(sig{j},stamp(files{j})),'DICOM changed during inventory');
    end
    rows=[inventory{:}]; [h,data]=activation_preprocessing.nifti('read',img);
    assert(numel(h.shape)==4,'Expected reoriented 4D NIfTI'); n=h.shape(4);
    method='DECLARED_SERIES_DIRECT_CHECK'; attempts={}; found={}; failure='';
    if ~transferred
        series=rows([rows.series]==declared); assert(~isempty(series),'Declared series is absent');
        try
            [r,v]=seriescheck(series,h,data,span); found={struct('series',declared,'report',r,'values',v)};
        catch ex, failure=ex.message; end
        if isempty(found)
            if strcmp(action,'inspect_series'), error('%s',failure); end
            assert(all([series.derived]),'Declared series failed direct proof and is not a derived MR mosaic: %s',failure);
            assert(isequal(sort([series.instance]),1:n),'Invalid derived instance sequence'); first=series(1);
            for field={'uid','study','protocol','date'}
                k=field{1}; assert(~isempty(first.(k)) && all(strcmp({series.(k)},first.(k))),'Inconsistent derived metadata');
            end
            assert(all(isfinite([series.tr])) && first.tr>0 && all(abs([series.tr]-first.tr)<=1e-4),'Missing/inconsistent derived TR');
            method='UNIQUE_ALL_VOLUME_EXACT_ORIGINAL_TO_DERIVED_REOR_MATCH';
        end
    else
        method='UNIQUE_ALL_VOLUME_EXACT_TRANSFER_ORIGINAL_MATCH';
    end
    if isempty(found)
        candidates=unique([rows.series]); untestable={}; exclusions={};
        for s=candidates
            g=rows([rows.series]==s);
            if numel(g)~=n || ~any([g.original]), exclusions{end+1}=s; continue; end %#ok<AGROW>
            if transferred
                if ~all([g.original]), untestable{end+1}=s; continue; end %#ok<AGROW>
                dates={g.date};
                if all(cellfun(@validDate,dates)) && ~any(strcmp(dates,date)), continue; end
                if ~all(strcmp(dates,date)), untestable{end+1}=s; continue; end %#ok<AGROW>
                tr=[g.tr]; known=isfinite(tr)&tr>0;
                if ~isempty(expected) && all(known) && all(abs(tr-expected)>1e-4), continue; end
                if ~all(known) || any(abs(tr-tr(1))>1e-4) || (~isempty(expected)&&abs(tr(1)-expected)>1e-4) || ...
                        isempty(g(1).uid)||~all(strcmp({g.uid},g(1).uid))||~isequal(sort([g.instance]),1:n)
                    untestable{end+1}=s; continue %#ok<AGROW>
                end
            else
                if ~all([g.original]) || ~isequal(sort([g.instance]),1:n) || ~all(strcmp({g.study},first.study)) || ...
                        ~all(strcmp({g.protocol},first.protocol)) || ~all(strcmp({g.date},first.date)) || ~all(abs([g.tr]-first.tr)<=1e-4)
                    continue
                end
            end
            try
                [r,v]=seriescheck(g,h,data,span);
                found{end+1}=struct('series',s,'report',r,'values',v); attempts{end+1}=struct('series',s,'status','MATCH'); %#ok<AGROW>
            catch ex
                mismatched=strcmp(ex.identifier,'Olesen:VoxelGridMismatch');
                attempts{end+1}=struct('series',s,'status',ex.message); %#ok<AGROW>
                if ~mismatched, untestable{end+1}=s; end %#ok<AGROW>
            end
        end
        report.original_binding_candidates=attempts; report.untestable_original_competitors=untestable;
        report.metadata_excluded_series=exclusions;
        assert(isempty(untestable),'Plausible competitors have unresolved metadata, pixels, or acquisition timing');
    end
    assert(numel(found)==1,'Exactly one full-volume, exact grid and pixel match required (found %d)',numel(found));
    f=found{1}; keys=fieldnames(f.report); for j=1:numel(keys), report.(keys{j})=f.report.(keys{j}); end
    report.matched_original_series_number=f.series; report.original_binding_method=method; report.declared_series_number=declared;
    report.expected_acquisition_date=date; report.original_binding_candidates=attempts;
    assert(isequal(files,listfiles(folder)) && isequal(before,stamp(img)),'Binding inventory or reoriented image changed');
    for j=1:numel(files), assert(isequal(sig{j},stamp(files{j})),'DICOM source changed during binding'); end
    report.status='VERIFIED_ALL_VOLUMES'; report.acquisition_slice_order_certified=true;
    report.all_volume_identity_certified=true; report.sources_unchanged_during_inspection=true; seconds=f.values;
catch ex
    report.errors={ex.message}; report.status='UNRESOLVED'; report.acquisition_slice_order_certified=false;
    report.all_volume_identity_certified=false; seconds=[];
end
if ~isempty(out), olesen.writeJson(report,out); end
end
function [r,times]=seriescheck(g,h,data,span)
[order,idx]=sort([g.instance]); g=g(idx); n=h.shape(4);
assert(isequal(order,1:n) && all([g.original]),'Original series must supply ordered unique 1..N instances');
uids={g.sop}; assert(numel(unique(uids))==n && all(~cellfun('isempty',uids)) && ~isempty(g(1).uid) && all(strcmp({g.uid},g(1).uid)),'Nonunique/missing Series or SOP UIDs');
assert(all(isfinite([g.tr])) && g(1).tr>0 && all(abs([g.tr]-g(1).tr)<=1e-4),'Inconsistent DICOM TR');
volumes=cell(1,n);
for j=1:n
    [m,pixels]=mosaic(g(j).path); assert(m.series==g(j).series && m.instance==g(j).instance && strcmp(m.date,g(j).date) && strcmp(m.sop,g(j).sop),'DICOM metadata changed');
    mapping=gridmap(m.affine,m.shape,h.affine,h.shape(1:3)); [detail,t]=timemap(m.times,mapping.matrix,h.shape(1:3),m.tr);
    [~,order]=sort(m.times);
    if j==1
        initial=t; lo=t; hi=t; firstGrid=mapping; firstOrder=order; firstTiming=detail;
    end
    assert(isequal(firstGrid.matrix,mapping.matrix) && isequal(firstOrder,order),'Grid or acquisition order varies');
    if isempty(span), assert(max(abs(t-initial))<=1e-4,'CSA times vary by more than 0.1 ms'); end
    lo=min(lo,t); hi=max(hi,t);
    mapped=mapvolume(pixels,mapping); target=data(:,:,:,j);
    assert(all(isfinite(mapped(:))) && all(isfinite(target(:))) && max(mapped(:))>min(mapped(:)),'Nonfinite or constant pixels cannot establish identity');
    if ~isequal(mapped,target), error('Olesen:VoxelGridMismatch','DICOM pixels do not exactly match reoriented volume %d',j); end
    volumes{j}=struct('instance',j,'sha256',activation_preprocessing.verified_io('stable_sha256',g(j).path),'AcquisitionDate',m.date,...
        'SOPInstanceUID',m.sop,'times_seconds',t,'exact_scaled_match',true,'compared_voxels',numel(target));
end
times=initial;
r=struct('TR_seconds',g(1).tr,'SeriesInstanceUID',g(1).uid,'volume_count',n,'target_slice_axis_zero_based',firstTiming.target_slice_axis_zero_based,...
    'grid_mapping',firstGrid,'target_NIfTI_slice_timing',firstTiming,'volumes',{volumes},'nifti_header_TR',h.pixdim(4),'nifti_header_time_unit',h.timeUnit);
if ~isempty(span)
    times=(lo+hi)/2; [~,a]=sort(times); [~,b]=sort(initial);
    assert(max(hi-lo)<=span && isequal(a,b),'Slice timing range/order outside reviewed exception');
    r.representative_slice_timing=struct('minimum_times_seconds',lo,'maximum_times_seconds',hi,'schedule_seconds',times,'maximum_slice_span_ms',1000*max(hi-lo));
end
end
function [m,pixels]=mosaic(path,varargin)
if isstruct(path)
    % Supply a decoded metadata struct and raw 2D pixel array for component QA.
    d=path; path='in-memory mosaic'; slab=double(varargin{1});
else
    d=dicominfo(path); slab=double(dicomread(d));
end
m=row(path,d); assert(m.original && strcmp(char(d.SOPClassUID),'1.2.840.10008.5.1.4.1.1.4'),'ORIGINAL legacy MR MOSAIC required');
tags=activation_preprocessing.siemens_csa(d); n=tags.NumberOfImagesInMosaic; t=tags.MosaicRefAcqTimes;
assert(isscalar(n)&&n>1&&fix(n)==n&&numel(t)==n&&all(isfinite(t)),'Incomplete MosaicRefAcqTimes');
assert(isfinite(m.tr)&&m.tr>0 && rangeOf(t)/1000<m.tr && numel(unique(microseconds((t-min(t))/1000)))==n,'Invalid/overlapping single-band CSA schedule');
tiles=ceil(sqrt(n)); dims=double([d.Rows d.Columns]); sd=dims/tiles; assert(all(sd==fix(sd)),'Invalid mosaic tile dimensions');
pix=double(d.PixelSpacing(:)); iop=reshape(double(d.ImageOrientationPatient),3,2); dir=iop(:,[2 1]); normal=cross(dir(:,1),dir(:,2));
if isfield(tags,'SliceNormalVector') && ~isempty(tags.SliceNormalVector)
    assert(numel(tags.SliceNormalVector)==3); p=normal.'*tags.SliceNormalVector(:); assert(abs(abs(p)-1)<=2e-5,'CSA slice normal conflicts with orientation');
    if p<0, normal=-normal; end
end
rot=[dir normal]; assert(all(all(abs(rot*rot.'-eye(3))<=5e-5+1e-5*eye(3))),'Nonorthogonal mosaic orientation');
dz=val(d,'SpacingBetweenSlices',val(d,'SliceThickness',1)); spacing=[pix;double(dz)];
origin=double(d.ImagePositionPatient(:))+dir*diag(pix)*(dims-sd).'/2;
m.affine=diag([-1 -1 1 1])*[rot*diag(spacing) origin;0 0 0 1]; m.shape=[sd n]; m.times=t;
assert(isequal(size(slab),dims),'Invalid mosaic pixels');
[slope,inter]=scale(d); pixels=zeros(m.shape);
for z=1:n
    r=floor((z-1)/tiles); col=mod(z-1,tiles);
    pixels(:,:,z)=slab(r*sd(1)+(1:sd(1)),col*sd(2)+(1:sd(2)))*slope+inter;
end
end
function [s,b]=scale(d)
if isfield(d,'RealWorldValueMappingSequence')
    fields=fieldnames(d.RealWorldValueMappingSequence);
    for j=1:numel(fields)
        item=d.RealWorldValueMappingSequence.(fields{j});
        if isfield(item,'MeasurementUnitsCodeSequence') && isfield(item.MeasurementUnitsCodeSequence,'Item_1')
            name=val(item.MeasurementUnitsCodeSequence.Item_1,'CodeMeaning','');
            if ~ismember(string(name),["" "no units" "UNDEFINED"])
                s=double(val(item,'RealWorldValueSlope',1)); b=double(val(item,'RealWorldValueIntercept',0)); return
            end
        end
    end
end
if isfield(d,'PixelValueTransformationSequence'), d=d.PixelValueTransformationSequence.Item_1; end
s=double(val(d,'RescaleSlope',1)); b=double(val(d,'RescaleIntercept',0));
end
function g=gridmap(A,sh,B,th)
assert(all(isfinite([A(:);B(:)])) && abs(det(A(1:3,1:3)))>1e-8 && abs(det(B(1:3,1:3)))>1e-8,'Invalid affine');
X=A\B; M=round(X);
mismatch(max(abs(X(:)-M(:)))<.001,'Grids require resampling or fractional shift');
P=M(1:3,1:3); assert(isequal(M(4,:),[0 0 0 1]) && all(sum(abs(P),1)==1) && all(sum(abs(P),2)==1),'Mapping is not a signed permutation');
[~,perm]=max(abs(P),[],1); flips=P(sub2ind([3 3],perm,1:3))<0;
mismatch(isequal(sh(perm),th),'Mapped dimensions differ');
mismatch(all(M(perm,4).'==(sh(perm)-1).*flips),'Grids do not cover the same voxels');
[a,b,c]=ndgrid([0 th(1)-1],[0 th(2)-1],[0 th(3)-1]); corners=[a(:).';b(:).';c(:).';ones(1,8)];
err=(A*M-B)*corners; err=max(vecnorm(err(1:3,:),2,1)); mismatch(err<.01,'Corner distance exceeds tolerance');
g=struct('matrix',M,'axes_one_based',perm,'flips',flips,'max_corner_distance_mm',err);
end
function mismatch(ok,msg)
if ~ok, error('Olesen:VoxelGridMismatch','%s',msg); end
end
function x=mapvolume(x,g)
x=permute(x,g.axes_one_based); for a=find(g.flips), x=flip(x,a); end
end
function [detail,seconds]=timemap(ms,M,sh,tr)
assert(isequal(size(M),[4 4])&&isequal(M,round(M))&&all(isfinite(M(:))),'Bad slice transform');
a=find(M(3,1:3)); assert(isscalar(a)&&abs(M(3,a))==1); idx=1+M(3,a)*(0:sh(a)-1)+M(3,4);
assert(isequal(sort(idx),1:numel(ms)) && isfinite(tr) && tr>0); raw=ms(idx); seconds=(raw-min(raw))/1000;
assert(all(isfinite(seconds))&&max(seconds)<tr&&numel(unique(microseconds(seconds)))==numel(ms),'Not a complete unique single-band schedule');
[~,ord]=sort(seconds); detail=struct('target_slice_axis_zero_based',a-1,'fsl_direction_one_based',a,'CSA_indices_one_based',idx,'raw_times_ms',raw,'order_one_based',ord,'times_seconds',seconds);
end
function d=row(path,meta)
s=val(meta,'ImageType','');
if ischar(s), s=regexp(upper(s),'\\','split');
else, s=cellfun(@(x)upper(char(x)),cellstr(s),'UniformOutput',false); end
mr=strcmpi(val(meta,'Modality',''),'MR'); mosaic=any(strcmp(s,'MOSAIC')); derived=any(strcmp(s,'DERIVED'));
d=struct('path',path,'series',double(meta.SeriesNumber),'instance',double(val(meta,'InstanceNumber',-1)),...
    'tr',double(val(meta,'RepetitionTime',NaN))/1000,'original',mr&&mosaic&&~derived&&any(strcmp(s,'ORIGINAL')),...
    'derived',mr&&mosaic&&derived,'uid',char(val(meta,'SeriesInstanceUID','')),'sop',char(val(meta,'SOPInstanceUID','')),...
    'study',char(val(meta,'StudyInstanceUID','')),'date',char(val(meta,'AcquisitionDate','')),'protocol',char(val(meta,'ProtocolName','')));
end
function files=listfiles(folder)
assert(isfolder(folder)); l=dir(folder); files={};
for j=1:numel(l)
    if l(j).isdir, continue; end
    name=l(j).name; [~,~,ext]=fileparts(name); if ~isempty(ext)&&~ismember(lower(string(ext)),[".ima" ".dcm"]), continue; end
    p=fullfile(folder,name); assert(~java.nio.file.Files.isSymbolicLink(java.io.File(p).toPath()),'DICOM symlink is ambiguous');
    if isempty(ext)
        fd=fopen(p,'rb'); assert(fd>=0); c=onCleanup(@()fclose(fd)); prefix=fread(fd,8192,'*uint8'); clear c;
        marker=numel(prefix)>=132 && isequal(char(prefix(129:132).'),'DICM');
        if ~marker
            % For a bare DICOM, parse a copy of the bounded prefix. Never include arbitrary files.
            temp=[tempname '.dcm']; clean=onCleanup(@()delete(temp)); fd=fopen(temp,'wb'); assert(fd>=0); fwrite(fd,prefix,'uint8'); fclose(fd);
            try, d=dicominfo(temp); marker=strcmp(val(d,'Modality',''),'MR') && ~isempty(val(d,'SOPClassUID','')) && ~isempty(val(d,'SeriesInstanceUID',''));
            catch, marker=false; end
            clear clean;
        end
        if ~marker, continue; end
    end
    files{end+1}=p; %#ok<AGROW>
end
files=sort(files);
end
function s=stamp(p)
s=activation_preprocessing.verified_io('stamp',p);
end
function y=validDate(d)
y=false; try, y=~isempty(regexp(d,'^\d{8}$','once'))&&strcmp(char(datetime(d,'InputFormat','yyyyMMdd','Format','yyyyMMdd')),d); catch, end
end
function v=val(s,k,def)
v=activation_preprocessing.support('field',s,k,def);
end
function a=rangeOf(x)
a=max(x)-min(x);
end

function us=microseconds(seconds)
% Round to nearest even microsecond, including exact half-microsecond ties.
s=seconds*1e6; lo=floor(s); rem=s-lo; us=lo+(rem>.5 | (rem==.5 & mod(lo,2)==1));
end
