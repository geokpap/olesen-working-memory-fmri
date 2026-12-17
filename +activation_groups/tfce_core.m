function varargout = tfce_core(action, varargin)
% Native FD, covariate-adjusted design and FSL randomise TFCE fit.
switch lower(char(action))
    case 'fd'
        v=double(varargin{1}); assert(size(v,1)>=2 && size(v,2)==6 && all(isfinite(v(:))),'Invalid raw motion');
        d=abs(diff(v)); varargout{1}=[0;50*sum(d(:,1:3),2)+sum(d(:,4:6),2)];
    case 'design'
        t=varargin{1}; assert(all(ismember(string(t.sex),["M","F"])) && all(ismember(string(t.group),["ALL","MB"])));
        varargout{1}=adjustedDesign(string(t.group)=="ALL",t.age,string(t.sex)=="M",t.mean_FD,t.FD_change);
    case 'fit'
        [varargout{1:nargout}]=fitOne(varargin{:});
    otherwise, error('Unknown TFCE operation: %s',action);
end
end
function stats=fitOne(folder,cope,x,paths,mask,ref)
assert(ismember(cope,10:12) && size(x,2)==6 && size(x,1)==numel(paths) && rank(x)==6);
assert(islogical(mask) && isequal(size(mask),[91 109 91]) && any(mask(:)),'Invalid common TFCE mask');
folder=canonicalPath(folder); paths=cellfun(@canonicalPath,cellstr(string(paths(:))),'UniformOutput',false);
merge=toolPath('fslmerge'); randomise=toolPath('randomise');
maskHash=java.security.MessageDigest.getInstance('SHA-256'); maskHash.update(typecast(uint8(mask(:)),'int8'));
maskHash=lower(reshape(dec2hex(typecast(maskHash.digest(),'uint8'),2).',1,[]));
key=fileKey([paths;{merge;randomise;[mfilename('fullpath') '.m']}],{'tfce-v1',cope,x,maskHash,5000,20261102});
[tmp,guard,done]=startStage(folder,key); %#ok<ASGLU>
if done, stats=olesen.readTsv(fullfile(folder,'summary.tsv')); return; end
activation_groups.historical_flame1('vest',fullfile(tmp,'design.mat'),x,'mat');
activation_groups.historical_flame1('vest',fullfile(tmp,'design.con'),[0 1 0 0 0 0;0 -1 0 0 0 0],'con');
mniWrite(fullfile(tmp,'mask.nii.gz'),uint8(mask),ref);
runLogged([{merge,'-t','input_subjects_4d.nii.gz'},paths'],tmp,'merge.log');
weights=pinv(x); eff=zeros(nnz(mask),1);
for i=1:numel(paths)
    a=mniRead(paths{i}); eff=eff+weights(2,i)*double(a(mask));
end
volume=zeros(size(mask),'single'); volume(mask)=single(eff);
mniWrite(fullfile(tmp,'effect_ALLminusMB.nii.gz'),volume,ref);
runLogged({randomise,'-i','input_subjects_4d.nii.gz','-o','group','-m','mask.nii.gz',...
    '-d','design.mat','-t','design.con','-n','5000','-T','--seed=20261102'},tmp,'randomise.log');
dirs=["ALL_gt_MB";"MB_gt_ALL"]; p=zeros(2,1); adjusted=zeros(2,1); survived=zeros(2,1);
names={'mask.nii.gz','effect_ALLminusMB.nii.gz','design.mat','design.con','summary.tsv','randomise.log'};
for j=1:2
    t=sprintf('group_tstat%d.nii.gz',j); pr=sprintf('group_tfce_corrp_tstat%d.nii.gz',j);
    mniRead(fullfile(tmp,t)); prob=mniRead(fullfile(tmp,pr));
    [p(j),adjusted(j),keep]=tfceProbability(prob,mask); survived(j)=nnz(keep);
    name=['survived_family_correction_' char(dirs(j)) '.nii.gz']; mniWrite(fullfile(tmp,name),uint8(keep),ref);
    names=[names,{t,pr,name}]; %#ok<AGROW>
end
stats=table(repmat(cope,2,1),dirs,p,adjusted,survived,repmat(.05/6,2,1),'VariableNames',...
    {'cope','direction','spatial_FWE_min_p','minimum_p_with_family_adjustment','surviving_voxels','alpha_per_spatially_corrected_map'});
olesen.writeTsv(stats,fullfile(tmp,'summary.tsv')); delete(fullfile(tmp,'input_subjects_4d.nii.gz'));
finishStage(tmp,folder,key,names);
end
