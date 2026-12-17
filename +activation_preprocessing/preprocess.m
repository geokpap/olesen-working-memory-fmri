function varargout=preprocess(action,varargin)
switch action
    case 'prepare_anatomy', anatomy(varargin{:});
    case 'correct_slice_times', [varargout{1:2}]=correct(varargin{:});
    case 'prepare_run', [varargout{1:2}]=runprep(varargin{:});
    otherwise, error('Unknown preprocessing operation');
end
end
function anatomy(t1,work,fsldir)
activation_preprocessing.support('mkdir',work); call=@(varargin)fsl(work,varargin{:});
standard=fullfile(fsldir,'data','standard'); ref=fullfile(standard,'MNI152_T1_2mm_brain.nii.gz');
call('fslchfiletype','NIFTI_GZ',t1,'T1w'); call('fslreorient2std','T1w.nii.gz','T1w.nii.gz');
call('bet','T1w.nii.gz','brain.nii.gz','-R','-B','-f','0.30');
call('fast','-t','1','-n','3','-H','0.1','-I','4','-l','20.0','-o','brain','brain.nii.gz');
call('fslmaths','brain_pve_2.nii.gz','-thr','0.5','-bin','wmseg.nii.gz');
call('flirt','-in','brain.nii.gz','-ref',ref,'-omat','T1_to_MNI.mat','-dof','12','-cost','normmi');
call('fnirt','--in=brain.nii.gz',['--ref=' ref],'--aff=T1_to_MNI.mat','--inmask=brain_mask.nii.gz',...
    ['--refmask=' fullfile(standard,'MNI152_T1_2mm_brain_mask.nii.gz')],'--cout=warp','--iout=T1_inMNI.nii.gz','--jout=jacobian.nii.gz','--logout=fnirt.log');
end
function [tr,corrected]=correct(native,series,reor,work,path)
get=@(s,k,v)activation_preprocessing.support('field',s,k,v); tol=[];
if isequal(get(native,'reviewed_2p5ms_schedule',false),true), tol=.0025+1e-9; end
dir=path(native.dicom_directory); outfile=fullfile(work,'dicom_evidence.json'); date=get(native,'transferred_original_date','');
if ~isempty(date)
    [report,secs]=activation_preprocessing.dicom_evidence('inspect_original_candidates',dir,reor,date,outfile,native.tr_seconds,tol);
else
    [report,secs]=activation_preprocessing.dicom_evidence('inspect_bound_series',dir,series,reor,outfile,tol);
end
assert(strcmp(report.status,'VERIFIED_ALL_VOLUMES') && report.all_volume_identity_certified && report.acquisition_slice_order_certified && ~isempty(secs),'Unverified mosaic/slice timing: see %s',outfile);
tr=report.TR_seconds; assert(abs(tr-native.tr_seconds)<1e-4,'DICOM TR differs from private manifest');
activation_preprocessing.stc('rewrite_tr',reor,tr,work,false);
bin=activation_preprocessing.support('binary','slicetimer'); cal=activation_preprocessing.calibration('calibration',bin,fullfile(work,'calibration'));
timings=fullfile(work,'slice_times.txt'); activation_preprocessing.support('matrix',timings,activation_preprocessing.calibration('encoding',secs(:)/tr,cal.encoding),'%.12f');
corrected=fullfile(work,'st.nii.gz');
fsl(work,'slicetimer','-i',reor,'-o',corrected,'-r',sprintf('%.12g',tr),'-d',num2str(report.target_slice_axis_zero_based+1),['--tcustom=' timings]);
activation_preprocessing.stc('rewrite_tr',corrected,tr,work,true); activation_preprocessing.stc('check_output',corrected,activation_preprocessing.nifti('info',reor),tr);
end
function [result,motion]=runprep(native,series,work,anatomy,fsldir,path)
activation_preprocessing.support('mkdir',work); call=@(varargin)fsl(work,varargin{:});
files=activation_preprocessing.support('seq',native.images); frames=cellfun(path,files,'UniformOutput',false); tr=native.tr_seconds;
assert(~isempty(frames) && numel(unique(frames))==numel(frames) && isscalar(tr) && isfinite(tr) && tr>0,'Invalid native inputs/TR');
if numel(frames)>1
    for j=1:numel(frames)
        h=activation_preprocessing.nifti('info',frames{j}); assert(numel(h.shape)==3 || (numel(h.shape)==4 && h.shape(4)==1),'Expected ordered 3D or singleton 4D volumes');
    end
end
call('fslmerge','-tr','raw.nii.gz',frames{:},sprintf('%.12g',tr)); call('fslreorient2std','raw.nii.gz','reor.nii.gz');
[tr,st]=correct(native,series,fullfile(work,'reor.nii.gz'),work,path);
call('mcflirt','-in',st,'-out','mc','-plots','-meanvol'); call('fslmaths','mc.nii.gz','-Tmean','mc_mean.nii.gz');
motion=fullfile(work,'mc.par'); basis=activation_preprocessing.firstlevel_confounds('friston24',activation_preprocessing.support('numeric',motion),motion);
activation_preprocessing.support('matrix',fullfile(work,'confounds24.txt'),basis,'%.6f');
brain=fullfile(anatomy,'brain.nii.gz');
call('flirt','-in','mc_mean.nii.gz','-ref',brain,'-omat','initial.mat','-dof','6','-cost','normmi');
call('flirt','-in','mc_mean.nii.gz','-ref',brain,'-omat','func_to_T1.mat','-init','initial.mat','-dof','6','-cost','bbr',...
    '-wmseg',fullfile(anatomy,'wmseg.nii.gz'),'-schedule',fullfile(fsldir,'etc','flirtsch','bbr.sch'));
ref=fullfile(fsldir,'data','standard','MNI152_T1_2mm.nii.gz');
call('convertwarp',['--ref=' ref],['--warp1=' fullfile(anatomy,'warp.nii.gz')],'--premat=func_to_T1.mat','--out=func_to_MNI.nii.gz');
call('applywarp','--in=mc.nii.gz',['--ref=' ref],'--warp=func_to_MNI.nii.gz','--out=wra.nii.gz','--interp=trilinear','--paddingsize=1');
call('fslmaths','wra.nii.gz','-Tmean','mean_wra.nii.gz'); call('bet','mean_wra.nii.gz','wra_brain','-m','-f','0.25');
call('fslmaths','wra.nii.gz','-mas','wra_brain_mask.nii.gz','masked.nii.gz');
result=fullfile(work,sprintf('series_%04d_swra.nii.gz',series)); call('fslmaths','masked.nii.gz','-s','1.7',result);
if native.final_tr_remerge
    fixed=fullfile(work,'tr_fixed.nii.gz'); call('fslmerge','-tr',fixed,result,sprintf('%.12g',tr)); movefile(fixed,result,'f');
end
h=activation_preprocessing.nifti('info',result); assert(abs(h.pixdim(4)-tr)<.001,'Final TR differs from DICOM');
end
function fsl(work,exe,varargin)
bin=activation_preprocessing.support('binary',exe);
activation_preprocessing.support('command',[{bin} varargin],work,fullfile(work,'preprocessing.log'));
end
