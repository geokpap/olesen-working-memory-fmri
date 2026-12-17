function summary=selftest()
% Check numerical building blocks without study data, FSL, or DICOM files.
folder=tempname; mkdir(folder); cleanup=onCleanup(@()rmdir(folder,'s'));
motion=reshape(sin(1:180),30,6);
basis=activation_preprocessing.firstlevel_confounds('friston24',motion);
assert(isequal(basis(:,1:6),motion) && isequal(basis(1,7:12),zeros(1,6)) && isequal(basis(:,19:24),basis(:,7:12).^2));
idx=[6 8 4 17 22 3]; fitted=round(1e6*basis(:,idx))/1e6;
assert(isequal(activation_preprocessing.motion('motion_columns',fitted,motion,'synthetic'),idx));
% Reoriented slice axis runs backwards along target dimension 2.
M=[0 0 -1 2;1 0 0 0;0 -1 0 3;0 0 0 1];
mapping=activation_preprocessing.dicom_evidence('grid_mapping',eye(4),[3 5 4],M,[5 4 3]);
[detail,t]=activation_preprocessing.dicom_evidence('mapped_times',[100 780 200 450],mapping.matrix,[5 4 3],2.23);
assert(detail.fsl_direction_one_based==2 && max(abs(t-[.35 .1 .68 0]))<1e-12);
bad=M; bad(1,4)=2.5; refused=false;
try, activation_preprocessing.dicom_evidence('grid_mapping',eye(4),[3 5 4],bad,[5 4 3]); catch ex, refused=strcmp(ex.identifier,'Olesen:VoxelGridMismatch'); end
assert(refused,'Fractional resampling was not refused');
h=activation_preprocessing.nifti('template'); path=fullfile(folder,'source.nii.gz'); volume=reshape(int16(-59:60),[4 5 3 2]);
activation_preprocessing.nifti('write',path,volume,h); [before,x]=activation_preprocessing.nifti('read',path);
activation_preprocessing.stc('rewrite_tr',path,2.23,folder,true); [after,y]=activation_preprocessing.nifti('read',path);
assert(isequal(y,x) && isequal(y,double(volume)) && isequal(after.affine,before.affine));
activation_preprocessing.stc('check_output',path,before,2.23);
shape=[3 4 5]; a=reshape(single(1:60),shape); mask=a>4; c1=fullfile(folder,'c1.nii.gz'); c2=fullfile(folder,'c2.nii.gz');
v1=fullfile(folder,'v1.nii.gz'); v2=fullfile(folder,'v2.nii.gz');
activation_preprocessing.nifti('write',c1,a,h); activation_preprocessing.nifti('write',c2,a+4,h);
activation_preprocessing.nifti('write',v1,3*ones(shape,'single'),h); activation_preprocessing.nifti('write',v2,ones(shape,'single'),h);
ref=activation_preprocessing.nifti('info',c1);
ctx=struct('reference',ref,'mask',mask); ctx.assets={struct('copes',{{c1}},'varcopes',{{v1}}),struct('copes',{{c2}},'varcopes',{{v2}})};
e=activation_preprocessing.ffx_engine('expected_ffx',ctx,1);
assert(all(abs(e.variance-.75)<1e-12) && all(abs(e.cope-double(a(mask))-3)<1e-12));
u=(0:31)'/32;
assert(isequal(activation_preprocessing.calibration('encoding',u,'fraction'),u));
assert(isequal(activation_preprocessing.calibration('encoding',u,'midpoint_minus_acquisition'),.5-u));
assert(isequal(activation_preprocessing.calibration('encoding',u,'acquisition_minus_midpoint'),u-.5));
summary=struct('motion',true,'slice_geometry_and_timing',true,'nifti_header_and_voxels',true,'calibration_encodings',true,'expected_fixed_effects',true);
end
