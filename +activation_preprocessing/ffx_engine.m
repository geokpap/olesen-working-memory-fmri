function report=ffx_engine(action,ctx,varargin)
% Two-run fixed effects followed by independent checks on FLAMEO's actual outputs.
switch action
    case 'expected_ffx'
        [c,v]=pair(ctx,varargin{1}); [cope,variance]=expected(c,v,ctx.mask); report=struct('cope',cope,'variance',variance);
    case {'fit','validate_new'}
        dest=varargin{1}; ref=ctx.reference; mask=ctx.mask;
        if strcmp(action,'fit')
            activation_preprocessing.support('mkdir',dest); design(dest);
            activation_preprocessing.nifti('write',fullfile(dest,'mask.nii.gz'),uint8(mask),ref);
            dof=zeros([size(mask) 2],'single'); for j=1:2, dof(:,:,:,j)=single(mask)*ctx.dofs(j); end
            activation_preprocessing.nifti('write',fullfile(dest,'input_dof.nii.gz'),dof,ref);
        end
        rows=cell(1,15); statnames={'cope1','varcope1','tstat1','zstat1','tdof_t1','mask'};
        for k=1:15
            directory=fullfile(dest,sprintf('cope%d.feat',k)); [c,v]=pair(ctx,k);
            if strcmp(action,'fit')
                activation_preprocessing.support('mkdir',directory); design(directory);
                activation_preprocessing.nifti('write',fullfile(directory,'cope_4d.nii.gz'),c,ref);
                activation_preprocessing.nifti('write',fullfile(directory,'varcope_4d.nii.gz'),v,ref);
                argv={activation_preprocessing.support('binary','flameo'),'--copefile=cope_4d.nii.gz','--varcopefile=varcope_4d.nii.gz','--dofvarcopefile=../input_dof.nii.gz',...
                    '--maskfile=../mask.nii.gz','--designfile=design.mat','--tcontrastsfile=design.con','--covsplitfile=design.grp','--runmode=fe','--ld=stats'};
                olesen.writeJson(struct('argv',{argv},'working_directory_relative',sprintf('cope%d.feat',k)),fullfile(directory,'COMMAND.json'));
                activation_preprocessing.support('command',argv,directory,fullfile(directory,'flameo.log'));
            end
            [m,se2]=expected(c,v,mask); t=m./sqrt(se2); arrays=cell(1,6);
            for j=1:6
                base=fullfile(directory,'stats',statnames{j}); p={[base '.nii.gz'],[base '.nii']}; p=p(cellfun(@isfile,p)); assert(isscalar(p),'Missing or ambiguous FLAMEO image');
                a=activation_preprocessing.mb34_ffx_inputs('statistic_values',p{1},ref,false);
                if j==6, assert(isequal(a>0,mask),'FLAMEO effective mask differs'); else, arrays{j}=double(a(mask)); end
            end
            eq=@(a,b,at,rt)activation_preprocessing.support('close',a,b,at,rt);
            assert(eq(arrays{1},m,1e-4,1e-4) && eq(arrays{2},se2,1e-5,1e-4) && all(arrays{2}>0) && eq(arrays{3},t,1e-4,1e-4),'Fixed-effects estimates, variances, or t statistics failed numerical verification');
            assert(all(abs(arrays{5}-(sum(ctx.dofs)-1))<=1e-3) && all(arrays{4}.*t>=-1e-5),'Fixed-effects DOF or Z direction differs');
            rows{k}=struct('contrast',k,'voxels',nnz(mask),'max_abs_cope_error',max(abs(arrays{1}-m)),'max_abs_varcope_error',max(abs(arrays{2}-se2)));
        end
        activation_preprocessing.mb34_ffx_inputs('check_stamps',ctx.stamps);
        report=struct('status','NEW_FFX_NUMERICAL_CHECKS_PASS','contrasts',{rows},'coverage',ctx.coverage);
        olesen.writeJson(report,fullfile(dest,'FIXED_EFFECTS_QC.json'));
    otherwise, error('Unknown fixed-effects action');
end
end
function [c,v]=pair(ctx,k)
r=ctx.reference; c=zeros([r.shape 2],'single'); v=c;
for i=1:2
    a=ctx.assets{i};
    c(:,:,:,i)=activation_preprocessing.mb34_ffx_inputs('statistic_values',a.copes{k},r,false);
    v(:,:,:,i)=activation_preprocessing.mb34_ffx_inputs('statistic_values',a.varcopes{k},r,true);
end
end
function [m,var]=expected(c,v,mask)
d1=double(v(:,:,:,1)); d2=double(v(:,:,:,2)); d1=d1(mask); d2=d2(mask);
x1=double(c(:,:,:,1)); x2=double(c(:,:,:,2));
var=1./(1./d1+1./d2); m=var.*(x1(mask)./d1+x2(mask)./d2);
end
function design(dir)
names={'design.mat','design.con','design.grp'};
texts={'/NumWaves 1\n/NumPoints 2\n/PPheights 1\n/Matrix\n1\n1\n',...
    '/ContrastName1 two_run_mean\n/NumWaves 1\n/NumContrasts 1\n/PPheights 1\n/RequiredEffect 1\n/Matrix\n1\n',...
    '/NumWaves 1\n/NumPoints 2\n/Matrix\n1\n1\n'};
for j=1:3, activation_preprocessing.support('write',fullfile(dir,names{j}),sprintf(texts{j})); end
end
