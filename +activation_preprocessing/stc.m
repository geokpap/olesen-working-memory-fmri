function result=stc(action,path,varargin)
% Modify generated NIfTI headers only. Keep existing storage bytes/qform/sform untouched.
result=[];
switch action
    case 'rewrite_tr'
        tr=varargin{1}; branch=activation_preprocessing.support('canon',varargin{2}); corrected=numel(varargin)>2 && varargin{3};
        actual=activation_preprocessing.support('canon',path);
        assert(startsWith(actual,[branch filesep]) && ~javaMethod('isSymbolicLink','java.nio.file.Files',javaObject('java.io.File',char(path)).toPath()),'Outside generated image branch or symlink');
        delays=[15 30];
        for attempt=1:3
            try, patch(actual,tr,corrected); return;
            catch ex
                if attempt==3 || isempty(regexpi(ex.message,'temporarily unavailable|try again|bad file descriptor|stale','once')), rethrow(ex); end
                pause(delays(attempt));
            end
        end
    case 'check_output'
        source=varargin{1}; tr=varargin{2}; [h,x]=activation_preprocessing.nifti('read',path);
        assert(numel(h.shape)==4 && isequal(h.shape,source.shape) && max(abs(h.affine(:)-source.affine(:)))<=1e-4,'Corrected grid differs');
        assert(h.timeUnit==8 && abs(h.pixdim(4)-tr)<=1e-5 && all(isfinite(x(:))),'Invalid STC TR, units or voxel values');
        y=reshape(x,[],h.shape(4)); assert(any(max(y,[],1)>min(y,[],1)),'Only constant corrected volumes');
        result=struct('shape',h.shape,'affine',h.affine,'TR_seconds',tr,'all_volumes_finite',true,'has_spatial_signal',true);
    otherwise, error('Unknown slice timing operation');
end
end
function patch(path,tr,corrected)
[h,a]=activation_preprocessing.nifti('read',path); assert(numel(h.shape)==4 && isfinite(tr) && tr>0);
if endsWith(path,'.gz'), ext='.nii.gz'; else, ext='.nii'; end
tmp=[tempname(fileparts(path)) ext]; cleanup=onCleanup(@()remove(tmp));
activation_preprocessing.nifti('patch_tr',path,tr,corrected,tmp); [g,b]=activation_preprocessing.nifti('read',tmp);
assert(isequal(h.shape,g.shape) && max(abs(g.affine(:)-h.affine(:)))<=1e-6 && abs(g.pixdim(4)-tr)<=1e-5 && g.timeUnit==8 && isequal(a,b),'Header repair would change voxel intensities, geometry or TR');
assert(movefile(tmp,path,'f'),'Could not commit corrected header');
end
function remove(p)
if isfile(p), delete(p); end
end
