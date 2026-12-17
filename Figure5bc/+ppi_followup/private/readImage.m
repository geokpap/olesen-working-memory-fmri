function data = readImage(folder,name,mask)
% Validate native MNI mm coordinates using the NIfTI zero-based sform.
path = checkedFile(folder,name);
info = niftiinfo(path);
assert(isequal(double(info.ImageSize),[91 109 91]),'Unexpected MNI image dimensions.');
raw = info.raw;
affine = double([raw.srow_x(:)';raw.srow_y(:)';raw.srow_z(:)';0 0 0 1]);
expect = [-2 0 0 90;0 2 0 -126;0 0 2 -72;0 0 0 1];
assert(raw.sform_code>0 && all(abs(affine-expect)<1e-4,'all'),'Unexpected NIfTI sform.');
% FSL-derived maps on this grid use unscaled coefficients and discrete indices.
% Fail explicitly if a different, scaled dataset is supplied.
slope = double(raw.scl_slope); intercept = double(raw.scl_inter);
assert(slope==0 || isnan(slope) || (slope==1 && intercept==0), ...
    'Expected an unscaled fitted NIfTI from the original analysis.');
data = double(niftiread(info));
if nargin > 2
    data = data(mask);
end
assert(all(isfinite(data),'all'),'Nonfinite fitted voxel.');
end
