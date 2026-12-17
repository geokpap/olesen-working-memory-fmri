function [own,wm5,comp]=combineRuns(effect,variance,other)
% Dim 1 is run, dim 2 is voxel, dim 3 is [Control, WM3, WM5, parent].
assert(isequal(size(effect),size(variance)) && size(effect,1)==2 && size(effect,3)==4 && ...
    all(isfinite(effect(:))) && all(isfinite(variance(:))) && all(variance(:)>0),'Invalid run data or variance.');
observed=effect(:,:,4);difference=effect(:,:,3)-effect(:,:,other);
assert(all(abs(difference(:)-observed(:))<=2e-4+2e-5*abs(observed(:))), ...
    'Run contrast differs from the constituent recall terms.');
weights=1./variance;weights=weights./sum(weights,1);
own=reshape(sum(weights.*effect,1),size(effect,2),4);
wm5=sum(weights(:,:,4).*effect(:,:,3),1)';
comp=sum(weights(:,:,4).*effect(:,:,other),1)';
end
