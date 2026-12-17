function [effect,variance]=fixed_reference(effect1,effect2,variance1,variance2)
% Analytic two-run reference checked against FSL's native fixed-effects outputs.
assert(isequal(size(effect1),size(effect2),size(variance1),size(variance2)));
assert(all(isfinite(effect1(:))) && all(isfinite(effect2(:))) && ...
    all(isfinite(variance1(:)) & variance1(:)>0) && all(isfinite(variance2(:)) & variance2(:)>0));
variance=1./(1./variance1+1./variance2);
effect=variance.*(effect1./variance1+effect2./variance2);
end
