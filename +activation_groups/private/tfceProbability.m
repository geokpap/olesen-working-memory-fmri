function [within,adjusted,keep]=tfceProbability(corr,mask)
% FSL tfce_corrp stores 1 minus the spatially adjusted tail probability.
assert(islogical(mask) && any(mask(:)) && isequal(size(mask),size(corr)));
v=corr(mask); assert(all(isfinite(v) & v>=0 & v<=1),'Invalid randomise probabilities');
within=1-double(max(v)); adjusted=min(1,6*within);
keep=mask & corr>=single(1-.05/6);
end
