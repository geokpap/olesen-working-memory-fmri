function c = ppi_config()
persistent saved
if isempty(saved)
    folder = fullfile(fileparts(fileparts(mfilename('fullpath'))),'assets');
    v = jsondecode(fileread(fullfile(folder,'contrasts.json')));
    provenancePath = getenv('OLESEN_PPI_PROVENANCE');
    assert(~isempty(provenancePath) && isfile(provenancePath), ...
        'Set OLESEN_PPI_PROVENANCE to the authorized private provenance JSON.');
    p = jsondecode(fileread(provenancePath));
    weights=double(v.weights);
    if isequal(size(weights),[6 15]),weights=weights.';end
    assert(isequal(size(weights),[15 6]) && isequal(weights(1:6,:),eye(6)) && numel(v.names)==15);
    saved = struct('names',string(v.names(:)),'weights',weights,'provenance',p);
    saved.seeds = ["bilateral_hippocampus","posterior_cingulate","left_middle_frontal"];
    saved.models = ["ALL_vs_MB","ALL","MB"];
    saved.affine = [-2 0 0 90; 0 2 0 -126; 0 0 2 -72; 0 0 0 1];
    saved.grid = [91 109 91];
end
c = saved;
end
