function [components,slopes] = run(inputRoot,outDir,varargin)
% Reproduce Figure 5 component and slope tables from a public fit tree or native checkpoint.
p = inputParser;
addParameter(p,'Mode','manifest');
addParameter(p,'PairedCovariates','');
addParameter(p,'BehaviorArchive','');
addParameter(p,'MotionJson','');
addParameter(p,'ComponentsOnly',false,@(x)islogical(x)&&isscalar(x));
parse(p,varargin{:}); a = p.Results;
archiveData = strlength(string(a.BehaviorArchive))>0;
motionData = strlength(string(a.MotionJson))>0;
portableData = strlength(string(a.PairedCovariates))>0;
if a.ComponentsOnly
    assert(~any([archiveData motionData portableData]),'ComponentsOnly takes no behavioral inputs.');
else
    assert(archiveData == motionData && xor(portableData,archiveData), ...
        'Specify either PairedCovariates or both BehaviorArchive and MotionJson.');
end
B = bindInputs(inputRoot,string(a.Mode));
if ~a.ComponentsOnly
    C = ppi_followup.coupling_gain(B.people,a.PairedCovariates,a.BehaviorArchive,a.MotionJson);
end
[components,decreases] = ppi_followup.recall_components(B);
if ~isfolder(outDir), mkdir(outDir); end
olesen.writeTsv(components,fullfile(outDir,'Olesen_MB34_recall_PPI_components.tsv'));
slopes = table();
if ~a.ComponentsOnly
    slopes = ppi_followup.gain_statistics(decreases,C);
    olesen.writeTsv(slopes,fullfile(outDir,'Olesen_MB34_WM5_coupling_gain.tsv'));
end
end
