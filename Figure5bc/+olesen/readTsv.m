function t = readTsv(path)
% Preserve column names and pseudonyms; infer numeric measurement columns.
opts = detectImportOptions(path,'FileType','text','Delimiter','\t', ...
    'TextType','string','VariableNamingRule','preserve');
identifiers = intersect(opts.VariableNames, ...
    {'subject','participant','participant_id','subject_id','session','earlier_session','later_session'});
if ~isempty(identifiers), opts = setvartype(opts,identifiers,'string'); end
t = readtable(path,opts);
end
