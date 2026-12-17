function T = readTsvText(path, required)
% Preserve pseudonyms (including leading zeroes) and empty optional fields.
opts = detectImportOptions(path,'FileType','text','Delimiter','\t','TextType','string','VariableNamingRule','preserve');
opts = setvartype(opts,opts.VariableNames,'string');
T = readtable(path,opts);
assert(all(ismember(required,string(T.Properties.VariableNames))), 'Input is missing required columns.');
for name = string(T.Properties.VariableNames)
    T.(name) = fillmissing(T.(name),'constant',"");
end
end
