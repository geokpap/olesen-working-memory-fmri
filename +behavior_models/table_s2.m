function result=table_s2(model_file,destination)
% Export the ten WM5 odds ratios with the appropriate Holm family.
data=jsondecode(fileread(model_file)); src=data.results;
if isstruct(src), src=num2cell(src); end
rows={};
for j=1:numel(src)
    s=src{j}; if ~strcmp(s.condition,'WM5'), continue; end
    if isfield(s,'sensitivity') && ~isempty(s.sensitivity)
        model=string(s.sensitivity); adjusted=s.p_Holm_eight_sensitivity_models;
    else
        model="basic"; adjusted=s.p_Holm_two_WM5_comparisons;
    end
    rows{end+1}=struct('window',string(s.comparison),'model',model,'n',s.n,'odds_ratio',s.OR,...
        'ci_low',s.CI95_OR(1),'ci_high',s.CI95_OR(2),'nominal_p',s.p_Wald,'family_Holm_p',adjusted); %#ok<AGROW>
end
result=struct2table(vertcat(rows{:}));
assert(height(result)==10 && height(unique(result(:,{'window','model'})))==10,'Expected ten distinct WM5 fits');
[~,ix]=sortrows([result.model~="basic",result.window~="MB34",(1:height(result))'],[1 2 3]); result=result(ix,:);
folder=fileparts(destination); if ~isempty(folder) && ~isfolder(folder), mkdir(folder); end
writetable(result,destination,'FileType','text','Delimiter','\t');
end
