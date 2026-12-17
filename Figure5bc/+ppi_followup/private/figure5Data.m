function [means,estimates]=figure5Data(components,slopes)
% Extract the 18 condition lines and 3 pooled estimates from aggregate TSVs.
[C,ch]=readRows(components);[S,sh]=readRows(slopes);
seed={'bilateral_hippocampus','posterior_cingulate','posterior_cingulate'};
cope={'14','14','13'}; codes={'6','4','2'};groups={'ALL','MB'};sizeg=[17 22];
own=strcmp(C(:,ch('component_weighting')),'own_COPE_weights') & ismember(C(:,ch('measured_COPE')),codes);
pooled=strcmp(S(:,sh('model')),'primary_pooled_within_group');
assert(sum(own)==18 && sum(pooled)==3,'Unexpected number of aggregate figure records.');
means=zeros(3,2,3,2);estimates=zeros(3,3);
for j=1:3
    mask=own & strcmp(C(:,ch('target_seed')),seed{j}) & strcmp(C(:,ch('target_COPE')),cope{j});
    for g=1:2
        for k=1:3
            idx=mask & strcmp(C(:,ch('measured_COPE')),codes{k}) & strcmp(C(:,ch('group')),groups{g});
            assert(sum(idx)==1 && str2double(C{idx,ch('n_paired')})==sizeg(g),'Missing fitted condition line.');
            means(j,g,k,:)=reshape(str2double(C(idx,[ch('visit1_mean') ch('visit2_mean')])),[1 1 1 2]);
        end
    end
    idx=pooled & strcmp(S(:,sh('ppi_seed')),seed{j}) & strcmp(S(:,sh('mask_defining_COPE')),cope{j});
    assert(sum(idx)==1 && str2double(S{idx,sh('n')})==39 && strcmp(S{idx,sh('fit_status')},'ok'), ...
        'Missing original 39-participant slope.');
    estimates(j,:)=str2double(S(idx,[sh('slope_pp_per_10_units') sh('ci95_low') sh('ci95_high')]));
end
assert(all(isfinite(means(:))) && all(isfinite(estimates(:))) && ...
    all(estimates(:,2)<=estimates(:,1) & estimates(:,1)<=estimates(:,3)),'Invalid figure quantities.');
end

function [C,ix]=readRows(path)
fid=fopen(path,'rt','n','UTF-8');assert(fid>=0,'Cannot open aggregate table.');closer=onCleanup(@()fclose(fid)); %#ok<NASGU>
header=fgetl(fid);names=strsplit(header,sprintf('\t'),'CollapseDelimiters',false);
assert(numel(unique(names))==numel(names),'Duplicate aggregate table header.');
ix=containers.Map(names,num2cell(1:numel(names))); C=cell(0,numel(names));
s=fgetl(fid);
while ischar(s)
    row=strsplit(s,sprintf('\t'),'CollapseDelimiters',false);
    assert(numel(row)==numel(names),'Invalid aggregate TSV row width.');C(end+1,:)=row; %#ok<AGROW>
    s=fgetl(fid);
end
end
