function [vol, labels, h] = getatlas(root, kind)
c=ppi_config(); kind=char(kind);
if strcmp(kind,'Cortical'), part='cort'; else, assert(strcmp(kind,'Subcortical'));part='sub';end
name=['HarvardOxford-' part '-maxprob-thr25-2mm.nii.gz'];
image=fullfile(root,name); if ~isfile(image),image=fullfile(root,'HarvardOxford',name);end
xml=fullfile(root,['HarvardOxford-' kind '.xml']);
expected=c.provenance.historical_assets_sha256;
assert(strcmpi(olesen.sha256(image),expected.(kind)) && strcmpi(olesen.sha256(xml),expected.([kind '_labels'])), ...
    'Harvard–Oxford atlas or labels differ from the published source.');
[vol,h]=ppi_nifti('read',image);checkgrid(h);vol=int16(vol);
doc=xmlread(xml);nodes=doc.getElementsByTagName('label');labels="Unlabeled";
for j=0:nodes.getLength()-1
    node=nodes.item(j); code=str2double(char(node.getAttribute('index')))+1;
    labels(code+1)=strtrim(string(char(node.getTextContent())));
end
assert(all(ismember(unique(vol(:)),find(strlength(labels)>0)-1)),'Undefined atlas label.');
end
