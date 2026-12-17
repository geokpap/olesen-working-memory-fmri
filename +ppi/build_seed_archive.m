function outputZip=build_seed_archive(runsTsv,visitMaskTsv,historicalCommon,atlasDir,outputZip)
% Reconstruct historical seeds with the exact original coverage and check their binary hashes.
c=ppi_config();r=ppi.corrected_ppi_inputs('roster',runsTsv);v=olesen.readTsv(visitMaskTsv);
assert(isequal(v.Properties.VariableNames,{'cohort','participant','visit','mask'}));
v.cohort=string(v.cohort);v.participant=string(v.participant);v.visit=str2double(string(v.visit));
required=unique(r(:,{'cohort','participant','visit'}),'rows');actual=v(:,{'cohort','participant','visit'});
assert(isequal(sortrows(required),sortrows(actual)),'Visit coverage roster differs.');
old=c.provenance.historical_assets_sha256;id=olesen.sha256(historicalCommon);
assert(strcmp(id,old.reference_common)&&strcmp(id,old.all_runs_common),'The historical coverage image differs.');
[cover,h]=ppi_nifti('read',historicalCommon);checkgrid(h);cover=cover>0;folders=unique(r.feat_dir);
files=string(fullfile(folders,'mask.nii.gz'));vroot=fileparts(pathabs(visitMaskTsv));
for j=1:height(v),files(end+1)=pathabs(v.mask(j),vroot);end %#ok<AGROW>
for f=unique(files(:)).',[a,ah]=ppi_nifti('read',f);checkgrid(ah);cover=cover&a>0;end
[cort,cl]=getatlas(atlasDir,'Cortical');[sub,sl]=getatlas(atlasDir,'Subcortical');
hip=ismember(sub,[findId(sl,'left hippocampus'),findId(sl,'right hippocampus')]);
pcc=cort==findId(cl,'cingulate gyrus, posterior');
left=reshape(c.affine(1,1)*(0:c.grid(1)-1)+c.affine(1,4),[],1,1)<0;
mfg=(cort==findId(cl,'middle frontal gyrus')) & left;
nodes={hip,pcc,mfg};temp=tempname;mkdir(temp);cln=onCleanup(@()rmdir(temp,'s')); %#ok<NASGU>
mkdir(fullfile(temp,'seeds'));
for j=1:3
    s=c.seeds(j);ppi_nifti('write',fullfile(temp,'seeds',s+".nii.gz"),uint8(nodes{j}&cover),h);
end
seed_archive(temp);assert(~isfile(outputZip),'Output already exists.');folder=fileparts(pathabs(outputZip));if ~isfolder(folder),mkdir(folder);end
zip(outputZip,{'seeds'},temp);
end
function i=findId(labels,label)
inds=find(contains(lower(labels),lower(label)));assert(isscalar(inds),'Missing or ambiguous seed label.');i=inds-1;
end
