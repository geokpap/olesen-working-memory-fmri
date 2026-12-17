function products=run_corrected_ppi(runsTsv,seedSource,atlasDir,outDir,preflightOnly)
% Run the three seed analyses for both windows. Preflight validates inputs without fitting.
if nargin<5,preflightOnly=false;end
c=ppi_config();roster=ppi.corrected_ppi_inputs('roster',runsTsv);masks=seed_archive(seedSource);
getatlas(atlasDir,'Cortical');getatlas(atlasDir,'Subcortical'); % Verify local atlas digests.
keys=unique(roster.feat_dir);bindings=containers.Map('KeyType','char','ValueType','any');ids=strings(numel(keys),1);
for j=1:numel(keys)
    i=find(roster.feat_dir==keys(j),1);r=ppi.corrected_ppi_inputs('bind',roster(i,:));
    support=ppi_nifti('read',fullfile(r.source,'mask.nii.gz'))>0;
    for seed=c.seeds,assert(all(support(masks.(seed))),'An included run fails to cover a fixed seed.');end
    bindings(char(keys(j)))=r;ids(j)=r.signature;
end
if preflightOnly
    products=struct('roster_rows',height(roster),'unique_run_folders',numel(keys),'seed_counts',arrayfun(@(s)nnz(masks.(s)),c.seeds));
    return
end
assert(nargin>=4 && strlength(string(outDir))>0,'A dedicated private output directory is required.');
out=pathabs(outDir);release=fileparts(fileparts(mfilename('fullpath')));
sources=[string(release);keys;string(pathabs(runsTsv));string(pathabs(seedSource));string(pathabs(atlasDir))];
for p=sources.'
    assert(~strcmp(string(out),p) && ~startsWith(string(out),p+filesep) && ~startsWith(p,string(out)+filesep), ...
        'Keep output outside the source release and private input trees.');
end
assert(strcmp(getenv('FSLOUTPUTTYPE'),'NIFTI_GZ'),'Set FSLOUTPUTTYPE=NIFTI_GZ before launching FSL.');
native=["film_gls","fslmaths","flameo","fslmerge","smoothest","fsl-cluster"];
toolHashes=strings(numel(native),1);
for j=1:numel(native)
    n=char(native(j));[status,val]=system(['command -v ' olesen.shquote(n)]);
    if status~=0 && strcmp(n,'fsl-cluster'),val=fullfile(getenv('FSLDIR'),'bin','cluster');end
    f=pathabs(strtrim(val));assert(isfile(f),'Required native FSL tool unavailable: %s.',n);toolHashes(j)=olesen.sha256(f);
end
src=fileparts(mfilename('fullpath'));files=[dir(fullfile(src,'*.m'));dir(fullfile(src,'private','*.m'));dir(fullfile(src,'assets','*.json')); ...
    dir(fullfile(release,'+activation_groups','historical_flame1.m'));dir(fullfile(release,'+activation_groups','private','*.m'));dir(fullfile(release,'+olesen','*.m'))];
hashes=strings(numel(files),1);for j=1:numel(files),hashes(j)=olesen.sha256(fullfile(files(j).folder,files(j).name));end
provenanceHash=string(olesen.sha256(getenv('OLESEN_PPI_PROVENANCE')));
env=hash_bytes(join([hashes;toolHashes;provenanceHash],"|"));inputKey=hash_bytes(join([string(env);string(olesen.sha256(runsTsv));ids],"|"));
marker=fullfile(out,'.ppi_job.json');
if ~isfolder(out),mkdir(out);end
existing=string({dir(out).name});assert(isfile(marker)||all(ismember(existing,[".","..",".ppi_lock"])), ...
    'Use an empty directory or resume a matching completed-input job.');
file=java.io.RandomAccessFile(fullfile(out,'.ppi_lock'),'rw');
try
    channel=file.getChannel();lock=channel.tryLock();assert(~isempty(lock),'Another job owns this output folder.');
catch failure
    file.close();rethrow(failure);
end
unlock=onCleanup(@()releaseLock(lock,file)); %#ok<NASGU>
if isfile(marker),tag=jsondecode(fileread(marker));assert(strcmp(tag.key,inputKey),'Input identity changed; use a separate job directory.');
else,olesen.writeJson(struct('key',inputKey),marker);end
runFits=containers.Map('KeyType','char','ValueType','any');
for j=1:numel(keys)
    r=bindings(char(keys(j)));
    runFits(char(keys(j)))=ppi.corrected_ppi_firstlevel(fullfile(out,'run_models'),r,masks,env);
end
selected=unique(roster(:,{'cohort','participant','visit'}),'rows');lines=cell(0,8);
for j=1:height(selected)
    row=selected(j,:);subset=roster(roster.cohort==row.cohort&roster.participant==row.participant&roster.visit==row.visit,:);
    subset=sortrows(subset,'run');assert(isequal(subset.run,[1;2]));
    a=runFits(char(subset.feat_dir(1))); b=runFits(char(subset.feat_dir(2)));
    paired=ppi.corrected_ppi_group('visit',fullfile(out,'visit_models'),a,b,env);
    for seed=c.seeds
        for k=1:15
            rel=@(p)extractAfter(string(p),strlength(string(out))+1);
            lines(end+1,:)={row.cohort,row.participant,row.visit,seed,k,rel(paired.(seed)(k)),rel(a.(seed)),rel(b.(seed))}; %#ok<AGROW>
        end
    end
end
visits=cell2table(lines,'VariableNames',{'cohort','participant','visit','seed','cope','visit_dir','run1_dir','run2_dir'});
for key=["cohort","participant","seed","visit_dir","run1_dir","run2_dir"],visits.(key)=string(visits.(key));end
visits.visit=str2double(string(visits.visit));visits.cope=str2double(string(visits.cope));
olesen.writeTsv(visits,fullfile(out,'private_visit_models.tsv'));
windows=["MB34_vs_ALL","MB12_vs_ALL"];roles=["primary","secondary"];
for j=1:2
    [summary,clusters,products]=ppi.corrected_ppi_group('comparison',out,windows(j),roles(j),visits,inputKey);
    atlas=ppi.corrected_ppi_anatomy(clusters,products,atlasDir,out);
    dest=fullfile(out,windows(j));if ~isfolder(dest),mkdir(dest);end
    olesen.writeTsv(summary,fullfile(dest,'PPI_CONTRAST_SUMMARY.tsv'));olesen.writeTsv(clusters,fullfile(dest,'PPI_CLUSTERS.tsv'));
    olesen.writeTsv(atlas,fullfile(dest,'PPI_BETWEEN_GROUP_ATLAS.tsv'));olesen.writeTsv(products,fullfile(dest,'group_products.tsv'));
    olesen.writeJson(struct('comparison',windows(j),'role',roles(j),'code_and_tools_key',env,'inputs_key',inputKey, ...
        'tests_in_window',height(summary),'within_map_FWE',.05,'across_map_multiplier',2160),fullfile(dest,'METHODS.json'));
end
products=ppi.report_tables(fullfile(out,windows(1)),fullfile(out,windows(2)),fullfile(out,'tables'));
end

function releaseLock(lock,file)
try,lock.release();catch, end
file.close();
end
