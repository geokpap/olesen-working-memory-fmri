function files=tables(mode, output, varargin)
% Export manuscript Tables 1/S3/S4/S5 from original native archives or two refits.
% activation_groups.tables('archives',out,nativeFLAME,primaryTFCE,earlierTFCE)
% activation_groups.tables('runs',out,interventionOutput,firstTwoOutput)
mode=char(mode); output=canonicalPath(output); windows=["MB34_vs_ALL","MB12_vs_ALL"];
work=tempname; mkdir(work); guard=onCleanup(@()rmdir(work,'s')); %#ok<NASGU>
if strcmp(mode,'archives')
    assert(numel(varargin)==3,'Pass native FLAME and the primary, then earlier, TFCE archives');
    native=extractMembers(varargin{1},fullfile(work,'flame'),{'METHODS.json','CONTRAST_SUMMARY.tsv','CLUSTERS.tsv'});
    meta=olesen.readJson(fullfile(native,'METHODS.json'));
    assert(strcmp(meta.plan,'Olesen_taskdefined_STCcorrected_between_group_FLAME1_v1'),'Wrong native FLAME1 plan');
    maps=olesen.readTsv(fullfile(native,'CONTRAST_SUMMARY.tsv')); clusters=olesen.readTsv(fullfile(native,'CLUSTERS.tsv'));
    tf=cell(2,1);
    for j=1:2
        tf{j}=extractMembers(varargin{j+1},fullfile(work,sprintf('s%d',j)),{'METHODS.json','ADJUSTED_TFCE_RESULTS.tsv'});
        m=olesen.readJson(fullfile(tf{j},'METHODS.json')); cohorts=["MB_days3and4","MB_days1and2"];
        assert(strcmp(m.plan,'Corrected task-defined between-group adjusted TFCE sensitivity') && ...
            strcmp(m.cohort,cohorts(j)+" versus ALL_days1and2"),'Wrong native TFCE comparison');
    end
elseif strcmp(mode,'runs')
    assert(numel(varargin)==2,'Pass completed primary then earlier run outputs');
    tf=varargin; mapList=cell(2,1); clusterList=cell(2,1); tags=["intervention","first_two"];
    for j=1:2
        meta=olesen.readJson(fullfile(tf{j},'COMPLETE.json'));
        assert(strcmp(meta.analysis,'all') && strcmp(meta.window,tags(j)),'Incorrect output/window');
        mapList{j}=olesen.readTsv(fullfile(tf{j},'CONTRAST_SUMMARY.tsv')); clusterList{j}=olesen.readTsv(fullfile(tf{j},'CLUSTERS.tsv'));
    end
    maps=vertcat(mapList{:}); clusters=vertcat(clusterList{:});
else, error('Mode must be archives or runs');
end
[names,weights]=contrasts();
s3=[table((1:15)',names,'VariableNames',{'cope','contrast'}),array2table(weights,'VariableNames',cellstr(names(1:6)))];
dirs=["ALL_gt_MB","MB_gt_ALL"]; thresholds=[2.3 3.1];
assert(height(maps)==120 && ~ismember('branch',clusters.Properties.VariableNames),'Expected 120 native directional maps');
idnames={'comparison','cope','direction','cluster_forming_Z','cluster_id'};
assert(height(unique(clusters(:,idnames),'rows'))==height(clusters),'Duplicate cluster record');
assert(all(ismember(maps.cope,1:15)) && all(string(maps.contrast_name)==names(maps.cope)),'Unexpected contrast label');
mapKeys=numericKeys(maps,windows,dirs); clusterKeys=numericKeys(clusters,windows,dirs);
[keep,counts,clusters.p_x30,clusters.p_x720]=activationCounts(clusterKeys,clusters.cluster_FWE_p_within_map,...
    mapKeys,maps.surviving_clusters_within_map,maps.surviving_clusters_after_30_signed_maps,maps.mask_voxels);
s4=table(repelem(windows(:),2),repmat(thresholds(:),2,1),'VariableNames',{'window','cluster_forming_Z'});
s4=[s4,array2table(counts,'VariableNames',{'within_map','x30','x720','min_mask_voxels','max_mask_voxels'})];
t1=clusters(keep,:);
t1=t1(:,{'cope','contrast_name','direction','voxels','peak_x_mm','peak_y_mm','peak_z_mm','peak_Z','cluster_FWE_p_within_map','p_x30','p_x720'});
t1.Properties.VariableNames{'contrast_name'}='contrast'; t1.Properties.VariableNames{'cluster_FWE_p_within_map'}='p_within_map';
t1=sortrows(t1,{'cope','voxels'},{'ascend','descend'});
v=cell(6,5); pos=0;
for j=1:2
    t=olesen.readTsv(fullfile(tf{j},'ADJUSTED_TFCE_RESULTS.tsv')); assert(height(t)==6,'Expected six directional tests');
    for k=10:12
        pos=pos+1; v(pos,1:3)={windows(j),k,names(k)};
        for s=1:2
            row=t(t.cope==k & string(t.direction)==dirs(s),:); assert(height(row)==1);
            p=row.spatial_FWE_min_p; adj=row.minimum_p_with_family_adjustment;
            assert(isfinite(p) && p>=0 && p<=1 && abs(adj-min(1,6*p))<1e-7,'Invalid adjusted TFCE result');
            v{pos,s+3}=string(sprintf('%.4f',adj));
        end
    end
end
s5=cell2table(v,'VariableNames',{'window','cope','contrast','ALL_gt_MB','MB_gt_ALL'});
if ~isfolder(output), mkdir(output); end
files=fullfile(string(output),["Table_1.tsv","Supplementary_Table_3.tsv","Supplementary_Table_4.tsv","Supplementary_Table_5.tsv"]);
outTables={t1,s3,s4,s5}; for j=1:4, olesen.writeTsv(outTables{j},files(j)); end
end

function keys=numericKeys(t,windows,dirs)
[knownWindow,w]=ismember(string(t.comparison),windows); [knownDir,d]=ismember(string(t.direction),dirs);
assert(all(knownWindow) && all(knownDir),'Unknown comparison or direction');
keys=[w,t.cope,d,t.cluster_forming_Z];
end

function dest=extractMembers(source,dest,members)
% Copy only explicitly named aggregate tables and methods, leaving other ZIP assets untouched.
mkdir(dest); archive=java.util.zip.ZipFile(canonicalPath(source)); closing=onCleanup(@()archive.close()); %#ok<NASGU>
opts=javaArray('java.nio.file.CopyOption',0);
for i=1:numel(members)
    name=members{i}; item=archive.getEntry(name); assert(~isempty(item) && ~item.isDirectory(),'Missing archive member: %s',name);
    stream=archive.getInputStream(item); streamGuard=onCleanup(@()stream.close());
    path=java.io.File(fullfile(dest,name)); java.nio.file.Files.copy(stream,path.toPath(),opts);
    clear streamGuard
end
end
