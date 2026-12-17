function report=report_tables(primary,secondary,outDir)
% Read two original aggregate ZIPs or result directories, and generate Table 2 and Supplementary Table 6.
[a,main]=one(primary,"MB34_vs_ALL");[b,earlier]=one(secondary,"MB12_vs_ALL");
assert(isequal(a(:,1:2),b(:,1:2)));
counts=[a(:,1:2),renamevars(a(:,3:4),{'within','corrected'},{'intervention_window_within_map','intervention_window_x2160'}), ...
    renamevars(b(:,3:4),{'within','corrected'},{'first_two_MB_within_map','first_two_MB_x2160'})];
if ~isfolder(outDir),mkdir(outDir);end
olesen.writeTsv(main,fullfile(outDir,'table_2.tsv'));olesen.writeTsv(counts,fullfile(outDir,'supplementary_table_6_counts.tsv'));
olesen.writeTsv(earlier,fullfile(outDir,'supplementary_table_6_earlier_clusters.tsv'));
report=struct('table2',main,'supplement6_counts',counts,'supplement6_earlier_clusters',earlier);
end

function [counts,selected]=one(source,comparison)
c=ppi_config();
if isfolder(source),folder=source;
else
    folder=tempname;mkdir(folder);cln=onCleanup(@()rmdir(folder,'s')); %#ok<NASGU>
    for f=["PPI_CLUSTERS.tsv","PPI_CONTRAST_SUMMARY.tsv","PPI_BETWEEN_GROUP_ATLAS.tsv"],archive_member(source,char(f),folder);end
end
s=olesen.readTsv(fullfile(folder,'PPI_CONTRAST_SUMMARY.tsv'));r=olesen.readTsv(fullfile(folder,'PPI_CLUSTERS.tsv'));at=olesen.readTsv(fullfile(folder,'PPI_BETWEEN_GROUP_ATLAS.tsv'));
assert(all(string(s.comparison)==comparison)&&all(string(r.comparison)==comparison)&&all(string(at.comparison)==comparison));
sk=keys(s);rk=keys(r);ck=rk+"|"+string(r.cluster_id);ak=keys(at)+"|"+string(at.cluster_id);between=string(r.model)=="ALL_vs_MB";
assert(height(s)==540 && numel(unique(sk))==540 && all(ismember(rk,sk)) && numel(unique(ck))==height(r) ...
    && numel(unique(ak))==height(at) && isequal(sort(ak),sort(ck(between))),'Incorrect signed-map or atlas inventory.');
assert(all(r.cluster_FWE_p>=0&r.cluster_FWE_p<=.05) && all(abs(min(ones(height(r),1),r.cluster_FWE_p*2160)-r.cluster_FWE_p_across_2160_maps)<1e-12),'Invalid ×2,160 probabilities.');
counts=table('Size',[0 4],'VariableTypes',{'string','double','double','double'},'VariableNames',{'model','threshold_Z','within','corrected'});
for model=c.models
    dirs=[model+"_positive",model+"_negative"];if model=="ALL_vs_MB",dirs=["ALL_gt_MB","MB_gt_ALL"];end
    for z=[2.3 3.1]
        n=0;adjusted=0;
        for seed=c.seeds
            for k=1:15
                for dir=dirs
                    key=join([seed,string(k),model,dir,string(z)],"|");
                    i=find(sk==key);assert(isscalar(i),'Missing or duplicate signed PPI map.');
                    cluster=(rk==key);ncl=nnz(cluster);nadj=nnz(cluster & (r.cluster_FWE_p_across_2160_maps<.05));
                    assert(ncl==s.surviving_clusters(i) && nadj==s.surviving_clusters_historical_2160(i),'Cluster count differs from signed-map table.');
                    n=n+ncl;adjusted=adjusted+nadj;
                end
            end
        end
        counts(end+1,:)={model,z,n,adjusted}; %#ok<AGROW>
    end
end
select=between & (r.cluster_FWE_p_across_2160_maps<.05);selected=r(select,:);[ok,index]=ismember(ck(select),ak);assert(all(ok));
selected.peak_ho_cortical_label=string(at.peak_ho_cortical_label(index));
selected.peak_ho_subcortical_label=string(at.peak_ho_subcortical_label(index));
selected.top_ho_cortical_labels=string(at.top_ho_cortical_labels(index));
selected.manuscript_target=strings(height(selected),1);
% The historical label mapping includes study-derived cluster geometry.
% Supply it externally to preserve the exact manuscript labels; otherwise use atlas labels.
labelFile=getenv('OLESEN_PPI_TARGET_LABELS');
if isempty(labelFile)
    selected.manuscript_target=selected.peak_ho_cortical_label;
else
    targets=olesen.readTsv(labelFile);
    required={'comparison','seed','cope','voxels','peak_x_mm','peak_y_mm','peak_z_mm','manuscript_target'};
    assert(all(ismember(required,targets.Properties.VariableNames)), 'Missing target mapping columns.');
    for j=1:height(targets)
        which=string(selected.comparison)==string(targets.comparison(j)) & ...
            string(selected.seed)==string(targets.seed(j)) & selected.cope==targets.cope(j) & ...
            selected.voxels==targets.voxels(j) & ...
            all([selected.peak_x_mm,selected.peak_y_mm,selected.peak_z_mm]== ...
                [targets.peak_x_mm(j),targets.peak_y_mm(j),targets.peak_z_mm(j)],2);
        selected.manuscript_target(which)=string(targets.manuscript_target(j));
    end
end
selected.sortIndex=double(string(selected.seed)=="left_middle_frontal");
selected=sortrows(selected,{'cope','sortIndex','seed'});selected=selected(:,{'comparison','seed','cope','contrast_name','direction','cluster_forming_Z','cluster_id','voxels','manuscript_target', ...
    'peak_x_mm','peak_y_mm','peak_z_mm','peak_Z','cluster_FWE_p','cluster_FWE_p_across_2160_maps','peak_ho_cortical_label','peak_ho_subcortical_label','top_ho_cortical_labels'});
end

function k=keys(t)
k=string(t.seed)+"|"+string(t.cope)+"|"+string(t.model)+"|"+string(t.direction)+"|"+string(t.cluster_forming_Z);
end
