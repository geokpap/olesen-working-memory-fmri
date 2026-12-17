function [maps,clusters]=cluster_summary(rows,summary,comparison,role,cope,contrast,nAll,nMb)
% Label the native between-group signed maps and apply the prespecified 30-map correction.
assert(height(summary)==4,'Expected both directions at both cluster thresholds');
mapData=cell(4,11); keys=strings(4,1);
for i=1:4
    d=string(summary.direction(i)); z=summary.cluster_forming_Z(i);
    assert(ismember(d,["ALL_gt_MB","MB_gt_ALL"]) && ismember(z,[2.3,3.1]) && summary.participants(i)==nAll+nMb);
    keys(i)=d+"_"+string(z);
    if isempty(rows), selected=zeros(0,1);
    else, selected=rows.cluster_FWE_p_within_map(string(rows.direction)==d & rows.cluster_forming_Z==z); end
    assert(numel(selected)==summary.surviving_clusters(i),'Cluster table disagrees with map summary');
    small=NaN; if ~isempty(selected), small=min(selected); end
    reported=str2double(string(summary.smallest_reported_surviving_cluster_p(i)));
    assert(isequaln(small,reported),'Within-map minimum disagrees');
    mapData(i,:)={string(comparison),string(role),cope,string(contrast),d,z,nAll,nMb,summary.mask_voxels(i),numel(selected),small};
end
assert(numel(unique(keys))==4,'Duplicate direction/threshold');
names={'comparison','role','cope','contrast_name','direction','cluster_forming_Z','n_ALL','n_MB','mask_voxels','surviving_clusters_within_map','min_cluster_FWE_p_within_map'};
maps=cell2table(mapData,'VariableNames',names);
maps.surviving_clusters_after_30_signed_maps=zeros(4,1);
for i=1:4
    if ~isempty(rows)
        subset=string(rows.direction)==string(maps.direction(i)) & rows.cluster_forming_Z==maps.cluster_forming_Z(i);
        maps.surviving_clusters_after_30_signed_maps(i)=nnz(30*rows.cluster_FWE_p_within_map(subset)<.05);
    end
end
n=height(rows); metadata=table(repmat(string(comparison),n,1),repmat(string(role),n,1),...
    repmat(cope,n,1),repmat(string(contrast),n,1),'VariableNames',names(1:4));
clusters=[metadata rows]; clusters.cluster_FWE_p_bonferroni_30_maps=min(1,30*clusters.cluster_FWE_p_within_map);
end
