function atlasRows=corrected_ppi_anatomy(clusters,products,atlasDir,root)
% Describe the Harvard–Oxford peak and whole-cluster overlap in each between-group cluster.
rows=clusters(string(clusters.model)=="ALL_vs_MB",:);
cols={'comparison','role','seed','cope','contrast_name','model','direction','cluster_forming_Z','cluster_id','voxels','cluster_FWE_p','peak_x_mm','peak_y_mm','peak_z_mm'};
atlasRows=rows(:,cols);n=height(rows);
atlasRows.peak_atlas_lookup=strings(n,1);atlasRows.peak_ho_cortical_label=strings(n,1);
atlasRows.peak_ho_subcortical_label=strings(n,1);
atlasRows.ho_subcortical_cerebral_white_matter_pct=zeros(n,1);atlasRows.ho_subcortical_cerebral_cortex_pct=zeros(n,1);
atlasRows.ho_cortical_labeled_region_pct=zeros(n,1);atlasRows.top_ho_cortical_labels=strings(n,1);
atlasRows.top_ho_subcortical_labels=strings(n,1);
[cx,cl]=getatlas(atlasDir,'Cortical');[sc,sl]=getatlas(atlasDir,'Subcortical');
white=find(ismember(lower(sl),["left cerebral white matter","right cerebral white matter"]))-1;
grey=find(ismember(lower(sl),["left cerebral cortex","right cerebral cortex"]))-1;
assert(numel(white)==2 && numel(grey)==2);last="";
for j=1:n
    r=rows(j,:);sel=products.model=="ALL_vs_MB"&products.seed==r.seed&products.cope==r.cope;
    assert(nnz(sel)==1);folder=fullfile(root,products.clusters(sel));
    name=sprintf('%s_Z%s_index.nii.gz',r.direction,strrep(num2str(r.cluster_forming_Z),'.','p'));
    idxfile=string(fullfile(folder,name));
    if idxfile~=last
        [idx,ref]=ppi_nifti('read',idxfile);checkgrid(ref);
        assert(all(idx(:)>=0 & idx(:)==round(idx(:))),'Invalid categorical PPI cluster indices.');last=idxfile;
    end
    b=idx==r.cluster_id;assert(nnz(b)==r.voxels && any(b(:)),'Cluster and index disagree.');
    pos=ref.affine\[r.peak_x_mm;r.peak_y_mm;r.peak_z_mm;1];ijk=round(pos(1:3))+1;
    if max(abs(pos(1:3)+1-ijk))<1e-3 && all(ijk>=1) && all(ijk<=size(b).') && b(ijk(1),ijk(2),ijk(3))
        k=sub2ind(size(b),ijk(1),ijk(2),ijk(3));atlasRows.peak_atlas_lookup(j)="Verified cluster voxel";
        atlasRows.peak_ho_cortical_label(j)=cl(double(cx(k))+1);atlasRows.peak_ho_subcortical_label(j)=sl(double(sc(k))+1);
    else,atlasRows.peak_atlas_lookup(j)="Reported peak could not be bound to an indexed cluster voxel";end
    atlasRows.ho_subcortical_cerebral_white_matter_pct(j)=100*nnz(ismember(sc(b),white))/nnz(b);
    atlasRows.ho_subcortical_cerebral_cortex_pct(j)=100*nnz(ismember(sc(b),grey))/nnz(b);
    atlasRows.ho_cortical_labeled_region_pct(j)=100*nnz(cx(b))/nnz(b);
    atlasRows.top_ho_cortical_labels(j)=top(cx(b),cl);atlasRows.top_ho_subcortical_labels(j)=top(sc(b),sl);
end
end
function text=top(labels,names)
ids=unique(labels(labels>0));counts=arrayfun(@(x)nnz(labels==x),ids);
[~,order]=sortrows([-double(counts(:)),double(ids(:))],[1 2]);order=order(1:min(3,numel(order)));out=strings(numel(order),1);
for j=1:numel(order),k=order(j);out(j)=sprintf('%s (%.2f%%)',names(1+double(ids(k))),100*counts(k)/numel(labels));end
text=join(out,' | ');if isempty(text),text="";end
end
