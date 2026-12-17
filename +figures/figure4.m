function [fig,manifest]=figure4(template,archive,out,cases,titles)
% Render the two selected learning clusters on the 2-mm MNI anatomy.
% Accept native single-pipeline group ZIP or regenerated intervention fit directory.
% cases: two rows [COPE cluster_id extent peak_x peak_y peak_z], supplied privately.
% titles: two corresponding cell strings. No selected cluster results are embedded.
assert(isequal(size(cases),[2 6]) && iscell(titles) && numel(titles)==2, ...
    'Supply two private cluster selections and panel titles.');
if ~isfolder(out), mkdir(out); end
work=tempname; mkdir(work); cleanup=onCleanup(@()rmdir(work,'s'));
if isfolder(archive)
    done=olesen.readJson(fullfile(archive,'COMPLETE.json'));
    assert(strcmp(done.window,'intervention')&&ismember(string(done.analysis),["all","flame"]),'Wrong group output.');
end
summary=fetch(archive,'CLUSTERS.tsv',work,'clusters.tsv');
rows=olesen.readTsv(summary); [base,G]=canonical(template);
assert(all(isfinite(base),'all'),'Nonfinite anatomy.');
vox=sort(base(base>0)); p=1+(numel(vox)-1)*.995;
scale=vox(floor(p))+(p-floor(p))*(vox(ceil(p))-vox(floor(p)));
palette=[187 57 25;235 100 27;255 174 40;255 241 120]/255;
colors=interp1(linspace(2.3,4.1,4),palette,linspace(2.3,4.1,256),'linear');
fig=figure('Name','WM5 learning clusters','Color','w','Units','inches','Position',[1 1 6.3 4.82]);
manifest=struct('template_sha256',olesen.sha256(template),'orientation','neurological (L on left)','panels',[]);
for j=1:2
    cope=cases(j,1); id=cases(j,2); extent=cases(j,3); peak=cases(j,4:6);
    selected=rows.comparison=="MB34_vs_ALL" & rows.role=="primary" & rows.cope==cope ...
        & rows.cluster_id==id & rows.cluster_forming_Z==2.3 & rows.direction=="ALL_gt_MB";
    assert(nnz(selected)==1,'Ambiguous or missing cluster.'); row=rows(selected,:);
    if isfolder(archive)
        zname=sprintf('models/combined_visit2_minus_visit1/cope%d/ALL_vs_MB/stats/zstat1.nii.gz',cope);
        iname=sprintf('clusters/cope%d/ALL_vs_MB/ALL_gt_MB_Z2p3_index.nii.gz',cope);
    else
        zname=sprintf('MB34_vs_ALL/cope%02d/stats/zstat1.nii.gz',cope);
        iname=sprintf('MB34_vs_ALL/cope%02d/clusters/ALL_gt_MB_Z2p3_index.nii.gz',cope);
    end
    zpath=fetch(archive,zname,work,sprintf('z%d.nii.gz',j)); ipath=fetch(archive,iname,work,sprintf('i%d.nii.gz',j));
    [z,Z]=canonical(zpath); [index,I]=canonical(ipath);
    assert(isequal(size(base),size(z),size(index)),'MNI grid size differs.');
    for d=1:3
        assert(max(abs(G{d}-Z{d}))<1e-5 && max(abs(G{d}-I{d}))<1e-5,'MNI affine differs.');
    end
    mask=index==id; assert(nnz(mask)==extent && row.voxels==extent && all(z(mask)>=2.3),'Cluster geometry differs.');
    z(~mask)=NaN; maxZ=max(z,[],'all','omitnan');
    assert(abs(maxZ-row.peak_Z)<=.0051,'Cluster Z maximum differs.');
    peakIndex=zeros(1,3);
    for d=1:3, [dist,peakIndex(d)]=min(abs(G{d}-peak(d))); assert(dist<1e-5,'Peak off MNI grid.'); end
    assert(z(peakIndex(1),peakIndex(2),peakIndex(3))==maxZ,'Archived coordinate is not the cluster peak.');
    top=.93-(j-1)*.443;
    annotation(fig,'textbox',[.014 top .96 .061],'String',[char('a'+j-1) '   ' titles{j}], ...
        'EdgeColor','none','FontWeight','bold','FontSize',11,'Interpreter','none','VerticalAlignment','middle');
    dims=[2 3 1]; names={'Coronal','Axial','Sagittal'}; xyz='xyz';
    xlims={[-96 96],[-96 96],[-112 80]}; ylims={[-75 97],[-106 80],[-75 97]};
    for k=1:3
        d=dims(k); plane={':',':',':'}; plane{d}=peakIndex(d); rest=setdiff(1:3,d,'stable');
        background=squeeze(base(plane{:})).'; overlay=squeeze(z(plane{:})).';
        grays=repmat(max(0,min(1,background/scale)),1,1,3);
        pos=[.014+(k-1)*.329 top-.344 .319 .344];
        ax=axes('Parent',fig,'Position',pos,'Color','k','Box','off'); hold(ax,'on');
        gx=G{rest(1)}; gy=G{rest(2)}; limitsX=gx([1 end]); limitsY=gy([1 end]);
        underlay=image(ax,limitsX,limitsY,grays);
        if isprop(underlay,'Interpolation'), underlay.Interpolation='bilinear'; end
        colorIx=max(1,min(256,1+floor(256*(overlay-2.3)/(4.1-2.3)))); colorIx(~isfinite(colorIx))=1;
        rgb=reshape(colors(colorIx(:),:),[size(overlay) 3]);
        image(ax,limitsX,limitsY,rgb,'AlphaData',double(isfinite(overlay)));
        axis(ax,'image'); set(ax,'YDir','normal','XTick',[],'YTick',[]); xlim(ax,xlims{k}); ylim(ax,ylims{k});
        sides={'L','R'}; if d==1, sides={'P','A'}; end
        text(ax,.03,.94,sides{1},'Units','normalized','Color','white','FontWeight','bold','FontSize',8);
        text(ax,.97,.94,sides{2},'Units','normalized','HorizontalAlignment','right','Color','white','FontWeight','bold','FontSize',8);
        annotation(fig,'textbox',[pos(1) pos(2)-.050 pos(3) .049],'String', ...
            sprintf('%s   %s = %d mm',names{k},xyz(d),peak(d)),'HorizontalAlignment','center','EdgeColor','none','FontSize',8);
    end
    record=struct('contrast',titles{j},'zstat',zname,'index',iname,'zstat_sha256',olesen.sha256(zpath), ...
        'index_sha256',olesen.sha256(ipath),'cluster_ID',id,'voxels',extent,'MNI_peak_mm',peak, ...
        'peak_Z',maxZ,'within_map_p',row.cluster_FWE_p_within_map, ...
        'adjusted_30',row.cluster_FWE_p_bonferroni_30_maps,'adjusted_720',min(1,720*row.cluster_FWE_p_within_map));
    if j==1, manifest.panels=record; else, manifest.panels(j)=record; end
end
annotation(fig,'textbox',[.03 .014 .50 .05],'String','Greater change in ALL than MB','EdgeColor','none','FontSize',8);
ax=axes('Parent',fig,'Position',[.59 .049 .34 .018]);
image(ax,[2.3 4.1],[0 1],reshape(colors,[1 256 3]));
set(ax,'YTick',[],'XTick',[2.3 2.9 3.5 4.1],'FontSize',7);
text(ax,-.06,.5,'Z','Units','normalized','FontAngle','italic','HorizontalAlignment','right');
exportgraphics(fig,fullfile(out,'Figure_4_WM5_learning_option.png'),'Resolution',450);
exportgraphics(fig,fullfile(out,'Figure_4_WM5_learning_option.pdf'),'ContentType','image','Resolution',450);
olesen.writeJson(manifest,fullfile(out,'figure4_provenance.json'));
end
function path=fetch(archive,name,work,alias)
if isfolder(archive), path=fullfile(archive,name); else, path=fullfile(work,alias); olesen.zipMember(archive,name,path); end
end
function [v,grid]=canonical(path)
[h,v]=activation_preprocessing.nifti('read',path);
assert(ndims(v)==3,'Expected a 3-D image.'); A=h.affine;
[~,order]=max(abs(A(1:3,1:3)),[],2); order=order(:).';
assert(numel(unique(order))==3,'Oblique or degenerate orientation.');
B=A(1:3,order); assert(max(abs(B-diag(diag(B))),[],'all')<1e-5,'Expected axis-aligned MNI image.');
v=permute(v,order); grid=cell(1,3);
for d=1:3
    grid{d}=A(d,4)+(0:size(v,d)-1)*B(d,d);
    if B(d,d)<0, v=flip(v,d); grid{d}=fliplr(grid{d}); end
end
end
