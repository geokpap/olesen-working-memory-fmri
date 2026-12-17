function fig=brain_maps(template,selectionFile,outFile)
% Generic MNI cluster overlay renderer adapted for Figures 4 and 5a.
% This is a new code-only renderer, not the exact archived final artwork.
% Private TSV columns: zmap, indexmap, cluster_id, peak_x_mm, peak_y_mm,
% peak_z_mm, title, sign. sign must be +1 or -1 for the signed Z map.
% One row per displayed cluster, ordered to match the intended panels.
T=olesen.readTsv(selectionFile);
req={'zmap','indexmap','cluster_id','peak_x_mm','peak_y_mm','peak_z_mm','title','sign'};
assert(all(ismember(req,T.Properties.VariableNames)) && height(T)>0,'Invalid selection table.');
[base,G]=canonical(template); v=sort(base(base>0 & isfinite(base)));
assert(~isempty(v),'Empty anatomical template.'); scale=v(max(1,ceil(.995*numel(v))));
n=height(T); fig=figure('Color','white','Units','inches','Position',[1 1 7 max(2.7,2.25*n)]);
layout=tiledlayout(fig,n,3,'Padding','compact','TileSpacing','compact');
for j=1:n
    [z,Z]=canonical(resolve(T.zmap(j),selectionFile));
    [idx,I]=canonical(resolve(T.indexmap(j),selectionFile));
    assert(isequal(size(base),size(z),size(idx)),'Image dimensions differ.');
    for d=1:3
        assert(max(abs(G{d}-Z{d}))<1e-5 && max(abs(G{d}-I{d}))<1e-5,'MNI grid differs.');
    end
    sg=T.sign(j); assert(ismember(sg,[-1 1]),'Sign must be +1 or -1.');
    z=double(z)*sg; mask=idx==T.cluster_id(j); assert(any(mask(:)),'Empty selected cluster.');
    assert(all(isfinite(z(mask))) && all(z(mask)>0),'Signed Z map and selected mask disagree.');
    z(~mask)=NaN; peak=[T.peak_x_mm(j),T.peak_y_mm(j),T.peak_z_mm(j)];
    k=zeros(1,3); for d=1:3,[distance,k(d)]=min(abs(G{d}-peak(d))); assert(distance<1e-5,'Peak off grid.');end
    assert(mask(k(1),k(2),k(3)),'Selected peak outside cluster.');
    maxZ=max(z,[],'all','omitnan'); minZ=min(z,[],'all','omitnan');
    if maxZ<=minZ, maxZ=minZ+eps(minZ); end
    if sg>0, palette=interp1([0 1],[.72 .12 .10;1 .94 .45],linspace(0,1,256));
    else, palette=interp1([0 1],[.12 .26 .70;.45 .93 1],linspace(0,1,256));end
    for d=[2 3 1]
        ax=nexttile(layout); slice={':',':',':'}; slice{d}=k(d); rest=setdiff(1:3,d,'stable');
        b=squeeze(base(slice{:})).'; a=squeeze(z(slice{:})).';
        grays=repmat(max(0,min(1,b/scale)),1,1,3);
        gx=G{rest(1)}; gy=G{rest(2)}; image(ax,gx([1 end]),gy([1 end]),grays); hold(ax,'on');
        ci=1+floor(255*(a-minZ)/(maxZ-minZ)); ci(~isfinite(ci))=1; ci=max(1,min(256,ci));
        rgb=reshape(palette(ci(:),:),[size(a) 3]);
        image(ax,gx([1 end]),gy([1 end]),rgb,'AlphaData',double(isfinite(a)));
        set(ax,'YDir','normal','XTick',[],'YTick',[],'Color','black'); axis(ax,'image');
        views={'Sagittal','Coronal','Axial'}; xyz='xyz';
        title(ax,sprintf('%s: %s %s = %g mm',char(string(T.title(j))),views{d},xyz(d),peak(d)), ...
            'Interpreter','none','FontSize',8);
        if d==1, left='P';right='A';else,left='L';right='R';end
        text(ax,.03,.96,left,'Units','normalized','Color','white','FontWeight','bold');
        text(ax,.97,.96,right,'Units','normalized','Color','white','HorizontalAlignment','right','FontWeight','bold');
        colormap(ax,palette); clim(ax,[minZ maxZ]);
        if d==1, cb=colorbar(ax);cb.Label.String='|Z|';end
    end
end
[~,~,ext]=fileparts(outFile);
if strcmpi(ext,'.pdf'),exportgraphics(fig,outFile,'ContentType','image','Resolution',450);
else,exportgraphics(fig,outFile,'Resolution',450);end
end
function p=resolve(p,tablePath)
p=char(string(p)); if ~java.io.File(p).isAbsolute(),p=fullfile(fileparts(tablePath),p);end
assert(isfile(p),'Missing map input.');
end
function [v,grid]=canonical(path)
[h,v]=activation_preprocessing.nifti('read',path); v=double(v); assert(ndims(v)==3,'Expected a 3-D image.');
A=h.affine; [~,order]=max(abs(A(1:3,1:3)),[],2);order=order(:).';
assert(numel(unique(order))==3,'Oblique or degenerate orientation.'); B=A(1:3,order);
assert(max(abs(B-diag(diag(B))),[],'all')<1e-5,'Expected axis-aligned MNI image.');
v=permute(v,order);grid=cell(1,3);
for d=1:3
    grid{d}=A(d,4)+(0:size(v,d)-1)*B(d,d);
    if B(d,d)<0,v=flip(v,d);grid{d}=fliplr(grid{d});end
end
end
