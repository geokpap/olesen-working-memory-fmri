function folders=corrected_ppi_firstlevel(cache,run,masks,environment)
% Native multiple-condition FILM fit of each anatomical seed for one FEAT run.
c=ppi_config();folders=struct();need=false(1,numel(c.seeds));
identity=hash_bytes(run.signature+"|"+string(environment));
for j=1:numel(c.seeds)
    s=c.seeds(j); final=fullfile(cache,identity(1:20),s);folders.(s)=char(final);
    need(j)=~checked_stage(final,[identity ':' char(s)]);
end
if ~any(need),return;end
[mask,reference]=ppi_nifti('read',fullfile(run.source,'mask.nii.gz'));checkgrid(reference);
[data,bh]=ppi_nifti('read',fullfile(run.source,'filtered_func_data.nii.gz')); checkgrid(bh);
ntime=size(run.design,1);assert(isequal(size(data),[c.grid,ntime])); data=reshape(data,[],ntime);
signals=struct();
for j=reshape(find(need),1,[])
    s=c.seeds(j);seed=masks.(s);assert(all(mask(seed)>0),'Seed lies outside run coverage.');
    signals.(s)=mean(double(data(seed(:),:)),1).';
end
clear data;
for j=reshape(find(need),1,[])
    s=c.seeds(j); [tmp,cleanup]=stage_folder(folders.(s)); %#ok<NASGU>
    X=ppi.ppi_algorithm(run.design,signals.(s));
    img=reshape(single(X(:,8:13).'),1,1,6,ntime);
    ppi_nifti('write',fullfile(tmp,'interaction_unfiltered.nii.gz'),img,reference);
    ppi_command({'fslmaths','interaction_unfiltered.nii.gz','-bptf',num2str(run.highpass/(2*run.tr),17),'-1','interaction_filtered.nii.gz'},tmp,'interaction_filter.log');
    a=ppi_nifti('read',fullfile(tmp,'interaction_filtered.nii.gz'));assert(isequal(size(a),size(img)));
    series=double(reshape(a,6,ntime).');X(:,8:13)=series-mean(series,1);
    delete(fullfile(tmp,'interaction_unfiltered.nii.gz'));delete(fullfile(tmp,'interaction_filtered.nii.gz'));
    C=zeros(15,size(X,2));C(:,8:13)=run.weights;
    rankX=rank(X);delta=C-C*pinv(X)*X;expected=size(X,1)-rankX-1;
    assert(all(isfinite(X(:))) && max(abs(delta(:)))<1e-7 && expected>0,'Non-estimable PPI contrast.');
    ppi.historical_flame1('vest',fullfile(tmp,'design.mat'),X,'mat');
    ppi.historical_flame1('vest',fullfile(tmp,'design.con'),C,'con');
    copyfile(fullfile(run.source,'design.fsf'),fullfile(tmp,'source_design.fsf'));
    copyfile(fullfile(run.source,'mask.nii.gz'),fullfile(tmp,'mask.nii.gz'));
    args=[{'film_gls',['--in=' char(fullfile(run.source,'filtered_func_data.nii.gz'))],'--rn=stats','--pd=design.mat','--con=design.con'},run.options];
    ppi_command(args,tmp,'film_gls.log');
    dof=str2double(strtrim(fileread(fullfile(tmp,'stats','dof'))));assert(abs(dof-expected)<.001 && dof>0,'Unexpected FILM degrees of freedom.');
    support=(mask>0);
    names=["design.mat","design.con","source_design.fsf","mask.nii.gz","stats/dof","MODEL_SPEC.json","valid_support.nii.gz"];
    for k=1:15
        for stat=["cope","varcope","zstat"]
            path=sprintf('stats/%s%d.nii.gz',stat,k);[v,h]=ppi_nifti('read',fullfile(tmp,path));checkgrid(h);
            if stat=="varcope",assert(all(v(:)>=0),'Negative native variance.');support=support&(v>0);end
            names(end+1)=path; %#ok<AGROW>
        end
    end
    assert(any(support(:)));ppi_nifti('write',fullfile(tmp,'valid_support.nii.gz'),uint8(support),reference);
    spec=struct('seed',s,'rank',rankX,'residual_dof',dof,'tr_seconds',run.tr,'highpass_seconds',run.highpass, ...
        'source_first_level',run.source,'native_film_options',{run.options},'source_files',{run.files},'source_sha256',run.hashes, ...
        'design_columns','six task, standardized seed, six interactions, then original nuisance columns');
    olesen.writeJson(spec,fullfile(tmp,'MODEL_SPEC.json'));
    % The native run discarded redundant 4-D FILM outputs after validating every retained contrast.
    entries=dir(fullfile(tmp,'stats','*.nii.gz'));
    for ix=1:numel(entries)
        leaf=entries(ix).name;if any(names=="stats/"+string(leaf)),continue;end
        p=fullfile(tmp,'stats',leaf);h=ppi_nifti('header',p);if numel(h.dims)==4,delete(p);end
    end
    % Detect changes to source files during fitting, including BOLD bytes.
    for q=1:numel(run.files),assert(strcmpi(olesen.sha256(fullfile(run.source,run.files{q})),run.hashes(q)));end
    save_receipt(tmp,names,[identity ':' char(s)]);[ok,msg]=movefile(tmp,folders.(s));assert(ok,msg);clear cleanup;
end
end
