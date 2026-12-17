function varargout=corrected_ppi_group(action,varargin)
% 'visit': native two-run fixed effects; 'comparison': participant changes and FLAME1.
switch char(action)
    case 'visit',varargout{1}=visit(varargin{:});
    case 'comparison',[varargout{1:nargout}]=comparison(varargin{:});
    otherwise,error('Use visit or comparison.');
end
end

function paths=visit(cache,r1,r2,environment)
c=ppi_config();paths=struct();
for s=c.seeds
    a=r1.(s);b=r2.(s);assert(~strcmp(a,b),'The two runs must be distinct.');
    sid=hash_bytes(string(olesen.sha256(fullfile(a,'DONE.json')))+"|"+string(olesen.sha256(fullfile(b,'DONE.json')))+"|"+environment);
    root=fullfile(cache,s,sid(1:24));vp=strings(15,1);
    for k=1:15
        sig=[sid ':' num2str(k)];final=fullfile(root,sprintf('cope%02d',k));vp(k)=final;
        if checked_stage(final,sig),continue;end
        [tmp,cleanup]=stage_folder(final); %#ok<NASGU>
        [m1,ref]=ppi_nifti('read',fullfile(a,'valid_support.nii.gz'));m2=ppi_nifti('read',fullfile(b,'valid_support.nii.gz'));
        mask=(m1>0)&(m2>0);assert(any(mask(:)));ppi_nifti('write',fullfile(tmp,'mask.nii.gz'),uint8(mask),ref);
        dofs=[str2double(strtrim(fileread(fullfile(a,'stats','dof')))),str2double(strtrim(fileread(fullfile(b,'stats','dof'))))];assert(all(isfinite(dofs)&dofs>0));
        for stat=["cope","varcope"]
            name=sprintf('%s%d.nii.gz',stat,k);v1=ppi_nifti('read',fullfile(a,'stats',name));v2=ppi_nifti('read',fullfile(b,'stats',name));
            if stat=="cope",y1=double(v1(mask));y2=double(v2(mask));else,w1=double(v1(mask));w2=double(v2(mask));end
            ppi_nifti('write',fullfile(tmp,stat+"_4d.nii.gz"),cat(4,v1,v2),ref);
        end
        [yy,vv]=fixed_reference(y1,y2,w1,w2);
        ppi_nifti('write',fullfile(tmp,'dof_4d.nii.gz'),cat(4,single(mask).*single(dofs(1)),single(mask).*single(dofs(2))),ref);
        ppi.historical_flame1('vest',fullfile(tmp,'design.mat'),[1;1],'mat');
        ppi.historical_flame1('vest',fullfile(tmp,'design.con'),1,'con');
        ppi.historical_flame1('vest',fullfile(tmp,'design.grp'),[1;1],'grp');
        args={'flameo','--copefile=cope_4d.nii.gz','--varcopefile=varcope_4d.nii.gz','--dofvarcopefile=dof_4d.nii.gz','--maskfile=mask.nii.gz','--designfile=design.mat','--tcontrastsfile=design.con','--covsplitfile=design.grp','--runmode=fe','--ld=stats'};
        ppi_command(args,tmp,'flameo.log');
        f=fullfile(tmp,'stats','mask.nii.gz');if isfile(f),assert(isequal(ppi_nifti('read',f)>0,mask),'Native fixed effects changed its supplied mask.');end
        names=["mask.nii.gz","design.mat","design.con","design.grp"];
        for stat=["cope1","varcope1","zstat1","tstat1","tdof_t1"]
            rel="stats/"+stat+".nii.gz";[v,h]=ppi_nifti('read',fullfile(tmp,rel));checkgrid(h);v=double(v(mask));
            if stat=="cope1",assert(all(abs(v-yy)<=1e-4+2e-5*abs(yy)),'Fixed-effects COPE failed inverse-variance check.');
            elseif stat=="varcope1",assert(all(abs(v-vv)<=1e-5+2e-5*abs(vv)),'Fixed-effects VARCOPE failed inverse-variance check.');
            elseif stat=="tdof_t1",assert(all(v>0));end
            names(end+1)=rel; %#ok<AGROW>
        end
        for f=["cope_4d","varcope_4d","dof_4d"],delete(fullfile(tmp,f+".nii.gz"));end
        entries=dir(fullfile(tmp,'stats','*.nii.gz'));
        for ix=1:numel(entries)
            leaf=entries(ix).name;if any(names=="stats/"+string(leaf)),continue;end
            p=fullfile(tmp,'stats',leaf);h=ppi_nifti('header',p);if numel(h.dims)==4,delete(p);end
        end
        save_receipt(tmp,names,sig);[ok,msg]=movefile(tmp,final);assert(ok,msg);clear cleanup;
    end
    paths.(s)=vp;
end
end

function [summary,clusters,products]=comparison(out,comparisonName,role,visits,envKey)
c=ppi_config();out=pathabs(out); comparisonName=string(comparisonName); role=string(role);
if comparisonName=="MB34_vs_ALL", cohort="MB34"; target=22;else,assert(comparisonName=="MB12_vs_ALL");cohort="MB12";target=21;end
v=visits(ismember(visits.cohort,["ALL",cohort]),:);
people=unique(v(:,{'cohort','participant'}),'rows');people.group=repmat("MB",height(people),1);people.group(people.cohort=="ALL")="ALL";people=sortrows(people,{'group','participant'});
assert(nnz(people.group=="ALL")==17 && nnz(people.group=="MB")==target && numel(unique(people.participant))==height(people));
root=fullfile(out,'group_models',comparisonName,extractBefore(string(envKey),25));change="combined_visit2_minus_visit1";
summary=table();clusters=table();prod=cell(0,6);
for seed=c.seeds
    for k=1:15
        sr=fullfile(root,seed);obs=v(v.seed==seed & v.cope==k,:);n=height(people);copes=strings(n,1);vars=copes;masks=copes;
        for i=1:n
            pair=sortrows(obs(obs.cohort==people.cohort(i)&obs.participant==people.participant(i),:),'visit');
            assert(isequal(pair.visit,[1;2]),'Two ordered visits required.');
            p1=fullfile(out,pair.visit_dir(1));p2=fullfile(out,pair.visit_dir(2));
            sub=fullfile(sr,'subjects',people.group(i),people.participant(i),sprintf('cope%02d',k));
            ch=ppi.historical_flame1('difference',fullfile(sub,change), ...
                fullfile(p1,'stats','cope1.nii.gz'),fullfile(p1,'stats','varcope1.nii.gz'),fullfile(p1,'mask.nii.gz'), ...
                fullfile(p2,'stats','cope1.nii.gz'),fullfile(p2,'stats','varcope1.nii.gz'),fullfile(p2,'mask.nii.gz'));
            copes(i)=ch.cope;vars(i)=ch.varcope;masks(i)=ch.mask;
            receiptIfNeeded(sub,change+"/"+["cope.nii.gz","varcope.nii.gz","mask.nii.gz"],char(envKey));
        end
        for model=c.models
            fitDir=fullfile(sr,'models',change,sprintf('cope%d',k),model);clDir=fullfile(sr,'clusters',sprintf('cope%d',k),model);
            fit=ppi.historical_flame1('fit',fitDir,char(model),people.group,copes,vars,masks);
            selected=people(model=="ALL_vs_MB"|people.group==model,:);roster=table((1:height(selected))',selected.group,selected.participant,'VariableNames',{'row','group','subject'});
            olesen.writeTsv(roster,fullfile(fitDir,'participants.tsv'));
            receiptIfNeeded(fitDir,["mask.nii.gz","participants.tsv"],char(envKey));
            [raw,map]=ppi.historical_flame1('cluster',clDir,fit);
            raw.direction=string(raw.direction);map.direction=string(map.direction);
            assert(height(map)==4 && numel(unique(map.direction))==2 && isequal(sort(unique(map.cluster_forming_Z)),[2.3;3.1]));
            indexNames=strings(1,height(map));
            for j=1:height(map)
                indexNames(j)=sprintf('%s_Z%s_index.nii.gz',map.direction(j),strrep(num2str(map.cluster_forming_Z(j)),'.','p'));
            end
            receiptIfNeeded(clDir,indexNames,char(envKey));
            fields=table(repmat(comparisonName,height(map),1),repmat(role,height(map),1),repmat(seed,height(map),1), ...
                repmat(k,height(map),1),repmat(c.names(k),height(map),1),repmat(model,height(map),1), ...
                'VariableNames',{'comparison','role','seed','cope','contrast_name','model'});
            raw=renamevars(raw,'cluster_FWE_p_within_map','cluster_FWE_p');
            raw.cluster_FWE_p_across_2160_maps=min(ones(height(raw),1),2160*raw.cluster_FWE_p);
            raw.cluster_FWE_p_across_1080_maps=min(ones(height(raw),1),1080*raw.cluster_FWE_p);
            raw.cluster_FWE_p_between_720_maps=min(ones(height(raw),1),720*raw.cluster_FWE_p);
            if model~="ALL_vs_MB",raw.cluster_FWE_p_between_720_maps(:)=NaN;end
            base=fields(ones(height(raw),1),:);base.participants=repmat(fit.n,height(raw),1);
            con=[base,raw];
            map.within_map_cluster_FWE=.05*ones(height(map),1);map.surviving_clusters_historical_2160=zeros(height(map),1);map.surviving_clusters_two_comparison_1080=zeros(height(map),1);
            for j=1:height(map)
                included=raw.direction==map.direction(j)&raw.cluster_forming_Z==map.cluster_forming_Z(j);
                assert(nnz(included)==map.surviving_clusters(j));
                map.surviving_clusters_historical_2160(j)=nnz(raw.cluster_FWE_p_across_2160_maps(included)<.05);
                map.surviving_clusters_two_comparison_1080(j)=nnz(raw.cluster_FWE_p_across_1080_maps(included)<.05);
            end
            piece=[fields,map];if width(summary)==0,summary=piece;else,summary=[summary;piece];end %#ok<AGROW>
            if width(clusters)==0,clusters=con;else,clusters=[clusters;con];end %#ok<AGROW>
            prod(end+1,:)={comparisonName,seed,k,model,extractAfter(string(fitDir),strlength(string(out))+1),extractAfter(string(clDir),strlength(string(out))+1)}; %#ok<AGROW>
        end
    end
end
assert(height(summary)==540);
summary=summary(:,{'comparison','role','seed','cope','contrast_name','model','participants','direction','cluster_forming_Z', ...
    'mask_voxels','within_map_cluster_FWE','surviving_clusters','smallest_reported_surviving_cluster_p', ...
    'surviving_clusters_historical_2160','surviving_clusters_two_comparison_1080'});
clusters=clusters(:,{'comparison','role','seed','cope','contrast_name','model','participants','direction','cluster_forming_Z', ...
    'cluster_id','voxels','cluster_FWE_p','cluster_FWE_p_across_2160_maps','cluster_FWE_p_across_1080_maps', ...
    'cluster_FWE_p_between_720_maps','peak_Z','peak_x_mm','peak_y_mm','peak_z_mm','center_x_mm','center_y_mm','center_z_mm'});
products=cell2table(prod,'VariableNames',{'comparison','seed','cope','model','fit','clusters'});
for key=["comparison","seed","model","fit","clusters"],products.(key)=string(products.(key));end
products.cope=str2double(string(products.cope));
end
function receiptIfNeeded(path,names,signature)
if ~isfile(fullfile(path,'.ppi_complete.json')),save_receipt(path,names,signature);else,assert(checked_stage(path,signature));end
end
