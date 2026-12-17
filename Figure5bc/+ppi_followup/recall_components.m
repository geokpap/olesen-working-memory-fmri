function [components,decreases] = recall_components(B)
% Two-run, two-visit fixed-effects decomposition in three native group clusters.
% Includes the independently checked own-COPE6 neural decrease used in panel B.
T=B.targets; P=B.people; V=B.visits; rows=struct([]); decreases=zeros(height(P),height(T));
change='combined_visit2_minus_visit1';
for j=1:height(T)
    seed=T.seed(j); target=T.contrast(j); mask=B.masks{j}; comparator=2;
    if target==13,comparator=4;end
    codes=[2 4 6 target]; measure=[codes 6 comparator];
    if target==13, parentName="WM5 minus WM3 recall";else,parentName="WM5 minus Control recall";end
    terms=["Control recall","WM3 recall","WM5 recall",parentName,"WM5 recall", ...
           string(choose(comparator==2,"Control recall","WM3 recall"))];
    estimates=zeros(height(P),6,3);
    for i=1:height(P)
        days=cell(2,1);
        for day=1:2
            v=V(V.participant==P.participant(i) & V.seed==seed & V.visit==day,:);
            folders=[v.run1_dir(1),v.run2_dir(1)];
            nv=nnz(mask); effect=zeros(2,nv,4); variance=effect; saved=zeros(nv,4);
            for run=1:2
                assert(all(readImage(folders(run),"valid_support.nii.gz",mask)>0),'Outside run support.');
                for c=1:4
                    k=codes(c);
                    effect(run,:,c)=readImage(folders(run),compose("stats/cope%d.nii.gz",k),mask)';
                    variance(run,:,c)=readImage(folders(run),compose("stats/varcope%d.nii.gz",k),mask)';
                end
            end
            other=find(codes==comparator);
            [own,wm5,comp]=combineRuns(effect,variance,other);
            for c=1:4
                loc=v.visit_dir(v.cope==codes(c));assert(isscalar(loc),'Duplicate or missing visit COPE.');
                assert(all(readImage(loc,"mask.nii.gz",mask)>0),'Outside visit support.');
                saved(:,c)=readImage(loc,"stats/cope1.nii.gz",mask);
                compare(own(:,c),saved(:,c),'Visit COPE disagrees with fixed-effects inputs.');
            end
            days{day}=[saved,wm5,comp];
        end
        delta=days{2}-days{1};
        for c=1:4
            folder=fullfile(B.group,seed,"subjects",P.group(i),P.participant(i),compose("cope%02d",codes(c)));
            if c==3
                assert(all(readImage(folder,fullfile(change,'mask.nii.gz'),mask)>0),'WM5 group-input support missing.');
            end
            native=readImage(folder,fullfile(change,'cope.nii.gz'),mask);
            compare(delta(:,c),native,'Paired difference disagrees with group input.');
        end
        decreases(i,j)=-mean(delta(:,3));
        estimates(i,:,1)=mean(days{1},1);
        estimates(i,:,2)=mean(days{2},1);
        estimates(i,:,3)=mean(delta,1);
    end
    for c=1:6
        for g=["ALL","MB"]
            val=reshape(estimates(P.group==g,c,:),[],3);
            av=mean(val,1); sd=std(val,0,1);
            w=choose(c<=4,"own_COPE_weights","parent_contrast_weights");
            r=struct('comparison',"MB34_vs_ALL",'target_seed',seed,'target_COPE',target, ...
                'target_direction',"MB_gt_ALL",'cluster_Z_threshold',2.3,'cluster_id',1, ...
                'target_voxels',nnz(mask),'component_weighting',w,'measured_COPE',measure(c), ...
                'quantity',terms(c),'group',g,'n_paired',size(val,1),'visit1_mean',av(1), ...
                'visit2_mean',av(2),'paired_change_mean',av(3),'visit1_SD',sd(1), ...
                'visit2_SD',sd(2),'paired_change_SD',sd(3));
            if isempty(rows),rows=r;else,rows(end+1)=r;end %#ok<AGROW>
        end
    end
end
components=sortrows(struct2table(rows(:)),{'target_seed','target_COPE','component_weighting','measured_COPE','group'});
assert(height(components)==36,'Expected 36 aggregate component rows.');
end

function out=choose(test,a,b)
if test,out=a;else,out=b;end
end

function compare(first,reference,reason)
assert(isequal(size(first),size(reference)) && all(abs(first-reference)<=2e-4+2e-5*abs(reference),'all'),reason);
end
