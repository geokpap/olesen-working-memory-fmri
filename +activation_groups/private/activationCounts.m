function [keep,counts,p30,p720]=activationCounts(clusterKeys,p,mapKeys,within,maps30,masks)
% Keys contain window (1 or 2), COPE, direction (1 or 2) and cluster Z.
assert(size(clusterKeys,2)==4 && size(mapKeys,2)==4 && size(mapKeys,1)==120);
assert(size(clusterKeys,1)==numel(p) && all(isfinite(p) & p>=0 & p<=.05));
bounds=[2.3 3.1]; p30=min(1,30*p); p720=min(1,720*p);
keep=clusterKeys(:,1)==1 & clusterKeys(:,4)==2.3 & p30<.05;
counts=zeros(4,5); observed=false(size(p));
for w=1:2
    for t=1:2
        z=bounds(t); row=(w-1)*2+t; voxelCounts=zeros(30,1); next=0;
        for k=1:15
            for d=1:2
                key=[w k d z]; im=all(mapKeys==key,2); assert(nnz(im)==1,'Missing or repeated signed map');
                selected=all(clusterKeys==key,2); observed=observed|selected;
                totals=[nnz(selected),nnz(p30(selected)<.05),nnz(p720(selected)<.05)];
                assert(within(im)==totals(1) && maps30(im)==totals(2),'Contradictory cluster counts');
                counts(row,1:3)=counts(row,1:3)+totals;
                next=next+1; voxelCounts(next)=masks(im);
            end
        end
        counts(row,4:5)=[min(voxelCounts),max(voxelCounts)];
    end
end
assert(all(observed),'Unexpected cluster outside the 120 native maps');
end
