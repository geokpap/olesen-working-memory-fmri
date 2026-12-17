function tags=siemens_csa(metadata)
% Decode the Siemens image CSA payload using the private creator's group slot.
fn=fieldnames(metadata); bytes=[]; rawField='';
for j=1:numel(fn)
    token=regexpi(fn{j},'^Private_0029_00([0-9A-F]{2})$','tokens','once');
    if isempty(token), continue; end
    owner=metadata.(fn{j}); owner=strtrim(char(owner(:).'));
    if ~strcmp(strrep(owner,char(0),''),'SIEMENS CSA HEADER'), continue; end
    want=['Private_0029_' token{1} '10']; k=find(strcmpi(fn,want),1);
    if ~isempty(k), rawField=fn{k}; break; end
end
if ~isempty(rawField), bytes=uint8(metadata.(rawField)); end
assert(~isempty(bytes),'Missing Siemens image CSA private creator or payload');
b=bytes(:).'; p=1; v2=numel(b)>=8 && isequal(char(b(1:4)),'SV10');
if v2, p=9; end
n=u32(); u32(); assert(n>=1 && n<=1000,'Invalid CSA tag count'); tags=struct(); base=[];
for j=1:n
    name=strz(take(64)); vm=i32(); take(4); i32(); count=i32(); i32();
    assert(count>=0 && count<=1000 && vm>=0,'Invalid CSA item count');
    if j==2, base=count; end
    if vm==0, maxvals=count; else, maxvals=vm; end
    wanted=ismember(name,{'NumberOfImagesInMosaic','MosaicRefAcqTimes','SliceNormalVector'}); vals=[];
    for k=1:count
        x0=i32(); x1=i32(); i32(); i32();
        if v2, len=x1;
        else
            assert(~isempty(base),'Unsupported ambiguous first CSA1 tag item'); len=x0-base;
            if len<0 || p+len-1>numel(b), break; end
        end
        assert(len>=0 && p+len-1<=numel(b),'CSA item length out of bounds');
        if k>maxvals, assert(len==0,'Unexpected surplus CSA item'); continue; end
        data=take(len); take(mod(-len,4));
        if wanted && len>0
            v=str2double(strz(data)); assert(isfinite(v),'Invalid numeric CSA value'); vals(end+1)=v; %#ok<AGROW>
        elseif wanted && len==0
            maxvals=k-1;
        end
    end
    if wanted, assert(~isfield(tags,name),'Duplicate CSA timing/geometry field'); tags.(name)=vals; end
end
    function x=take(count)
        assert(p+count-1<=numel(b),'Truncated CSA payload'); x=b(p:p+count-1); p=p+count;
    end
    function x=u32()
        a=double(take(4)); x=a*[1;256;65536;16777216];
    end
    function x=i32()
        x=u32(); if x>=2^31, x=x-2^32; end
    end
end
function s=strz(b)
where=find(b==0,1); if ~isempty(where), b=b(1:where-1); end
s=char(b);
end
