function evidence=firstlevel_completion(output,fsf)
% Accept the legacy FEAT report variant only after independently verifying its final stop job.
evidence=[]; observed={}; fatal='(?im)^\s*(?:error:|fatal error\>|child process exited abnormally\>|segmentation fault\>|traceback \(most recent call last\):)';
try
    first=observe(fsf,false); last=ns(first); s=activation_preprocessing.firstlevel_fsf('inspect_fsf',fsf); m=s.settings;
    if s.analysis~=7 || (isKey(m,'fmri(nftests_real)') && str2double(m('fmri(nftests_real)'))~=0), return; end
    [loc,stem]=fileparts(fsf); con=fullfile(loc,[stem '.con']); if ~isfile(con), con=fullfile(output,'design.con'); end
    observe(con,false); [header,mat]=activation_preprocessing.mb34_ffx_inputs('read_matrix',con); n=size(mat,1);
    decl=regexp(header,'(?m)^/NumContrasts\s+(\d+)\s*$','tokens','once'); if ~isempty(decl) && str2double(decl{1})~=n, return; end
    raw=cell(1,3); names={'report_poststats.html','report_log.html','report_stats.html'};
    for i=1:3
        p=fullfile(output,names{i}); observe(p,false); raw{i}=fileread(p);
        if isempty(regexpi(raw{i},'</body>\s*</html>\s*$','once')), return; end
    end
    log=regexprep(raw{2},'<[^>]+>',' ');
    if ~isempty(regexp(log,fatal,'once')) || isempty(regexp(log,'\<tsplot\s+\.\s+-f\s+filtered_func_data\s+-o\s+tsplot\>','once')), return; end
    rawlog=fullfile(output,'report.log');
    if isfile(rawlog), observe(rawlog,true); if ~isempty(regexp(fileread(rawlog),fatal,'once')), return; end; end
    stop=regexpi(raw{1},'<!--\s*poststatstsplotstop\s*-->','start','once'); if isempty(stop), return; end
    html=raw{1}(1:stop-1);
    targets=regexpi(html,'<(?:a\>[^>]*?\<href|img\>[^>]*?\<src)\s*=\s*(?:"([^"]*)"|''([^'']*)''|([^\s>]+))','tokens');
    links=cellfun(@(t)strjoin(t,''),targets,'UniformOutput',false);
    for k=1:n
        for ext={'html','png'}
            rel=sprintf('tsplot/tsplot_zstat%d.%s',k,ext{1}); if ~any(strcmp(links,rel)), return; end
            last=max(last,ns(observe(fullfile(output,rel),false)));
        end
        for stat={'cope','varcope','zstat'}
            p=fullfile(output,'stats',sprintf('%s%d.nii.gz',stat{1},k)); last=max(last,ns(observe(p,false)));
        end
    end
    p=fullfile(output,'stats','dof'); last=max(last,ns(observe(p,false))); df=str2double(strtrim(fileread(p))); if ~isfinite(df)||df<=0, return; end
    listing=dir(fullfile(output,'logs')); stops={}; times=int64([]);
    for j=1:numel(listing)
        name=listing(j).name; if isempty(regexp(name,'^feat[0-5]_[A-Za-z0-9_]+\.[eo]\d+$','once')), continue; end
        p=fullfile(output,'logs',name); st=observe(p,true);
        if st.bytes && ~isempty(regexp(fileread(p),fatal,'once')), return; end
        tok=regexp(name,'^feat5_stop\.([eo])(\d+)$','tokens','once');
        if ~isempty(tok), stops(end+1,:)={tok{2},tok{1},p,st.bytes}; times(end+1)=ns(st); end %#ok<AGROW>
    end
    if isempty(stops), return; end
    ids=unique(stops(times==max(times),1)); if numel(ids)~=1, return; end
    subset=strcmp(stops(:,1),ids{1});
    if ~isequal(sort(stops(subset,2)),{'e';'o'}) || any(times(subset)<last) || any(cell2mat(stops(subset,4))~=0), return; end
    for j=1:size(observed,1)
        if ~isequal(observed{j,2},activation_preprocessing.verified_io('stamp',observed{j,1})), return; end
    end
    evidence=struct('method','verified_poststats_and_final_stop_logs','contrast_count',n,'stop_job_id',ids{1},'stop_logs',{stops(subset,3)});
catch
    % An actively written report can be incomplete; leave the caller polling.
    evidence=[];
end
    function st=observe(path,emptyOK)
        st=activation_preprocessing.verified_io('stamp',path); assert(emptyOK || st.bytes>0);
        observed(end+1,:)={path,st};
    end
end
function t=ns(stamp)
v=javaMethod('parse','java.time.Instant',stamp.mtime); t=int64(v.getEpochSecond())*int64(1000000000)+int64(v.getNano());
end
