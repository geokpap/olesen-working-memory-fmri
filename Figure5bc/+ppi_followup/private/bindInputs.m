function B = bindInputs(root,mode)
% Bind masks, participants and visit manifests to the three reported group models.
root = string(char(java.io.File(char(root)).getCanonicalPath()));
T = targets(); comp = "MB34_vs_ALL";
if mode == "manifest"
    product = olesen.readTsv(fullfile(root,comp,"group_products.tsv"));
    clusterRows = olesen.readTsv(fullfile(root,comp,"PPI_CLUSTERS.tsv"));
    groupRoot = "";
    for j=1:height(T)
        use = string(product.comparison)==comp & string(product.model)=="ALL_vs_MB" & ...
              string(product.seed)==T.seed(j) & asNumber(product.cope)==T.contrast(j);
        assert(sum(use)==1,'Missing or duplicated native PPI group product.');
        fit = inside(root,string(product.fit(use)));
        cl = inside(root,string(product.clusters(use)));
        gr = fit;
        for n=1:5, gr = string(fileparts(gr)); end
        label = compose("cope%d",T.contrast(j));
        assert(fit==fullfile(gr,T.seed(j),"models","combined_visit2_minus_visit1",label,"ALL_vs_MB") && ...
               cl==fullfile(gr,T.seed(j),"clusters",label,"ALL_vs_MB"),'Unexpected group product layout.');
        assert(groupRoot=="" || groupRoot==gr,'Selected masks belong to different comparisons.');
        groupRoot = gr;
    end
elseif mode == "native"
    entries = dir(fullfile(root,"group_models",comp,"*","PPI_CLUSTERS.tsv"));
    expected = "03c218cd575645c63ac2fee01a2aaa527fc55dde2c134adddec5c579a28976a5";
    archive = fullfile(root,"reports",comp,"Olesen_MB34_vs_ALL_taskdefined_STCcorrected_PPI_RESULTS.zip");
    report = string(tempname); olesen.zipMember(archive,"PPI_CLUSTERS.tsv",report);
    discard = onCleanup(@()delete(report)); %#ok<NASGU>
    assert(strcmpi(olesen.sha256(report),expected),'Original published cluster report differs.');
    ok = false(size(entries));
    for k=1:numel(entries)
        ok(k) = strcmpi(olesen.sha256(fullfile(entries(k).folder,entries(k).name)),expected);
    end
    assert(nnz(ok)==1,'Expected one native fit matching the original PPI cluster report.');
    groupRoot = string(entries(ok).folder);
    clusterRows = olesen.readTsv(fullfile(groupRoot,'PPI_CLUSTERS.tsv'));
else
    error('Mode must be manifest or native.');
end
masks = cell(3,1); people = table();
for j=1:3
    name = compose("cope%d",T.contrast(j));
    z = string(clusterRows.comparison)==comp & string(clusterRows.role)=="primary" & ...
        string(clusterRows.seed)==T.seed(j) & asNumber(clusterRows.cope)==T.contrast(j) & ...
        string(clusterRows.model)=="ALL_vs_MB" & string(clusterRows.direction)=="MB_gt_ALL" & ...
        asNumber(clusterRows.cluster_forming_Z)==2.3 & asNumber(clusterRows.cluster_id)==1;
    assert(nnz(z)==1 && asNumber(clusterRows.voxels(z))==T.count(j) && ...
        asNumber(clusterRows.cluster_FWE_p_across_2160_maps(z))<.05,'Unrecognized selected cluster.');
    peak = [asNumber(clusterRows.peak_x_mm(z)),asNumber(clusterRows.peak_y_mm(z)),asNumber(clusterRows.peak_z_mm(z))];
    assert(isequal(peak,T.peak(j,:)),'Selected cluster peak changed.');
    cl = fullfile(groupRoot,T.seed(j),"clusters",name,"ALL_vs_MB");
    idx = readImage(cl,"MB_gt_ALL_Z2p3_index.nii.gz");
    assert(all(idx>=0 & idx==floor(idx),'all'),'Invalid cluster indices.');
    masks{j} = idx==1;
    voxel = round((peak-[90 -126 -72])./[-2 2 2])+1;
    assert(nnz(masks{j})==T.count(j) && masks{j}(voxel(1),voxel(2),voxel(3)), ...
        'Selected mask extent or peak differs.');
    fit = fullfile(groupRoot,T.seed(j),"models","combined_visit2_minus_visit1",name,"ALL_vs_MB");
    assert(all(readImage(fit,"mask.nii.gz",masks{j})>0),'Cluster outside group fit mask.');
    person = olesen.readTsv(checkedFile(fit,"participants.tsv"));
    P = table(string(person.group),string(person.subject),'VariableNames',{'group','participant'});
    assert(height(P)==39 && sum(P.group=="ALL")==17 && sum(P.group=="MB")==22 && ...
        numel(unique(P.participant))==39 && isequal(P,sortrows(P,{'group','participant'})), ...
        'Unexpected roster/order.');
    if j>1, assert(isequal(P,people),'Participant rosters differ between masks.'); end
    people=P;
end
if mode=="manifest"
    allRows=olesen.readTsv(fullfile(root,"private_visit_models.tsv"));
    V=allRows(ismember(string(allRows.cohort),["ALL" "MB34"]) & ismember(string(allRows.seed),unique(T.seed)),:);
    V.group=repmat("MB",height(V),1); V.group(string(V.cohort)=="ALL")="ALL";
    V.participant=string(V.participant); V.seed=string(V.seed);
    V.visit=asNumber(V.visit); V.cope=asNumber(V.cope);
    for field=["run1_dir","run2_dir","visit_dir"]
        values=string(V.(field)); [paths,~,lookup]=unique(values);
        for n=1:numel(paths), paths(n)=inside(root,paths(n)); end
        V.(field)=paths(lookup);
    end
    assert(all(V.run1_dir~=V.run2_dir),'Duplicate run in a visit.');
else
    V=nativeVisits(root,groupRoot,people);
end
assert(all(ismember(V(:,{'group','participant'}),people)) && ...
    all(ismember(V.visit,[1 2])) && all(ismember(V.cope,1:15)) && ...
    height(unique(V(:,{'participant','visit','seed','cope'})))==height(V),'Unbound or duplicate visit model.');
for i=1:height(people)
    for day=1:2
        for seed=unique(T.seed)'
            v=V(V.participant==people.participant(i) & V.visit==day & V.seed==seed,:);
            assert(isequal(sort(v.cope),(1:15)') && numel(unique(v.run1_dir))==1 && ...
                numel(unique(v.run2_dir))==1,'Incomplete visit family or inconsistent run pair.');
        end
    end
end
B=struct('root',root,'group',groupRoot,'people',people,'targets',T,'masks',{masks},'visits',V);
end

function path=inside(root,value)
f=java.io.File(char(value)); assert(~f.isAbsolute(),'Manifest expects relative paths.');
path=string(char(java.io.File(char(fullfile(root,value))).getCanonicalPath()));
assert(startsWith(path,root+string(filesep)) && isfolder(path),'Missing or redirected manifest path.');
end
