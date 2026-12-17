function masks=seed_archive(source)
% Extract only the three named aggregate masks from a local archive or directory.
c=ppi_config(); masks=struct(); isZip=~isfolder(source);
if isZip,base=tempname;mkdir(base);remove=onCleanup(@()rmdir(base,'s'));else,base=source;end %#ok<NASGU>
for name=c.seeds
    member=['seeds/' char(name) '.nii.gz'];
    if isZip,archive_member(source,member,base);end
    [a,h]=ppi_nifti('read',fullfile(base,member));checkgrid(h);
    assert(all(a(:)==0|a(:)==1));b=a>0;expected=c.provenance.seed_geometry.(name);
    bytes=permute(uint8(b),[3 2 1]); % Match C-order in the historical binary SHA.
    assert(nnz(b)==expected.corrected_voxels && strcmp(hash_bytes(bytes(:)),expected.sha256_bool),'Seed geometry differs from published support.');
    masks.(name)=b;
end
end
