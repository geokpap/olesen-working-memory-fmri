function checkgrid(h)
c=ppi_config();
assert(numel(h.dims)>=3 && isequal(h.dims(1:3),c.grid) && max(abs(h.affine(:)-c.affine(:)))<1e-4, ...
    'Image differs from the 2-mm MNI analysis grid.');
end
