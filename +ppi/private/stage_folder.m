function [tmp,cleanup]=stage_folder(final)
parent=fileparts(final);if ~isfolder(parent),mkdir(parent);end
tmp=tempname(parent);mkdir(tmp);
cleanup=onCleanup(@()discard(tmp));
end
function discard(tmp)
if isfolder(tmp),rmdir(tmp,'s');end
end
