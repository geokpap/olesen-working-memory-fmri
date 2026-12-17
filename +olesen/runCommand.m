function output = runCommand(args,workingDirectory)
% Run native FSL or another explicit argv vector. An unsuccessful command throws.
assert(iscell(args) || isstring(args),'Pass separate arguments as a cell or string array.');
if nargin < 2, workingDirectory = pwd; end
assert(isfolder(workingDirectory) && ~isempty(args),'Missing working directory or command.');
if isstring(args), args=cellstr(args(:)); end
assert(all(cellfun(@(s)ischar(s) || (isstring(s) && isscalar(s)),args)), ...
    'Each argument must be one text value.');
argv = cellfun(@olesen.shquote,args,'UniformOutput',false);
command = ['cd ' olesen.shquote(workingDirectory) ' && ' strjoin(argv,' ') ' 2>&1'];
[status,output] = system(command);
if status ~= 0
    error('olesen:process','%s returned status %d.\n%s',args{1},status,output);
end
end
