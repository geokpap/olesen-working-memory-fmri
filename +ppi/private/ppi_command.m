function output=ppi_command(args,cwd,logFile)
% Execute as discrete arguments and retain the native text for provenance.
output=olesen.runCommand(args,cwd);
if nargin>2,olesen.writeText(output,fullfile(cwd,logFile));end
end
