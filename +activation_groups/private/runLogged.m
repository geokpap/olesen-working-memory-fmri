function txt=runLogged(args,folder,logName)
txt=olesen.runCommand(args,folder);
writeText(fullfile(folder,logName),txt);
end
