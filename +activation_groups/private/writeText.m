function writeText(path,txt)
f=fopen(path,'w'); assert(f>=0,'Cannot write file: %s',path);
cleanup=onCleanup(@() fclose(f)); %#ok<NASGU>
fprintf(f,'%s\n',char(txt));
end
