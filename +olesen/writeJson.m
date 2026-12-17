function writeJson(value,path)
% Write UTF-8 JSON through a temporary file on the destination filesystem.
text=[jsonencode(value,'PrettyPrint',true) newline];
olesen.writeText(text,path);
end
