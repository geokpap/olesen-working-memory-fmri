function p = canonicalPath(path)
f = java.io.File(char(path)); p = char(f.getCanonicalPath());
end
