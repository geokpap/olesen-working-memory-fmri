function v = asNumber(x)
if isnumeric(x) || islogical(x)
    v = double(x);
else
    v = str2double(string(x));
end
end
