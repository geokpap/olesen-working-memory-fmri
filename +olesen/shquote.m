function result = shquote(value)
% Quote one literal POSIX shell argument, including any embedded single quotes.
value = char(value);
assert(~any(value==char(0)),'NUL is not valid in a command argument.');
quote = char(39);
result = [quote strrep(value,quote,[quote '"' quote '"' quote]) quote];
end
