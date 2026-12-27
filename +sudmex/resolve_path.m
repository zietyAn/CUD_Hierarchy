function p = resolve_path(base, value)
%RESOLVE_PATH Resolve a manifest or configuration path.
p = string(value);
if ismissing(p) || strlength(p) == 0
    p = "";
elseif isempty(regexp(char(p), '^(?:[A-Za-z]:)?[\\/]', 'once'))
    p = string(fullfile(base, p));
end
end
