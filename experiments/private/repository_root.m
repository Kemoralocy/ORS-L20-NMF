function root = repository_root()
%REPOSITORY_ROOT Return the absolute repository root.

    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
end
