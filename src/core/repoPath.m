function p = repoPath(varargin)
% Path below the repository root. repoPath('results', 'x.mat') makes the folder if necessary.

    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    p = fullfile(root, varargin{:});
    folder = p;
    if nargin && contains(varargin{end}, '.'), folder = fileparts(p); end
    if ~isfolder(folder), mkdir(folder); end
end
