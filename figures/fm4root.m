function root = fm4root()
%FM4ROOT  Folder that holds the input files (<repository>/data) and path setup.
% Every script builds its file names from this folder, which mirrors the layout of the
% authors' working directory (see data/README.md). The first call also puts the whole
% repository (helpers, processing, data) on the MATLAB path.
persistent r
if isempty(r)
    repo = fileparts(fileparts(mfilename('fullpath')));   % <repository>
    r = fullfile(repo, 'data');
    addpath(genpath(repo));
    if ~isfolder(fullfile(r, '03-output-graphics')), mkdir(fullfile(r, '03-output-graphics')); end
end
root = r;
end
