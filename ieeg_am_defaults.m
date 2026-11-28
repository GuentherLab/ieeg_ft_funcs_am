function repo_dir = ieeg_am_defaults()
% IEEG_AM_DEFAULTS Add required subdirectories of this repository to the MATLAB path.
%
% Usage from external projects:
%   addpath('/path/to/ieeg_ft_funcs_am');
%   ieeg_am_defaults();

repo_dir = fileparts(mfilename('fullpath'));

rel_dirs = {
    'preprocessing'
    fullfile('preprocessing', 'fieldtrip-master-rd')
    fullfile('preprocessing', 'bml')
    'util'
    };

current_path = strsplit(path, pathsep);

for i = 1:numel(rel_dirs)
    target_dir = fullfile(repo_dir, rel_dirs{i});
    if isfolder(target_dir)
        if ~ismember(target_dir, current_path)
            addpath(target_dir);
        end
    else
        warning('ieeg_am_defaults:MissingDir', 'Expected directory not found: %s', target_dir);
    end
end