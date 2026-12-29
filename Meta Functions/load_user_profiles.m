function [all_profiles, profile_names, owners] = load_user_profiles(folder, taken)
%LOAD_USER_PROFILES  Profiles from every user's own file in the shared profiles/ folder.
%   Created by: Claude (AI assistant) | Validated by user: no (marked 2026-12-29; code-only md5 in claude_work/MARKERS_README.md)
%
%   [all_profiles, profile_names, owners] = load_user_profiles()
%   [...] = load_user_profiles(folder, taken)
%
%   PURPOSE. Each member of the group keeps their profiles in one file,
%   profiles/profiles_<user>.m, which only they edit. The folder is synced
%   to every lab computer (Syncthing), so everyone can render and collect
%   everyone's profiles, and nobody's edit conflicts with anyone else's.
%   saved_profiles.m calls this and lists the result after the
%   machine-local and public profiles, so their list positions never move.
%
%   INPUTS
%     folder  the profiles folder (default: profiles/ in the project root).
%     taken   profile names already listed (string array, default empty).
%
%   OUTPUTS
%     all_profiles   cell array of profile structs, files in alphabetical order.
%     profile_names  their names, in the same order (string row).
%     owners         (string row) the <user> part of the file each profile came from.
%
%   FILE FORMAT. profiles_<user>.m defines the function
%   [all_profiles, profile_names] = profiles_<user>() and builds its
%   profiles exactly as saved_profiles.m does (see profiles/README.md and
%   profiles/template_profiles.m). <user> must be a valid MATLAB name.
%
%   LIMITS. A file that errors is skipped with a warning
%   (load_user_profiles:fileFailed), so one broken file never stops the
%   GUI or another user's collectors. A profile whose name is already taken
%   is skipped with a warning (load_user_profiles:duplicateName): collectors
%   find profiles by name, so names must be unique across all files.

% Defaults: the project's profiles folder, no names taken yet
if nargin < 1 || isempty(folder)
    folder = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'profiles');
end
if nargin < 2, taken = strings(0, 1); end
all_profiles = cell(0); profile_names = strings(1, 0); owners = strings(1, 0);

% Every user file, in a fixed order; nothing to do without the folder
if ~isfolder(folder), return; end
files = dir(fullfile(folder, 'profiles_*.m'));
[~, ix] = sort(lower({files.name})); files = files(ix);
if ~isempty(files) && ~contains(path, folder), addpath(folder); end

% Load each file on its own, re-reading it so a synced edit is picked up
taken = string(taken(:));
for k = 1:numel(files)
    fname = erase(files(k).name, '.m');
    owner = extractAfter(fname, 'profiles_');
    try
        clear(fname);
        [P, N] = feval(fname);
    catch err
        warning('load_user_profiles:fileFailed', 'Skipped %s: %s', files(k).name, err.message);
        continue
    end

    % Keep each profile whose name is still free
    N = string(N);
    for j = 1:numel(P)
        if any(taken == N(j))
            warning('load_user_profiles:duplicateName', ...
                'Skipped profile "%s" in %s: the name is already used.', N(j), files(k).name);
            continue
        end
        all_profiles{end+1} = P{j}; profile_names(end+1) = N(j); owners(end+1) = string(owner); %#ok<AGROW>
        taken(end+1) = N(j); %#ok<AGROW>
    end
end
end
