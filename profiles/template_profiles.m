function [all_profiles, profile_names] = template_profiles()
%TEMPLATE_PROFILES  Starting point for your own profile file.
%   Created by: Claude (AI assistant) | Validated by user: no (marked 2026-12-29; code-only md5 in claude_work/MARKERS_README.md)
%
%   [all_profiles, profile_names] = profiles_<user>()
%
%   PURPOSE. Copy this file to profiles_<user>.m in this folder, where
%   <user> is your name as a valid MATLAB name (letters, digits and
%   underscores, starting with a letter, e.g. profiles_jsmith.m), and rename
%   the function on the first line to match. saved_profiles.m then lists
%   your profiles after the shared ones, on every lab computer.
%
%   OUTPUTS
%     all_profiles   cell array of profile structs.
%     profile_names  their names, in the same order. Every name must be
%                    unique across ALL users' files and saved_profiles.m:
%                    a repeated name is skipped with a warning. Starting
%                    each name with your initials avoids clashes.
%
%   LIMITS. Edit only your own file. Profile fields are documented at the
%   top of saved_profiles.m; README.md in this folder has the rules for
%   the shared folder. This template itself is never loaded.

% Start with no profiles
all_profiles = cell(0);
profile_names = cell(0);

%% ===== PROFILE: <short description> =====
% What the figure shows, and roughly how long a frame takes.

% Name and x-axis sweep.
profile_name = "JS: uncoded ODDM vs OTFS (MMSE, perfect CSI)";
p = struct;
p.primary_var = "EbN0";
p.primary_vals = 0:3:18;

% System defaults shared by every config.
p.default_parameters = struct(...
    'system_name', "ODDM", 'CP', false, 'receiver_name', "MMSE", 'max_timing_offset', 0.0, ...
    'M_ary', 4, 'EbN0', 12, 'M', 64, 'N', 16, 'U', 1, 'T', 1 / 15000, ...
    'Fc', 4e9, 'vel', 500, 'shape', "rrc", 'alpha', 0.4, 'Q', 8);

% One config per curve, in legend order.
p.configs = {
    struct('system_name', "ODDM")
    struct('system_name', "OTFS")
    };
p.delete_configs = [];

% Legend entry, line style and colour per config, in config order.
p.legend_vec = {"ODDM"; "OTFS"};
p.line_styles = {"-o"; "-s"};
p.line_colors = {"#D62728"; "#1F77B4"};

% Register the profile.
all_profiles = [all_profiles p];
profile_names = [profile_names profile_name];

end
