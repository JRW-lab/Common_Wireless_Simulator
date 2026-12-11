function [all_profiles,profile_names] = saved_profiles()
%SAVED_PROFILES  Simulation profiles for the Common Wireless Simulator.
%
%   [all_profiles, profile_names] = saved_profiles()
%
%   PURPOSE. Defines every saved simulation profile. A profile describes
%   one figure (or table): a sweep over one PRIMARY variable (the x-axis),
%   with one curve per CONFIG. sim_head.m works out which points still need
%   frames, runs them through sim_save.m (which picks the sim function from
%   system_name / receiver_name / csi_settings in run_sim_fun.m), stores
%   the results in this computer's result store, and renders them with
%   gen_figure / gen_table / gen_hex_layout. Pick a profile in the GUI
%   (launch_gui).
%
%   OUTPUTS
%     all_profiles   cell array of profile structs (fields below).
%     profile_names  the profile names, in the same order.
%
%   LOCAL PROFILES. If saved_profiles_local.m exists next to this file, its
%   profiles are listed FIRST, then the ones defined here. That file is
%   gitignored: keep work-in-progress profiles there so they never reach
%   the public repository. It has this function's signature
%   ([all_profiles, profile_names] = saved_profiles_local()) and builds
%   its profiles exactly as the sections below do.
%
%   USER PROFILES. Each member of the group keeps their own profiles in
%   profiles/profiles_<user>.m (synced to every lab computer, gitignored).
%   They are listed LAST, after the profiles in this file. Start from
%   profiles/template_profiles.m; profiles/README.md has the rules.
%
%   PROFILE FIELDS
%     primary_var         Parameter swept along the x-axis. Must be a
%                         TOP-LEVEL field. Do not also set it in a config:
%                         config fields are applied AFTER the sweep value
%                         and would override it.
%     primary_vals        The x-axis values.
%     secondary_var (opt.) A second parameter swept at every primary value,
%                         turning the sweep into a grid (drawn as one
%                         surface per config). Same rules as primary_var.
%     secondary_vals      The values of that grid.
%     default_parameters  Base parameter struct shared by every config.
%     configs             Cell array of structs, ONE PER CURVE. Each
%                         struct's fields are added to, or override,
%                         default_parameters. A config can add or override
%                         a field but never REMOVE one.
%     delete_configs      Config INDICES whose stored rows are deleted and
%                         recollected when the GUI's delete option is on.
%                         Normally [].
%     legend_vec          Legend entry per config (LaTeX allowed).
%     line_styles         MATLAB LineSpec per config ("-bo", "--k", ...).
%     line_colors         Hex colour per config ("#0000FF").
%     x_log (opt.)        true forces a log x-axis.
%     flat_configs (opt.) Config indices measured ONCE and drawn as a
%                         horizontal line (needs flat_defaults or
%                         flat_anchor; see build_point_params.m).
%   The metric, figure/table choice, legend location and y-limits are
%   chosen in the GUI, not here. The GUI offers only the statistics that
%   some config of the selected profile records (profile_metrics.m).
%
%   COMMON PARAMETERS
%     system_name        "OFDM", "OTFS", "OTFS-DD", "ODDM" or "TODDM"
%     CP                 cyclic prefix on (true) or off (false)
%     receiver_name      "MMSE", "CMC-MMSE", "SIC-MMSE", "PT-MMSE", "MP",
%                        "DD-BDFE", "BDFE" or "ML", where the system
%                        supports it (run_sim_fun.m and each sim_fun)
%     M_ary              constellation size (4 = QPSK)
%     EbN0               Eb/N0 in dB
%     M, N               delay bins (subcarriers) and Doppler bins (time
%                        slots); OFDM uses M subcarriers and ignores N
%     U                  TODDM frequency levels (dropped for other systems)
%     T                  symbol period in s (subcarrier spacing 1/T)
%     Fc, vel            carrier frequency (Hz) and speed (km/h)
%     shape, alpha, Q    pulse shape ("rrc", "rect", "sinc"), roll-off,
%                        pulse half-length in symbols
%     max_timing_offset  timing offset, in units of Ts
%     csi_settings       (ODDM, receiver "PT-MMSE") channel estimation, not
%                        in the public release; absent means perfect CSI
%     ldpc_settings      LDPC coding (N, rate, interleave, ...) on the
%                        "MMSE" receiver of OFDM, OTFS and ODDM and on
%                        ODDM "PT-MMSE"; absent means uncoded
%
%   HOW RESULTS ARE STORED -- READ BEFORE EDITING A PROFILE THAT HAS DATA
%     Every point (one primary value x one config) is stored under a
%     param_hash of its fully merged parameter struct. Field ORDER does not
%     matter; field NAMES and VALUES do.
%     * CHANGING A PARAMETER DOES NOT UPDATE A ROW, IT ADDRESSES A NEW ONE.
%       The figure just renders empty for that config, as if never run.
%     * IDENTICAL PARAMETERS SHARE A ROW, across profiles too.
%     * NOT hashed: profile_name, the display fields (legend_vec,
%       line_styles, line_colors, x_log) and the code itself. After a code
%       change that alters results, add a version field to the affected
%       configs (e.g. 'impl', 2) so new frames do not average into old ones.
%
%   ADDING A PROFILE
%     1. Copy the section of an existing profile and paste it after the
%        last one (appending keeps every profile at its list position).
%     2. Give it a UNIQUE profile_name.
%     3. Set primary_var / primary_vals, default_parameters and configs.
%     4. Give legend_vec, line_styles and line_colors exactly one entry per
%        config, in config order.
%     5. Run a small frame count first and check the figure, then raise it.

% Machine-local profiles first (gitignored saved_profiles_local.m), then the public ones below.
all_profiles = cell(0);
profile_names = cell(0);
if exist('saved_profiles_local', 'file') == 2
    [all_profiles, profile_names] = saved_profiles_local();
end

%% ===== EXAMPLE PROFILE: Uncoded OFDM vs OTFS vs ODDM (MMSE, perfect CSI) =====
% BER against Eb/N0 for three multicarrier systems over the same doubly
% dispersive channel at 500 km/h: QPSK, uncoded, the linear MMSE detector
% with perfect channel knowledge, no CP, and the same 0.96 MHz bandwidth
% (64 subcarriers at 15 kHz). ODDM and OTFS frames are 64 x 16 delay-Doppler
% grids; an OFDM frame is one 64-subcarrier symbol, so OFDM shows the
% inter-carrier interference that ODDM and OTFS avoid at high Doppler.
% Roughly 0.1 to 1.5 s per frame per config on a 4-core desktop.

% Name and x-axis sweep.
profile_name = "Example: uncoded OFDM vs OTFS vs ODDM (MMSE, perfect CSI)";
p = struct;
p.primary_var = "EbN0";
p.primary_vals = 0:3:18;

% System defaults: CP-free, QPSK, M = 64, N = 16, 15 kHz spacing, 4 GHz, 500 km/h, RRC pulse.
p.default_parameters = struct(...
    'system_name', "ODDM",...
    'CP', false,...
    'receiver_name', "MMSE",...
    'max_timing_offset', 0.0,...
    'M_ary', 4, ...
    'EbN0', 12, ...
    'M', 64, ...
    'N', 16, ...
    'U', 1, ...
    'T', 1 / 15000, ...
    'Fc', 4e9, ...
    'vel', 500, ...
    'shape', "rrc", ...
    'alpha', 0.4, ...
    'Q', 8);

% One config per curve, in legend order.
p.configs = {
    struct('system_name', "ODDM")
    struct('system_name', "OTFS")
    struct('system_name', "OFDM")
    };
p.delete_configs = [];

% ADDING LDPC CODING. Coding is turned on per config by an ldpc_settings
% struct, on all three systems here (the "MMSE" receiver) and on the ODDM
% "PT-MMSE" receiver. The coded copy of a config is the same struct plus
%
%     'ldpc_settings', struct('N', 128, 'rate', 0.5, 'interleave', true)
%
% and its own legend entry, line style and colour. The next profile does
% exactly that for all three configs. ldpc_settings fields
% (resolve_ldpc_settings.m):
%   N           codeword length in bits. Make it divide the frame's data
%               bits exactly, or the run stops with an error: an ODDM or
%               OTFS frame carries M*N*log2(M_ary) = 64*16*2 = 2048 bits
%               here, an OFDM frame (one symbol) only M*log2(M_ary) = 128.
%               128 fits all three, so the systems share one code. Default
%               512 for ODDM and OTFS, one codeword per symbol for OFDM.
%   rate        requested code rate (default 0.5); the code realises
%               round(N*(1-rate)) parity bits, e.g. 0.8 at N = 512 is 410/512
%   interleave  true spreads each codeword across the frame (default false)
%   bp_iters    belief-propagation iterations (default 30)
%   colWeight   parity-check column weight (default 6)
%   method      "random" (default) or "peg" parity-check construction
% Eb/N0 is then per INFORMATION bit, Eb = Es/(log2(M_ary)*R), so a coded
% and an uncoded curve are compared at equal energy per delivered bit. The
% decoder takes exact bit LLRs from the MMSE filter's soft output. The
% GUI's Statistic list gains BER_info, FER_info, CWER, Thr_coded,
% Thr_coded_cw and LDPC_conv as soon as one config is coded; BER stays the
% raw (coded-bit) error rate. To sweep the code itself, use the top-level
% aliases ldpc_rate, ldpc_N, ldpc_bp_iters or ldpc_colweight as primary_var
% (and leave that field out of the config's ldpc_settings).

% Legend entry, line style and colour per config, in config order.
p.legend_vec = {
    "ODDM"
    "OTFS"
    "OFDM"
    };
p.line_styles = {
    "-o"
    "-s"
    "-^"
    };
p.line_colors = {...
    "#D62728"
    "#1F77B4"
    "#2CA02C"
    };

% Register the profile.
all_profiles = [all_profiles p];
profile_names = [profile_names profile_name];

%% ===== EXAMPLE PROFILE: LDPC-coded vs uncoded OFDM, OTFS and ODDM (MMSE, perfect CSI) =====
% The previous example with a coded copy of each config: the same rate-1/2,
% length-128 LDPC code (interleaved) on all three systems, decoded from the
% MMSE filter's soft output. Eb/N0 is per information bit, so the dashed
% coded curves pay the 3 dB rate penalty and win only where the code's gain
% exceeds it. The uncoded curves are the previous profile's points (same
% parameters, so the same stored rows). A coded frame took 0.03 s (OFDM)
% to about 1 s (OTFS) on a 4-core desktop.

% Name and x-axis sweep: the previous example's grid, swept further.
profile_name = "Example: LDPC-coded vs uncoded OFDM, OTFS and ODDM (MMSE, perfect CSI)";
p.primary_vals = 0:3:21;

% The three uncoded configs, then each with the code added.
code = struct('N', 128, 'rate', 0.5, 'interleave', true);
coded = p.configs;
for k = 1:numel(coded), coded{k}.ldpc_settings = code; end
p.configs = [p.configs; coded];

% Uncoded solid, coded dashed, one colour per system.
p.legend_vec = [p.legend_vec; {"ODDM, LDPC 1/2"; "OTFS, LDPC 1/2"; "OFDM, LDPC 1/2"}];
p.line_styles = [p.line_styles; {"--o"; "--s"; "--^"}];
p.line_colors = [p.line_colors; p.line_colors];

% Register the profile.
all_profiles = [all_profiles p];
profile_names = [profile_names profile_name];

%% ===== USER PROFILES (profiles/profiles_<user>.m, one file per user) =====
% Every user's own file in the synced profiles/ folder, listed last so the
% profiles above keep their positions. A broken file or a name already
% used above is skipped with a warning (load_user_profiles).

% Append each user's profiles under names not yet taken.
[up, un] = load_user_profiles([], string(profile_names));
all_profiles = [all_profiles up];
profile_names = [profile_names un];

end
