function out = swarm_control(action, varargin)
% SWARM_CONTROL  Start, inspect or stop a worker swarm on this computer (the GUI's Worker swarm option).
%   Created by: Claude (AI assistant) | Validated by user: no (marked 2026-12-29; code-only md5 in claude_work/MARKERS_README.md)
%
%   info = swarm_control("plan",   profile_name, n_workers)
%   out  = swarm_control("start",  profile_name, n_workers, opts)
%   rows = swarm_control("status", profile_name)
%   out  = swarm_control("stop",   profile_name)
%
%   PURPOSE. A swarm is N independent detached workers (collectors/
%   swarm_worker.m) on one profile, each launched through collectors/
%   launch_detached.ps1 so it outlives the GUI, MATLAB and any Claude
%   session. Every worker covers the whole profile and picks the neediest
%   point each round; there are no fixed slices (user decision 2026-10-26).
%   Another computer's GUI can start its own swarm on the same profile:
%   both read the merged frame counts, so neither repeats the other's work.
%
%   INPUTS
%     profile_name  exact profile name (the GUI's selection).
%     n_workers     requested workers; "plan" and "start" lower it to what
%                   free memory allows (MEM_PER_WORKER_GB each; notes S4).
%     opts          struct: target (frames per point), and optionally
%                   split = struct(metric, threshold, low, high), batch,
%                   configs (config indices to cover; default all).
%
%   OUTPUTS
%     plan:   struct(n_allowed, free_gb, running) — running lists this
%             computer's live swarm workers and other collectors.
%     start:  struct(names, log_dir, n) — the launched worker names.
%     status: table(name, state, mem, last_line), this profile's workers.
%     stop:   cellstr of the launcher's replies.
%
%   LIMITS. Windows only (launch_detached.ps1). One swarm per profile per
%   computer; at most 4 swarms (lanes 51-58, 61-68, 71-78, 81-88; rc_*
%   collectors keep lanes below 50). Notes: notes/swarm_NOTES.md.

%% ===== 1. SETTINGS =====
% Folders, the launcher, and the per-worker memory budget.

% CWS root, the launcher and the swarm's wrapper folder.
cws = fileparts(mfilename('fullpath'));
ps1 = fullfile(cws, 'collectors', 'launch_detached.ps1');
wdir = fullfile(cws, 'collectors', 'swarm');
if ~isfolder(wdir), mkdir(wdir); end

% Memory one worker needs at peak (observed 1.0-2.8 GB; notes S4), and the worker cap.
MEM_PER_WORKER_GB = 2.5;
MAX_WORKERS = 8;

% The profile's swarm tag: short and stable, from its name.
pname = string(varargin{1});
tag = "sw" + tag_of(pname);

%% ===== 2. ACTIONS =====
% plan / start / status / stop.

switch lower(string(action))
    case "plan"
        out = plan(varargin{2});
    case "start"
        out = start(varargin{2}, varargin{3});
    case "status"
        out = status_rows();
    case "stop"
        rows = status_rows();
        out = {};
        for w = find(rows.state == "RUNNING").'
            out{end+1} = launcher("-Stop -Name " + rows.name(w)); %#ok<AGROW>
        end
    otherwise
        error('swarm_control:action', 'Unknown action "%s".', action);
end

%% ===== 3. NESTED FUNCTIONS =====

    function info = plan(n)
        % How many workers fit in free memory, and what is already running here.
        [running, other] = live_names();
        free_gb = free_memory_gb();
        info = struct('n_allowed', max(0, min([n, MAX_WORKERS, floor(free_gb / MEM_PER_WORKER_GB)])), ...
            'free_gb', free_gb, 'running', {running(startsWith(running, tag + "_"))}, 'other', {other});
    end

    function res = start(n, opts)
        % Write one wrapper per worker and launch each detached.
        info = plan(n);
        if ~isempty(info.running)
            error('swarm_control:running', 'A swarm on "%s" is already running on this computer (%d workers). Stop it first.', pname, numel(info.running));
        end
        if info.n_allowed < 1
            error('swarm_control:memory', 'Only %.1f GB of memory is free; a worker needs about %.1f GB.', info.free_gb, MEM_PER_WORKER_GB);
        end
        n = info.n_allowed;

        % Lanes: the first swarm block no live swarm uses (notes S3)
        block = free_lane_block();
        stamp = string(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
        base = mod(floor(posixtime(datetime('now'))), 20000) * 100000;

        % Stages: the named tiers below the target (low 1000, medium 2000, high 5000, extra high 10000)
        tiers = [1000 2000 5000 10000];
        top = opts.target;
        if isfield(opts, 'split') && ~isempty(opts.split), top = max(opts.split.low, opts.split.high); end
        stages = tiers(tiers < top);

        % One wrapper per worker, then launch it
        res = struct('names', {{}}, 'n', n, 'log_dir', fullfile(cws, 'Logs', 'worker_stdout'));
        for k = 1:n
            lane = block + k;
            name = sprintf('%s_%d', tag, k);
            f = wrapper_file(name);
            write_wrapper(f, k, n, lane, base + lane, stages, opts, stamp);
            launcher(sprintf('-Script "%s" -Name %s', f, name));
            res.names{end+1} = name;
        end
    end

    function rows = status_rows()
        % This profile's swarm workers on this computer, with memory and the latest progress line.
        txt = splitlines(string(launcher("-Status")));
        rows = table(strings(0, 1), strings(0, 1), strings(0, 1), strings(0, 1), 'VariableNames', {'name', 'state', 'mem', 'last_line'});
        for i = 1:numel(txt)
            t = regexp(txt(i), '^(RUNNING|exited)\s+(\S+)\s+pid\s+\d+\s+started\s+(\S+)\s*(.*)$', 'tokens', 'once');
            if isempty(t) || ~startsWith(t(2), tag + "_"), continue; end
            lg = "";
            if i < numel(txt), lg = strtrim(erase(txt(i + 1), "log:")); end
            rows(end+1, :) = {t(2), t(1), t(4), last_progress(lg)}; %#ok<AGROW>
        end

        % Only the newest record per worker name
        [~, keep] = unique(rows.name, 'last');
        rows = rows(sort(keep), :);
    end

    function write_wrapper(f, k, n, lane, seed_base, stages, opts, stamp)
        % The worker's caller variables, then run swarm_worker.m.
        L = {sprintf('%% Swarm worker %d of %d on "%s" (written by swarm_control.m %s; notes/swarm_NOTES.md).', k, n, pname, stamp), ...
            sprintf('PROFILE_NAME = "%s";', strrep(pname, '"', '""')), ...
            sprintf('SLOT = %d; N_WORKERS = %d; LANE = %d; SEED_BASE = %d;', k, n, lane, seed_base), ...
            sprintf('TARGET = %d; STAGES = %s;', opts.target, mat2str(stages))};
        if isfield(opts, 'split') && ~isempty(opts.split)
            s = opts.split;
            L{end+1} = sprintf('SPLIT = struct(''metric'', "%s", ''threshold'', %.17g, ''low'', %d, ''high'', %d);', s.metric, s.threshold, s.low, s.high);
        end
        if isfield(opts, 'batch'), L{end+1} = sprintf('BATCH = %d;', opts.batch); end
        if isfield(opts, 'configs') && ~isempty(opts.configs), L{end+1} = sprintf('SEL_C = %s;', mat2str(opts.configs)); end
        L{end+1} = 'run(fullfile(fileparts(fileparts(fileparts(mfilename(''fullpath'')))), ''collectors'', ''swarm_worker.m''));';
        fid = fopen(f, 'w'); fprintf(fid, '%s\n', L{:}); fclose(fid);
    end

    function b = free_lane_block()
        % The first of lanes 51-58, 61-68, 71-78, 81-88 whose swarm tag is not live here.
        running = live_names();
        used = [];
        for r = running(startsWith(running, "sw")).'
            used(end+1) = lane_of(r); %#ok<AGROW>
        end
        for b = [50 60 70 80]
            if ~any(used > b & used <= b + 9), return; end
        end
        error('swarm_control:lanes', 'Four swarms are already running on this computer.');
    end

    function ln = lane_of(name)
        % A live worker's lane, read back from its wrapper.
        ln = NaN;
        f = wrapper_file(name);
        if ~isfile(f), return; end
        t = regexp(fileread(f), 'LANE = (\d+);', 'tokens', 'once');
        if ~isempty(t), ln = str2double(t{1}); end
    end

    function f = wrapper_file(name)
        % The worker's wrapper; a script name must be a valid identifier, so the host's hyphens become underscores.
        f = fullfile(wdir, sprintf('%s__%s.m', name, regexprep(char(host_id()), '[^A-Za-z0-9_]', '_')));
    end

    function [running, other] = live_names()
        % Names of every RUNNING launch on this computer: swarm workers, and other collectors.
        txt = splitlines(string(launcher("-Status")));
        t = regexp(txt, '^RUNNING\s+(\S+)', 'tokens', 'once');
        names = string(cellfun(@(x) string(x), t(~cellfun(@isempty, t)), 'UniformOutput', false));
        names = unique(names(:));
        running = names(startsWith(names, "sw"));
        other = names(~startsWith(names, "sw"));
    end

    function r = launcher(args)
        % Run launch_detached.ps1 and return what it printed; a failure is an error.
        [st, r] = system(sprintf('powershell -NoProfile -ExecutionPolicy Bypass -File "%s" %s', ps1, args));
        if st ~= 0
            error('swarm_control:launcher', 'launch_detached.ps1 %s failed: %s', args, strtrim(r));
        end
    end
end

function t = tag_of(name)
% A 6-character tag from a profile name (stable across sessions and computers).
h = 5381;
for c = double(char(name)), h = mod(h * 33 + c, 2^32); end
t = lower(dec2hex(mod(h, 16^6), 6));
end

function g = free_memory_gb()
% Free physical memory in GB (Windows).
[~, sys] = memory;
g = sys.PhysicalMemory.Available / 2^30;
end

function s = last_progress(log)
% The newest SWARM_WORKER or batch line of a worker's log, or "".
s = "";
if strlength(log) == 0 || ~isfile(log), return; end
L = splitlines(string(fileread(log)));
L = L(startsWith(L, "SWARM_WORKER") | startsWith(L, "["));
if ~isempty(L), s = strtrim(L(end)); end
end
