function lk = account_lock(action, lk)
%ACCOUNT_LOCK  Allow only one user account at a time to simulate on this computer.
%   Created by: Claude (AI assistant) | Validated by user: no (marked 2026-12-29; code-only md5 in claude_work/MARKERS_README.md)
%
%   lk = account_lock()            take the lock for this MATLAB process
%   account_lock("release", lk)    give it back (also done when lk's owner exits)
%
%   PURPOSE. Several people can sign in to one lab computer. Collectors of
%   one account keep their random-seed lanes apart with lane locks, but
%   those live in that account's own folder, so another account's workers
%   cannot see them and could draw the same seeds. Before simulating,
%   sim_head and collect_profile therefore call this: every simulating
%   MATLAB process registers one small file in a folder that every account
%   on the computer shares, and a process refuses to start while a LIVE
%   process of a different account is registered. Any number of processes
%   of the same account may simulate together.
%
%   OUTPUT
%     lk  struct (file, account, pid). Release it with
%         account_lock("release", lk); sim_head holds it in an onCleanup.
%
%   ERRORS
%     account_lock:otherAccount  another account is simulating here (its
%                                name and process id are in the message).
%
%   LIMITS. The shared folder is %ProgramData%\CWS\<COMPUTER>\simulating on
%   Windows (opened to all local users when first made) and
%   /var/tmp/cws-<COMPUTER>/simulating on Linux. A file whose process is
%   gone (crash, sign-out) is removed by the next caller. When two accounts
%   start in the same instant, both may refuse: the lock fails closed.
%   Account names come from USERNAME (Windows) or USER (Linux).

% Release: delete this process's own file only
if nargin >= 1 && action == "release"
    if nargin >= 2 && ~isempty(lk) && isfile(lk.file), delete(lk.file); end
    lk = [];
    return
end

% This process: its account, id and file in the shared folder
me = lower(string(getenv('USERNAME'))); if me == "", me = lower(string(getenv('USER'))); end
pid = feature('getpid');
d = shared_dir();
lk = struct('file', fullfile(d, sprintf('%s__%d.lock', me, pid)), 'account', me, 'pid', pid);

% Refuse while another account has a live process here; clear files of dead ones
check_others(d, me);

% Register, then check again in case another account registered meanwhile
fid = fopen(lk.file, 'w');
assert(fid > 0, 'account_lock:write', 'Cannot write %s.', lk.file);
fprintf(fid, '%s|%d|%s', me, pid, char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')));
fclose(fid);
try
    check_others(d, me);
catch err
    delete(lk.file);
    rethrow(err);
end
end

function check_others(d, me)
% Error on a live process of another account; remove files whose process is gone.
f = dir(fullfile(d, '*__*.lock'));
for k = 1:numel(f)
    p = split(erase(string(f(k).name), ".lock"), "__");
    if numel(p) ~= 2 || p(1) == me, continue; end
    if matlab_alive(str2double(p(2)))
        error('account_lock:otherAccount', ['Account "%s" is simulating on this computer (MATLAB process %s). ' ...
            'Only one account may simulate at a time; wait for it to finish or ask that user to stop.'], p(1), p(2));
    end
    try delete(fullfile(d, f(k).name)); catch, end
end
end

function tf = matlab_alive(pid)
% Whether this process id is a running MATLAB (a reused id of another program does not count); true if unsure.
tf = pid_alive(pid);
if ~tf, return; end
try
    if ispc
        [~, o] = system(sprintf('tasklist /FI "PID eq %d" /NH', pid));
    else
        o = fileread(sprintf('/proc/%d/comm', pid));
    end
    tf = contains(lower(o), 'matlab');
catch
end
end

function d = shared_dir()
% The folder every account on this computer can write, made (and opened to all local users) on first use.
host = char(host_id());
if ispc
    d = fullfile(getenv('ProgramData'), 'CWS', host, 'simulating');
else
    d = fullfile('/var/tmp', ['cws-' host], 'simulating');
end
if isfolder(d), return; end

% First use: make it, then let every local user create and delete files in it
mkdir(d);
if ispc
    system(sprintf('icacls "%s" /grant *S-1-5-32-545:(OI)(CI)M /T >nul 2>&1', fileparts(fileparts(d))));
else
    system(sprintf('chmod -R 1777 "%s" 2>/dev/null', fileparts(d)));
end
end
