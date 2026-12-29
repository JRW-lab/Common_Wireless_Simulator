function lab_git(action, message, confirm)
%LAB_GIT  Update the lab's shared copy of the project from GitHub, or publish it to GitHub, from any lab computer.
%   Created by: Claude (AI assistant) | Validated by user: no (marked 2026-12-29; code-only md5 in claude_work/MARKERS_README.md)
%
%   lab_git("status")             what this shared folder has changed, and what GitHub has that it lacks
%   lab_git("pull")               bring GitHub's latest code into the shared folder (all computers)
%   lab_git("push", "message")    commit the shared folder's changes and push them to GitHub
%   lab_git("push", "message", "yes")   the same without the confirmation prompt
%
%   PURPOSE. In the lab every computer works in one folder kept in step by
%   Syncthing, but each computer has its OWN .git (syncing .git between
%   computers corrupts it; .stglobalignore excludes it). The synced file
%   LAB_GIT.json records the GitHub commit the shared files are at, for
%   the project and its submodule. Before anything else this function moves
%   this computer's git to that commit WITHOUT touching any file (git reset
%   --mixed), so git sees exactly the shared folder's real changes. A pull
%   or push then updates the shared files and LAB_GIT.json, and Syncthing
%   carries both to every computer. Whichever computer runs it next starts
%   from the same commit.
%
%   INPUTS
%     action   "status", "pull" or "push".
%     message  commit message (push only).
%     confirm  "yes" skips the prompt that lists what a push will commit.
%
%   LIMITS
%   - One computer at a time: LAB_GIT.lock (synced) refuses a second
%     computer for 30 minutes. It only becomes visible to the other
%     computers once Syncthing has synced it, so two computers that start
%     within a few seconds of each other are not stopped. Let a pull or push
%     finish before another starts.
%   - pull refuses while the shared folder has uncommitted changes to
%     tracked files: push them first (or discard them).
%   - push commits every change that .gitignore does not exclude, in the
%     submodule first and then the project. If GitHub has newer commits it
%     rebases onto them; on a conflict it stops and changes nothing on GitHub.
%   - Needs git on the PATH, and GitHub sign-in (Git Credential Manager)
%     for push. Only this project and its submodule; other repositories in
%     a synced folder are not handled.

% The project, the lab's recorded state and this computer
root = fileparts(mfilename('fullpath'));
state_file = fullfile(root, 'LAB_GIT.json');
lock_file = fullfile(root, 'LAB_GIT.lock');
action = string(action);
assert(ismember(action, ["status" "pull" "push"]), 'lab_git:action', 'action must be "status", "pull" or "push".');
if action == "push"
    assert(nargin >= 2 && strlength(string(message)) > 0, 'lab_git:message', 'push needs a commit message.');
end
git(root, '--version');

% One computer at a time, for the whole run
take_lock(lock_file);
release = onCleanup(@() delete_if_mine(lock_file)); %#ok<NASGU>

% Align this computer's git with the shared files
subs = submodules(root);
align(root, subs, state_file);

% Report, pull or push
switch action
    case "status"
        show_status(root, subs);
    case "pull"
        do_pull(root, subs);
        record(root, subs, state_file);
    case "push"
        do_push(root, subs, string(message), nargin >= 3 && string(confirm) == "yes");
        record(root, subs, state_file);
end
end

function align(root, subs, state_file)
% Point this computer's git (project and submodules) at the recorded commits, leaving every file as it is.

% The same line-ending and file-mode rules on every computer, so the shared files read identically
for d = repo_dirs(root, subs)
    git(d, 'config core.autocrlf true');
    git(d, 'config core.fileMode false');
    git(d, 'fetch --quiet origin');
end

% First use: record whatever this computer has
if ~isfile(state_file)
    record(root, subs, state_file);
    return
end

% Move each repository to its recorded commit without touching the files
st = jsondecode(fileread(state_file));
move_to(root, st.commit);
for k = 1:numel(subs)
    f = matlab.lang.makeValidName(subs(k));
    if isfield(st.submodules, f), move_to(fullfile(root, subs(k)), st.submodules.(f)); end
end
end

function move_to(d, sha)
% git reset --mixed to a commit, which must be on GitHub (it was recorded after a push or pull).
if string(git(d, 'rev-parse HEAD')) == sha, return; end
[ok, ~] = git(d, sprintf('cat-file -e "%s^{commit}"', sha), true);   % quoted: ^ is cmd's escape character
if ~ok
    error('lab_git:unknownCommit', ['%s: the shared folder is recorded at commit %s, which is not on GitHub. ' ...
        'The computer that recorded it must push it first.'], d, extractBefore(sha, 9));
end
git(d, sprintf('reset --quiet --mixed %s', sha));
end

function show_status(root, subs)
% Changes in the shared folder, and how far GitHub is ahead or behind.
for d = repo_dirs(root, subs, true)
    fprintf('== %s\n', d);
    ch = git(d, 'status --short');
    if strlength(strtrim(ch)) == 0, fprintf('   no changes\n'); else, fprintf('%s\n', ch); end
    ab = sscanf(git(d, sprintf('rev-list --left-right --count HEAD...origin/%s', branch(d))), '%d');
    fprintf('   %d local commit(s) not on GitHub, %d GitHub commit(s) not here\n', ab(1), ab(2));
end
end

function do_pull(root, subs)
% Fast-forward the project to GitHub and check out its submodule commits; refuse over uncommitted tracked changes.
for d = repo_dirs(root, subs)
    ch = git(d, 'status --porcelain --untracked-files=no --ignore-submodules=all');
    if strlength(strtrim(ch)) > 0
        error('lab_git:dirty', ['The shared folder has uncommitted changes in %s:\n%s\n' ...
            'Publish them first with lab_git("push", "message"), or discard them, then pull again.'], d, ch);
    end
end
git(root, sprintf('merge --quiet --ff-only origin/%s', branch(root)));
git(root, 'submodule update --init --recursive');
fprintf('Pulled: the shared folder is now at %s. Syncthing will carry it to every computer.\n', ...
    extractBefore(string(git(root, 'rev-parse HEAD')), 9));
end

function do_push(root, subs, msg, yes)
% Commit and push the submodule(s) first, then the project with the new submodule pointer.

% Show what will be committed, and ask
for d = repo_dirs(root, subs, true)
    fprintf('== %s\n%s\n', d, git(d, 'status --short'));
end
if ~yes && ~strcmpi(strtrim(input('Commit and push all of the above to GitHub? (y/n) ', 's')), 'y')
    fprintf('Nothing pushed.\n');
    return
end

% Each repository: commit, rebase onto GitHub, push
for d = repo_dirs(root, subs, true)
    git(d, 'add -A');
    if strlength(strtrim(git(d, 'status --porcelain'))) == 0, continue; end
    git(d, sprintf('commit --quiet -m "%s"', replace(msg, '"', '\"')));
    b = branch(d);
    [ok, out] = git(d, sprintf('rebase --quiet origin/%s', b), true);
    if ~ok
        git(d, 'rebase --abort', true);
        error('lab_git:conflict', ['%s: your commit conflicts with newer commits on GitHub:\n%s\n' ...
            'Nothing was pushed from this repository. Resolve it with git on this computer.'], d, out);
    end
    git(d, sprintf('push --quiet origin HEAD:%s', b));
    fprintf('Pushed %s to %s.\n', extractBefore(string(git(d, 'rev-parse HEAD')), 9), d);
end
end

function record(root, subs, state_file)
% Write LAB_GIT.json: the commits the shared files are at, for every computer to align to.
st = struct('commit', string(git(root, 'rev-parse HEAD')), 'submodules', struct(), ...
    'by', string(host_id()), 'account', string(getenv('USERNAME')), 'time', string(datetime('now')));
for k = 1:numel(subs)
    st.submodules.(matlab.lang.makeValidName(subs(k))) = string(git(fullfile(root, subs(k)), 'rev-parse HEAD'));
end
write_atomic(state_file, jsonencode(st, 'PrettyPrint', true));
end

function take_lock(lock_file)
% Refuse while another computer's lab_git started under 30 minutes ago; otherwise claim the lock.
if isfile(lock_file)
    try
        L = jsondecode(fileread(lock_file));
        age = minutes(datetime('now') - datetime(L.time));
        if ~(string(L.by) == string(host_id()) && L.pid == feature('getpid')) && age < 30
            error('lab_git:busy', 'lab_git is running on %s (account %s, started %s). Try again when it finishes.', ...
                L.by, L.account, L.time);
        end
    catch err
        if err.identifier == "lab_git:busy", rethrow(err); end
    end
end
L = struct('by', string(host_id()), 'account', string(getenv('USERNAME')), 'pid', feature('getpid'), ...
    'time', string(datetime('now')));
write_atomic(lock_file, jsonencode(L));
end

function delete_if_mine(lock_file)
% Remove the lock at the end, unless another computer has taken it since.
try
    L = jsondecode(fileread(lock_file));
    if string(L.by) == string(host_id()) && L.pid == feature('getpid'), delete(lock_file); end
catch
end
end

function D = repo_dirs(root, subs, subs_first)
% The project folder and its submodule folders, as a string row (submodules first when asked).
D = strings(1, 0);
for k = 1:numel(subs), D(end+1) = string(fullfile(root, subs(k))); end %#ok<AGROW>
if nargin >= 3 && subs_first, D = [D string(root)]; else, D = [string(root) D]; end
end

function s = submodules(root)
% Submodule paths from .gitmodules.
s = strings(1, 0);
if ~isfile(fullfile(root, '.gitmodules')), return; end
[ok, out] = git(root, 'config -f .gitmodules --get-regexp "submodule\..*\.path"', true);
if ok
    L = splitlines(strtrim(string(out)));
    s = extractAfter(L(L ~= ""), " ").';
end
end

function b = branch(d)
% The GitHub default branch of a repository (main, master, ...).
[~, o] = git(d, 'symbolic-ref --short refs/remotes/origin/HEAD', true);
b = extractAfter(string(o), "origin/");
if strlength(b) == 0 || ismissing(b)
    git(d, 'remote set-head origin --auto');
    b = extractAfter(strtrim(string(git(d, 'symbolic-ref --short refs/remotes/origin/HEAD'))), "origin/");
end
end

function write_atomic(f, txt)
% Write to a temporary name, then move it over the target, so Syncthing never sends half a file.
tmp = [f '.tmp'];
fid = fopen(tmp, 'w');
assert(fid > 0, 'lab_git:write', 'Cannot write %s.', tmp);
fprintf(fid, '%s\n', txt);
fclose(fid);
movefile(tmp, f, 'f');
end

function varargout = git(d, args, soft)
% Run git in folder d. Returns the output; with soft = true returns [ok, output] instead of erroring.
[status, out] = system(sprintf('git -C "%s" %s', d, args));
out = strtrim(out);
if nargin >= 3 && soft
    varargout = {status == 0, out};
    return
end
if status ~= 0
    error('lab_git:git', 'git %s failed in %s:\n%s', args, d, out);
end
varargout = {out};
end
