function made = local_store_setup()
%LOCAL_STORE_SETUP  Give a fresh clone, or a new lab computer, a results store that needs no setup.
%   Created by: Claude (AI assistant) | Validated by user: no (marked 2026-12-29; code-only md5 in claude_work/MARKERS_README.md)
%
%   made = local_store_setup()
%
%   PURPOSE. Results are written to the stores that db_sources.json (the
%   registry, project root) and Results/<COMPUTER>/stores.json name for
%   this computer. launch_gui and sim_head call this before anything is
%   read or written. Three cases:
%     1. A fresh clone with no registry: writes both files once,
%        registering this computer with one TEXT store at
%        Results/<COMPUTER>/results_text (plain files, no server, no
%        toolbox).
%     2. A lab computer whose shared registry (synced with the project
%        folder) lists it as a file-store machine but has no stores.json
%        yet: writes that stores.json with the same text store.
%     3. A lab computer the shared registry does not list: writes nothing
%        and prints the entry an administrator must add, with an unused
%        lane_base. Collection stops at the first write until then.
%   It does nothing when the computer is already configured, or when
%   mysql_local.json without a registry shows the older MySQL setup.
%
%   OUTPUT
%     made  true when a file was written by this call.
%
%   LIMITS. The registry is never edited here: on a shared folder two new
%   computers editing it at once would make a Syncthing conflict copy.
%   README.md (Lab setup, Results storage) describes the files.

% The registry and this computer's folder
root = fileparts(fileparts(mfilename('fullpath')));
made = false;
reg_file = fullfile(root, 'db_sources.json');
me = char(host_id());
dir_me = fullfile(root, 'Results', me);
stores_file = fullfile(dir_me, 'stores.json');

% Case 2 or 3: a registry exists (own or shared)
if isfile(reg_file)
    reg = db_registry();
    mine = reg(strcmpi([reg.writer], me));
    if isempty(mine)
        print_missing_entry(me, reg);
    elseif strlength(mine(1).dbname) == 0 && ~isfile(stores_file)
        write_text_stores(dir_me, stores_file, me);
        made = true;
    end
    return
end

% The older MySQL setup, without a registry
if isfile(fullfile(root, 'mysql_local.json'))
    return
end

% Case 1: its store list, then the registry with this computer as the only source
write_text_stores(dir_me, stores_file, me);
reg = struct('sources', {{struct('name', 'local', 'role', 'machine', 'writer', me, 'lane_base', 1000)}});
write_json(reg_file, reg);
made = true;
end

function write_text_stores(dir_me, stores_file, me)
% One text primary inside this computer's own Results folder.
if ~isfolder(dir_me), mkdir(dir_me); end
stores = struct('writer', me, 'stores', {{struct('kind', 'text', 'priority', 1, ...
    'path', ['Results/' me '/results_text'])}});
write_json(stores_file, stores);
fprintf('Results for %s will be stored as text files in %s\n', me, fullfile(dir_me, 'results_text'));
end

function print_missing_entry(me, reg)
% The registry line an administrator adds for this computer, with the next free lane block.
lb = [reg.lane_base];
next_base = 1000 * (floor(max([0 lb(~isnan(lb))]) / 1000) + 1);
fprintf(2, ['This computer (%s) is not in db_sources.json, so it cannot store results yet.\n' ...
    'Add this entry to the "sources" list in db_sources.json (on any lab computer; it syncs),\n' ...
    'then restart launch_gui here:\n' ...
    '  {"name": "%s", "role": "machine", "writer": "%s", "lane_base": %d}\n'], ...
    me, lower(me), me, next_base);
end

function write_json(f, s)
% Pretty-printed JSON, written in one go.
fid = fopen(f, 'w');
assert(fid > 0, 'local_store_setup:write', 'Cannot write %s.', f);
fprintf(fid, '%s\n', jsonencode(s, 'PrettyPrint', true));
fclose(fid);
end
