# Common Wireless Simulator

A MATLAB Monte Carlo simulator for comparing multicarrier waveforms (OFDM,
OTFS, ODDM and TODDM) over doubly dispersive channels. You describe an
experiment once as a **profile**, a sweep with one curve per configuration.
The simulator then runs every point, keeps the results, and renders the
figure or table. Results accumulate, so you can stop a run at any time and
continue it later, or on another computer.

A fresh clone works without any setup. Results are stored as plain files
next to the code, and two example profiles are included: uncoded OFDM, OTFS
and ODDM, and the same three with LDPC-coded variants.

## Contents

- [Requirements](#requirements)
- [Quick start](#quick-start)
- [Using the GUI](#using-the-gui)
- [Running without the GUI](#running-without-the-gui)
- [Defining profiles](#defining-profiles)
- [Adding your own simulation script](#adding-your-own-simulation-script)
- [Results storage](#results-storage)
- [Lab setup: several computers, one shared folder](#lab-setup-several-computers-one-shared-folder)
- [What is included](#what-is-included)
- [Project structure](#project-structure)
- [Tests](#tests)
- [Contact](#contact)

## Requirements

- MATLAB R2024b or later.
- Signal Processing Toolbox.
- Symbolic Math Toolbox for OFDM points and Deep Learning Toolbox for TODDM
  points, as reported by MATLAB's dependency analysis
  (`matlab.codetools.requiredFilesAndProducts`).
- Optional:
  - Parallel Computing Toolbox, to simulate points in parallel.
  - Database Toolbox, only if you store results in MySQL or SQLite instead
    of the default text files.

## Quick start

1. Clone the repository **with its submodule**. The GUI and storage code
   live in `Common-Wireless-Infrastructure`.

   ```bash
   git clone --recurse-submodules https://github.com/JRW-lab/Common_Wireless_Simulator.git
   ```

   If you cloned without `--recurse-submodules`, run
   `git submodule update --init --recursive` inside the clone.

2. In MATLAB, change to the cloned folder and run:

   ```matlab
   launch_gui
   ```

   `launch_gui` adds the project folders to the path. On the first run it
   also creates a local results store for your computer (see
   [Results storage](#results-storage)). No database or password is
   needed.

3. Select **Example: uncoded OFDM vs OTFS vs ODDM (MMSE, perfect CSI)**,
   set **Number of Trials** to a small value (e.g. 20 frames per point) and
   press **Simulate**. The figure is drawn when collection finishes.

   The first ODDM and OTFS points build a channel lookup table, which
   takes a few minutes once per grid and pulse setting. The tables are
   cached in `Pre-rendered Lookup Tables/`. After that, a frame of the
   example takes roughly 0.5–3 s per configuration.

4. Press **Simulate** again with a larger frame count to refine the curves.
   Only the missing frames are run. **Generate Figure** redraws from stored
   results without simulating.

Figures and tables are saved under `Figures/`.

## Using the GUI

| Area | What it does |
|---|---|
| Profile list | Every profile from `saved_profiles.m`, with a search box. **Details** shows the selected profile's full definition, and **Frames** shows how many frames each point has. |
| Frames | **Number of Trials** is the frame target per point. **Set frames by error rate** gives low-error points more frames than high-error ones. |
| Simulate | Runs every point up to its target, then renders. **Parallelization** spreads points over a parallel pool (needs the Parallel Computing Toolbox). |
| Exploration run | Simulates and renders without saving anything, for quick checks. |
| Output | **Statistic** is the metric to plot. **Visualization** is a figure or a table. Legend location and y-limits can be set too. |
| Storage | The stores this computer writes to. A mirror (e.g. an Excel copy of the results) can be added here. |

The **Statistic** list only offers metrics that some configuration of the
selected profile records. For example, coded metrics (`BER_info`, `CWER`,
...) appear only when a configuration enables LDPC coding. `Meta Functions/config_metrics.m`
holds those rules.

| Statistic | Meaning |
|---|---|
| `BER`, `SER`, `FER` | Bit, symbol and frame error rates (uncoded) |
| `Thr` | Uncoded throughput, bits/s/Hz |
| `RX_iters` | Mean detector iterations |
| `BER_info`, `FER_info`, `CWER` | Error rates after LDPC decoding |
| `Thr_coded`, `Thr_coded_cw` | Coded throughput (whole frame / per codeword) |
| `LDPC_conv` | Fraction of codewords the decoder converged on |
| `recon_mse`, `recon_mse_r1` | Normalised channel-estimation error (final / first round); channel estimation is not in this release |
| `Runtime: ...` | Back-to-back stage timings measured by `cost_head.m`, for channel-estimation configurations only |

## Running without the GUI

`sim_head` takes the same settings the GUI builds:

```matlab
addpath('Meta Functions', 'Common-Wireless-Infrastructure/Meta Functions');
s = struct( ...
    'table_name', 'sim_lookup', ...
    'profile_sel', 1, ...            % index into saved_profiles()
    'num_frames', 100, ...           % frame target per point; 0 = render only
    'frames_per_iter', 10, ...       % frames per save
    'use_parallel', false, ...
    'delete_sel', false, ...
    'iteratively_render', false, ...
    'figure_statistic', 'BER', ...
    'vis_type', 'figure', ...        % or 'table'
    'legend_loc', 'southwest', ...
    'ylim_vec', [0 0]);              % [0 0] = automatic
sim_head(s);
```

To simulate a single point and get its metrics back without storing
anything, call the dispatcher directly:

```matlab
p = struct('system_name',"OTFS",'CP',false,'receiver_name',"MMSE",'max_timing_offset',0, ...
           'M_ary',4,'EbN0',12,'M',64,'N',16,'T',1/15000,'Fc',4e9,'vel',500, ...
           'shape',"rrc",'alpha',0.4,'Q',8);
metrics = run_sim_fun(10, p)    % 10 frames
```

## Defining profiles

Profiles live in `saved_profiles.m`. Its header documents every field. In
short:

```matlab
profile_name = "My comparison";
p = struct;
p.primary_var  = "EbN0";              % x-axis parameter
p.primary_vals = 0:3:18;              % x-axis values
p.default_parameters = struct( ...    % shared by every curve
    'system_name',"ODDM", 'CP',false, 'receiver_name',"MMSE", 'max_timing_offset',0, ...
    'M_ary',4, 'EbN0',12, 'M',64, 'N',16, 'U',1, 'T',1/15000, 'Fc',4e9, 'vel',500, ...
    'shape',"rrc", 'alpha',0.4, 'Q',8);
p.configs = {                         % one struct per curve; fields override the defaults
    struct('vel', 120)
    struct('vel', 500)
    };
p.delete_configs = [];
p.legend_vec  = {"120 km/h"; "500 km/h"};
p.line_styles = {"-o"; "-s"};
p.line_colors = {"#1F77B4"; "#D62728"};
all_profiles = [all_profiles p];
profile_names = [profile_names profile_name];
```

Points are stored under a hash of their full parameter set. Two rules follow:

- **Changing a parameter value does not overwrite old results.** It
  creates a new point, so a curve whose parameters you edit starts from
  zero frames. Display fields (legend, line styles) are not part of the
  hash, so you can change them freely.
- **Identical parameters share results, across profiles too.** A curve
  that appears in two profiles is simulated once.

Profiles you do not want to publish can go in `saved_profiles_local.m`,
which is gitignored. It has the same signature
(`[all_profiles, profile_names] = saved_profiles_local()`), and its
profiles are listed first.

In a shared lab folder, each user keeps their profiles in their own file,
`profiles/profiles_<user>.m` (start from `profiles/template_profiles.m`).
These files are gitignored too, and they are listed last. See
`profiles/README.md` and
[Lab setup](#lab-setup-several-computers-one-shared-folder).

## Adding your own simulation script

A simulation script is a function that simulates a number of frames for one
point and returns batch averages plus per-frame counts:

```matlab
function [metrics, frame_data] = sim_fun_MySystem(new_frames, parameters)
% parameters is the merged point struct: default_parameters + one config + the swept value.
% ... simulate new_frames frames, counting bit/symbol/frame errors ...

% Batch averages: every field becomes a statistic, merged frame-weighted with stored results
metrics.BER = sum(bit_errors) / (new_frames * bits_per_frame);
metrics.SER = sum(sym_errors) / (new_frames * syms_per_frame);
metrics.FER = sum(frm_errors) / new_frames;
metrics.Thr = log2(M_ary) * syms_per_frame * (1 - metrics.FER) / (frame_duration * bandwidth);
metrics.RX_iters = 1;

% Per-frame data: error counters for exact running totals (new_frames x 1 vectors)
frame_data.bit_errors = bit_errors;
frame_data.sym_errors = sym_errors;
frame_data.frm_errors = frm_errors;
frame_data.bits_per_frame = bits_per_frame;
frame_data.syms_per_frame = syms_per_frame;
end
```

Then:

1. **Put the file** in a folder under `Comm Functions/`. Existing folders
   are already on the path. For a new folder, add it to the `addpath` list
   in `sim_head.m` (and in `cost_head.m` if you want runtime measurements).
2. **Register it** in `Meta Functions/run_sim_fun.m`, the single place
   that maps parameters to a simulation function. Select it by a new
   `system_name`, or by a `receiver_name` within an existing system:

   ```matlab
   case "MySystem"
       [metrics, frame_data] = sim_fun_MySystem(new_frames, parameters);
   ```

3. **Declare its metrics** in `Meta Functions/config_metrics.m` if it
   records more than `BER`, `SER`, `FER`, `Thr` and `RX_iters`. This lets
   the GUI offer them. A new metric name must also be added to
   `AllStatistics` in `Common-Wireless-Infrastructure/WirelessSimulator.m`.
   Add a case to `tests/TestConfigMetrics.m` so the prediction is checked
   against a real run.
4. **Add a profile** that uses it (`'system_name', "MySystem"` in
   `default_parameters` or a config) and run it from the GUI.

Optional `frame_data` fields: `t_RXfull` and `recon_mse` (per-frame values,
summarised as running statistics), `n_sim_frames` (when the function
simulated a different number of frames than requested), and
`n_data_frames`. See `Common-Wireless-Infrastructure/Meta Functions/build_metrics_aux.m`.

## Results storage

Each computer writes to its own **result store**, and figures read every
store the computer knows about.

- **Default (no setup):** on the first run, `local_store_setup.m` registers
  your computer (`db_sources.json`) and gives it a text store in
  `Results/<COMPUTER>/results_text/` (`stores.json` lists it). These are
  plain files that need no server or toolbox. All of them are gitignored.
- **Excel copy:** in the GUI's Storage panel, add an Excel mirror and press
  Apply. It is rewritten from the primary store at the end of each run, or
  on **Refresh Excel**.
- **SQLite** (Database Toolbox): before collecting anything, edit
  `Results/<COMPUTER>/stores.json` so the primary is
  `{"kind": "sqlite", "priority": 1, "path": "Results/<COMPUTER>/results.sqlite"}`.
- **MySQL** (Database Toolbox): before the first `launch_gui`, run these
  lines from the project root:

  ```matlab
  addpath('Common-Wireless-Infrastructure/Meta Functions');
  get_mysql_credentials
  ```

  The function finds a local server or asks for a host, and caches your
  login in the gitignored `mysql_local.json`. With that file present,
  results go to `comm_database.sim_lookup` on that server, and the schema
  and table are created automatically. If you already ran with the text
  store, delete `db_sources.json` and `Results/<COMPUTER>/stores.json`
  first. Text results are not moved into MySQL.
- **Several computers:** list each computer as a `machine` entry in
  `db_sources.json`. Each one writes to its own store, and figures merge
  all reachable stores by parameter hash. A store can be MySQL (with
  `host`, `dbname`, `table`) or a file store in a synced folder. Each entry
  needs a distinct `lane_base`. For a lab of computers sharing one folder,
  follow [Lab setup](#lab-setup-several-computers-one-shared-folder).

## Lab setup: several computers, one shared folder

In a lab, every computer works in one shared copy of this folder, kept in
step by [Syncthing](https://syncthing.net) (or a similar folder-sync tool).
Any lab computer can bring in GitHub's latest code, or publish the shared
folder's changes to GitHub, with `lab_git`, and every computer receives the
result. Each computer stores its results in its own folder,
`Results/<COMPUTER>/`. Every computer sees every folder, so figures combine
the results of the whole lab. Each user keeps their profiles in their own
file, `profiles/profiles_<user>.m`.

### Git in a shared folder: use `lab_git`, not `git`

Each computer keeps its own `.git` folder. Syncing `.git` between computers
can corrupt the repository, so `.stglobalignore` excludes it. The synced file
`LAB_GIT.json` records the GitHub commit the shared files are at. `lab_git`
first points this computer's git at that commit, without changing any file,
and then runs the operation. Run it in MATLAB from the project folder, on
any lab computer:

```matlab
lab_git("status")                  % changes in the shared folder; what GitHub has that it lacks
lab_git("pull")                    % bring GitHub's latest code to every computer
lab_git("push", "What changed")    % commit the shared folder's changes and push them to GitHub
```

- `push` lists what it will commit and asks before committing. It commits the
  submodule first, then the project. If GitHub has newer commits, it rebases
  onto them. On a conflict it stops without pushing.
- `pull` refuses while the shared folder has uncommitted changes. Push them
  first, or discard them.
- Only one computer can run `lab_git` at a time (`LAB_GIT.lock`). Another
  computer only sees the lock once Syncthing has synced it, so wait for one
  pull or push to finish before starting another.
- Don't run plain `git pull` or `git commit` in the shared folder. If you do,
  that computer's git and the other computers' git no longer agree on which
  commit the shared files are at. To recover, run `lab_git("push", ...)`
  from that computer.
- `push` needs a GitHub sign-in on that computer, which Git for Windows
  provides through its credential manager. A running simulation keeps the
  code it started with until it restarts.

### 1. Install, on every computer

- [ ] MATLAB R2024b or later, with the toolboxes listed in
      [Requirements](#requirements).
- [ ] Syncthing, running all the time: as a Windows service, or started at
      sign-in by the account the lab uses.
- [ ] The project folder, from a clone (step 2 below) or from Syncthing's
      first sync. Put it where every account that will run MATLAB can write,
      e.g. `C:\Lab\Common_Wireless_Simulator`, not inside one user's profile.

### 2. The first computer

1. Clone the repository with its submodule:

   ```bash
   git clone --recurse-submodules https://github.com/JRW-lab/Common_Wireless_Simulator.git
   ```

2. In Syncthing, share this folder with every lab computer. Use the same
   folder ID on every computer.
3. Create a `.stignore` file in the folder containing just this line:

   ```
   #include .stglobalignore
   ```

   `.stglobalignore` ships with the project and lists everything that must
   not sync. Syncthing never syncs `.stignore` itself, so each computer needs
   this one line once. After that, edits to `.stglobalignore` reach every
   computer.
4. In MATLAB, run `lab_git("status")` once to record the shared folder's
   commit. From then on, update the lab with `lab_git` from any computer (see
   above).

### 3. Each lab computer

1. If technical staff already cloned the repository, keep that folder.
   Otherwise create an empty one. Then accept the shared folder in
   Syncthing, pointing it at that folder.
2. Before the first sync finishes, create the same one-line `.stignore`
   (`#include .stglobalignore`). Without it, this computer's `.git` folder
   would sync over the first computer's.
3. If `launch_gui` was already run on this computer before it joined the
   shared folder, delete its `db_sources.json`, ideally before step 1, so it
   never syncs over the shared one. That file registered the
   computer on its own, and every such file uses the same `lane_base`. Keep
   its `Results/<COMPUTER>/` folder.
4. Wait for the first sync to finish (Syncthing shows "Up to Date").

### 4. Register each computer (once per computer, on any computer)

The shared `db_sources.json` lists every computer that stores results. Start
MATLAB on the new computer, change to the project folder and run
`launch_gui`. If the computer is not listed yet, MATLAB prints the exact line
to add, for example:

```
{"name": "lab-07", "role": "machine", "writer": "LAB-07", "lane_base": 3000}
```

Add that line to the `"sources"` list in `db_sources.json`. You can do this
on any computer, because the file syncs. Then run `launch_gui` again on the
new computer. On this run it creates its own `Results/<COMPUTER>/` folder
and starts storing results there.

- `writer` is the Windows computer name (`getenv('COMPUTERNAME')` in
  MATLAB). If a computer is renamed or reimaged, set the environment variable
  `CWS_HOST` to its old name to keep its results folder.
- Every computer needs a different `lane_base` (1000, 2000, 3000, ...): it
  keeps the random seeds of different computers apart. The suggested value
  is the next unused one.
- Register computers one at a time and let the file sync in between. Two
  edits at once produce a Syncthing conflict copy
  (`db_sources.sync-conflict-*.json`). If that happens, merge the entries
  into `db_sources.json` and delete the copy.

The first lab computer to run `launch_gui` before `db_sources.json` exists
creates the file with itself as the only entry, with `lane_base` 1000.

### 5. Users and profiles

- Each user copies `profiles/template_profiles.m` to
  `profiles/profiles_<user>.m`, renames the function inside to match, and
  edits only that file. All users' profiles appear at the end of the GUI's
  profile list on every computer. See `profiles/README.md`.
- Profile names must be unique across the lab, so start them with your
  initials. A repeated name, or a file with an error, is skipped with a
  warning and does not affect anyone else.
- Results are matched by simulation parameters, not by profile or user.
  Identical configurations from two users therefore share their data, and
  figures always combine every computer's results.
- **One account simulates per computer at a time.** Several people may sign
  in to one computer, and anyone can render figures at any time. But while
  one account is simulating there (from the GUI or a collector), another
  account's simulation refuses to start, with a message naming the account
  that is running. Any number of simulations from the same account may run
  together. This keeps two accounts' workers from drawing the same random
  seeds. The check uses `%ProgramData%\CWS\<COMPUTER>\simulating`, a folder
  every account on the computer shares. A simulation that crashed or was
  left behind at sign-out is cleared automatically once its MATLAB has
  exited.

### 6. Check the setup

- [ ] On a lab computer, run a small collection of the first example
      profile, for example 20 frames.
- [ ] On another computer, press **Generate Figure** for the same profile.
      It shows those frames without simulating.
- [ ] `Results/` contains one folder per computer that has collected, on
      every computer.

### What is shared and what is not

| Shared (synced) | Each computer's own (`.stglobalignore`) |
|---|---|
| Code, `saved_profiles.m`, `profiles/` | `.git` (each computer's own; use `lab_git`) |
| `Results/<COMPUTER>/` of every computer | `Pre-rendered Lookup Tables/` and channel caches (rebuilt on demand) |
| `db_sources.json` (the list of computers), `LAB_GIT.json` | live SQLite files (their `.snapshot` syncs instead) |
| `.stglobalignore` | temporary files, `mysql_local.json`, editor state |

The repository's `.gitignore` keeps `Results/`, `db_sources.json` and the
users' profile files out of GitHub, but they still sync across the lab.

## What is included

### Systems

| `system_name` | Description |
|---|---|
| `OFDM` | Orthogonal frequency division multiplexing, with or without CP |
| `OTFS` | Orthogonal time frequency space modulation |
| `OTFS-DD` | OTFS with direct delay-Doppler processing |
| `ODDM` | Orthogonal delay-Doppler multiplexing, with or without CP |
| `TODDM` | Tri-orthogonal ODDM with `U` frequency levels |

### Receivers

| `receiver_name` | Description | Systems |
|---|---|---|
| `MMSE` | Linear minimum mean-square error | OFDM, OTFS, ODDM |
| `CMC-MMSE` | Cross-matrix-cancelling MMSE | OFDM, ODDM |
| `SIC-MMSE` | Iterative soft interference cancellation MMSE | ODDM (CP-free) |
| `PT-MMSE` | Partitioned time-domain MMSE, the receiver for channel estimation | ODDM (CP-free) |
| `MP` | Message passing | ODDM |
| `DD-BDFE` / `BDFE` | Block decision feedback | OFDM / OTFS |
| `ML` | Exhaustive search, small grids only | OTFS |

### Channel estimation

Every simulation in this release uses **perfect CSI**: the receiver is given
the true channel. The channel-estimation framework (`csi_settings`, with the
DD-RELAX family and OMP, SAGE and DT-MUSIC baselines) is still under
development and is not included yet. The dispatcher in
`sim_fun_ODDM_PTMMSE.m` still lists those method names, but selecting one
gives an error. For the same reason, the `recon_mse` and `Runtime: ...`
statistics never appear in the GUI's list in this release.

### Channel coding

LDPC coding is implemented in `Comm Functions/Coding Functions/` and needs
no toolbox. It is enabled per configuration with `ldpc_settings`, for
example `struct('N', 128, 'rate', 0.5, 'interleave', true)`. It works with
the `MMSE` receiver of OFDM, OTFS and ODDM and with ODDM `PT-MMSE`, and
offers systematic encoding, normalised min-sum decoding, bit interleaving,
and shortening/puncturing to a fixed rate. On the `MMSE` paths the decoder
takes exact bit LLRs from the MMSE filter's soft output
(`equalizer_MMSE_soft.m`, `symbol_llr.m`). The codeword length must divide
the frame's data bits: `M*N*log2(M_ary)` for ODDM and OTFS, but only
`M*log2(M_ary)` for OFDM, whose frame is one symbol.

The second example profile, *LDPC-coded vs uncoded OFDM, OTFS and ODDM*,
adds a coded copy of each of the first example's configurations, so it runs
as is. The comment block above it in `saved_profiles.m` explains every
`ldpc_settings` field.

`Eb` is energy per **information** bit, `Eb = Es / (log2(M) * R)`, with the
rate the code actually realises. On `PT-MMSE`, `parameters.ebn0_ref = "modbit"` selects
energy per modulation bit instead.

### Complexity references

The PT-MMSE receiver comes with an analytic FLOP count
(`Comm Functions/TX RX Functions/flops_ptmmse.m`) and a Lean 4 file
(`References/PTMMSEFlops.lean`) that machine-checks the algebra of that
count. The file needs only a plain `lean` install (no Mathlib).

## Project structure

```
Common_Wireless_Simulator/
├── launch_gui.m                  Start here: sets paths, first-run storage, opens the GUI
├── saved_profiles.m              Profile definitions (+ optional saved_profiles_local.m)
├── profiles/                     One profile file per user (profiles_<user>.m), plus a template
├── .stglobalignore               Syncthing ignore rules shared by the lab (Lab setup)
├── sim_head.m                    Runs a profile: schedules points, collects, renders
├── sim_save.m                    Simulates one point's missing frames and stores them
├── cost_head.m                   Back-to-back runtime measurement for the Runtime statistics
├── Meta Functions/
│   ├── run_sim_fun.m             parameters -> simulation function (register new scripts here)
│   ├── config_metrics.m          which statistics a configuration records
│   ├── build_point_params.m      the merged parameter struct and hash of a point
│   └── local_store_setup.m       first-run local results store
├── Comm Functions/
│   ├── OFDM Functions/  OTFS Functions/  OTFS-DD Functions/  ODDM Functions/  TODDM Functions/
│   ├── TX RX Functions/          modulators, detectors, demodulators
│   ├── Coding Functions/         LDPC
│   ├── Generation Functions/     channels, data, pulses
│   └── Custom Functions/         ambiguity functions, DFT helpers
├── Common-Wireless-Infrastructure/   (submodule) GUI, storage, figures and tables
├── References/                   Papers and the PT-MMSE Lean complexity proof
├── tests/                        matlab.unittest suites
├── Results/                      (generated, gitignored) result stores
├── Figures/                      (generated, gitignored) rendered figures and tables
└── Pre-rendered Lookup Tables/   (generated, gitignored) cached channel tables
```

Code comments cite `(notes Sn)`. These are maintainer notes that are not
part of this repository. Each file's header comment is written to stand on
its own.

## Tests

From the project root:

```matlab
results = runtests('tests')
```

- `TestConfigMetrics` runs one frame of each simulation path and checks
  that the GUI's statistic list matches what the path records. Its
  channel-estimation cases are skipped in this release.
- `TestCWSPhysicalAccuracy` checks physical behaviour: BER falls with
  Eb/N0, SER is about 2·BER for QPSK, and the counters are consistent.
- `TestFrameworkEdgeCases` covers the framework's edge cases.

## Contact

For questions, contact jrwimer@uark.edu or visit [my website](https://jrw-lab.github.io).
