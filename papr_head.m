function result = papr_head(settings)
%PAPR_HEAD  Measure, or render the newest measurement of, the transmit PAPR of every point of a profile. The GUI calls this instead of sim_head when a "PAPR: ..." statistic is selected.
%   Created by: Claude (AI assistant) | Validated by user: no (marked 2026-12-29; code-only md5 in claude_work/MARKERS_README.md)
%
%   result = papr_head(settings)
%
%   PURPOSE. PAPR is a property of the transmitted waveform, not of the
%   receiver, so it is not collected with the error rates (nothing in
%   sim_lookup holds it). For each point of the selected profile this
%   builds the DD frame exactly as that point's sim function places pilot
%   and data (superimposed pilots with csi_settings/n_pilots, the 2L or 1L
%   guard frame, or data only for perfect CSI), maps it to the continuous
%   CP-free ODDM waveform with oddm_tx_basis (Ts/10 sampling), and records
%   PAPR = max|x(t)|^2 / mean|x(t)|^2 per frame. Every point uses the same
%   data draws (one private stream), so the curves differ only by the frame
%   layout. A data-only reference at the profile's first geometry is drawn
%   dashed. Notes: notes/papr_head_NOTES.md.
%
%   settings (from WirelessSimulator.buildSettings)
%     profile_sel       index into saved_profiles()
%     figure_statistic  "PAPR: median" or "PAPR: 99.9th percentile"
%     num_frames        frames per point; 0 = render the newest saved
%                       measurement instead of measuring
%     vis_type          "figure" or "table"; legend_loc as sim_head
%     status_fcn        optional @(msg, frac) for GUI progress
%
%   OUTPUT. result struct (profile, primary_var/vals, per point ic, ip,
%   hash, papr samples in dB, host, when, file); saved to
%   Logs/papr/<profile>_<host>_<stamp>.mat when measured.
%
%   LIMITS. Linear transmitter only (a point with pa_model is refused).
%   QPSK, RRC, CP-free ODDM. A guard frame with gamma_p_ref "noise" (pilot
%   tied to N0) is refused: none of the paper's profiles uses it.

%% ===== 1. PROFILE AND POINTS =====
% The selected profile's points by the shared definition, and the requested statistic.

% Defaults, paths and the statistic.
if ~isfield(settings,'status_fcn') || isempty(settings.status_fcn), settings.status_fcn = @(msg, frac) []; end
stat = string(settings.figure_statistic);
if ~any(stat == ["PAPR: median" "PAPR: 99.9th percentile"])
    error("papr_head:unknownStatistic", '"%s" is not a PAPR statistic.', stat);
end
cws = fileparts(mfilename('fullpath'));
cd(cws);
addpath(fullfile(cws,'Meta Functions'));
addpath(genpath(fullfile(cws,'Comm Functions')));

% The profile; a secondary sweep is not supported.
[all_profiles, profile_names] = saved_profiles();
profile = all_profiles{settings.profile_sel};
pname = string(profile_names(settings.profile_sel));
if isfield(profile,'secondary_var') && ~isempty(profile.secondary_var)
    error("papr_head:secondaryVar", 'Profile "%s" sweeps a secondary variable; PAPR handles primary sweeps only.', pname);
end

% Every point's merged parameters and hash.
pv = profile.primary_vals;
pts = struct('ip',{},'ic',{},'par',{},'hash',{});
for ic = 1:numel(profile.configs)
    for ip = 1:numel(pv)
        [par, h, ok] = build_point_params(profile, pv(ip), ic);
        if ok, pts(end+1) = struct('ip',ip,'ic',ic,'par',par,'hash',string(h)); end %#ok<AGROW>
    end
end

%% ===== 2. MEASURE OR LOAD =====
% Measure every point over num_frames frames and save, or load the newest saved measurement whose points match.

num_frames = 0;
if isfield(settings,'num_frames'), num_frames = settings.num_frames; end
if num_frames <= 0
    result = load_latest(cws, pname, [pts.hash]);
    msg = sprintf('Rendering PAPR measured on %s, %s.', result.host, string(result.when));
    fprintf('%s\n  (saved measurement %s; nothing is being measured)\n', msg, result.file);
    settings.status_fcn(msg, 1);

% Measure, then save under Logs/papr.
else
    result = measure(pts, num_frames, pname, settings.status_fcn);
    result.primary_var = profile.primary_var;
    result.primary_vals = pv;
    out = fullfile(cws,'Logs','papr');
    if ~isfolder(out), mkdir(out); end
    fn = fullfile(out, sprintf('%s_%s_%s.mat', regexprep(char(pname),'[^A-Za-z0-9]+','_'), ...
        regexprep(char(result.host),'[^A-Za-z0-9]+','_'), char(datetime(result.when,'Format','yyyyMMdd_HHmmss'))));
    save(fn, 'result');
    result.file = string(fn);
    fprintf('saved %s\n', fn);
end

%% ===== 3. SHOW =====
% A figure (one curve per config, the data-only reference dashed) or a table.

% The chosen statistic of every point.
q = 50; if stat == "PAPR: 99.9th percentile", q = 99.9; end
y = cellfun(@(v) prctile(v, q), result.papr);
yref = prctile(result.papr_ref, q);
for j = 1:numel(y)
    fprintf('  %-40s %s = %-6g  PAPR %s: %.2f dB\n', string(profile.legend_vec{min(result.ic(j), end)}), result.primary_var, pv(result.ip(j)), extractAfter(stat, "PAPR: "), y(j));
end
fprintf('  data only (no pilot), first geometry: %.2f dB\n', yref);

% Table view.
if isfield(settings,'vis_type') && string(settings.vis_type) == "table"
    cfg = strings(numel(result.ic),1);
    for j = 1:numel(result.ic), cfg(j) = string(profile.legend_vec{min(result.ic(j), end)}); end
    T = table(cfg, pv(result.ip).', y(:), 'VariableNames', {'Config', char(result.primary_var), 'PAPR_dB'});
    f = uifigure('Name', "PAPR - " + result.profile);
    uitable(f, 'Data', T, 'Position', [10 10 f.Position(3)-20 f.Position(4)-20]);
    return;
end

% Figure view: one line per config in the profile's styles.
figure('Name', "PAPR - " + result.profile, 'Color', 'w'); hold on; grid on; box on;
hs = gobjects(0);
for ic = unique(result.ic).'
    k = find(result.ic == ic); [~, s] = sort(result.ip(k)); k = k(s);
    h = plot(pv(result.ip(k)), y(k), char(profile.line_styles{min(ic, end)}), 'LineWidth', 1.5, 'MarkerSize', 7);
    if isfield(profile,'line_colors'), c = char(profile.line_colors{min(ic, end)}); set(h, 'Color', c, 'MarkerFaceColor', c); end
    hs(end+1) = h; %#ok<AGROW>
end

% Data-only reference, labels, legend and title.
hs(end+1) = yline(yref, '--k', 'LineWidth', 1.2);
xlabel(string(result.primary_var), 'Interpreter', 'none');
ylabel(sprintf('PAPR, %s (dB)', extractAfter(stat, "PAPR: ")));
lg = [arrayfun(@(ic) string(profile.legend_vec{min(ic, end)}), unique(result.ic).') "data only, no pilot"];
loc = 'best'; if isfield(settings,'legend_loc') && ~isempty(settings.legend_loc), loc = settings.legend_loc; end
legend(hs, lg, 'Interpreter', 'latex', 'Location', loc);
set(gca, 'FontSize', 12, 'TickLabelInterpreter', 'latex');
title({char(result.profile), sprintf('continuous waveform (Ts/10), %d frames/point, %s, %s', result.n_frames, result.host, ...
    char(datetime(result.when,'Format','yyyy-MM-dd HH:mm')))}, 'Interpreter', 'none', 'FontWeight', 'normal', 'FontSize', 10);
end

function result = measure(pts, nf, pname, status_fcn)
% PAPR samples (dB) of every point over nf frames, the same data draws at every point.

% Per point: frame layout, waveform basis (cached per geometry), PAPR per frame.
papr = cell(numel(pts), 1); bkey = ""; CH = 250;
Sq = [1+1j; 1-1j; -1+1j; -1-1j]/sqrt(2);
for j = 1:numel(pts)
    [geo, pil, dmask] = frame_layout(pts(j).par);
    key = sprintf('%d_%d_%g_%g_%g', geo.M, geo.N, geo.T, geo.alpha, geo.Q);
    if key ~= bkey, B = oddm_tx_basis(geo); bkey = key; end

    % Fixed private stream: every point sees the same QPSK draws (common random numbers).
    rs = RandStream('mt19937ar', 'Seed', 20261030);
    v = zeros(nf, 1); MN = geo.M*geo.N;
    for c0 = 1:CH:nf
        nc = min(CH, nf - c0 + 1);
        X = Sq(randi(rs, 4, MN, nc)) .* dmask + pil;
        pw = abs(B*X).^2;
        v(c0:c0+nc-1) = 10*log10(max(pw) ./ mean(pw)).';
    end
    papr{j} = v;
    status_fcn(sprintf('PAPR point %d of %d', j, numel(pts)), j/numel(pts));
end

% Data-only reference at the first point's geometry, same draws.
[geo, ~, ~] = frame_layout(pts(1).par);
B = oddm_tx_basis(geo); rs = RandStream('mt19937ar', 'Seed', 20261030);
ref = zeros(nf, 1); MN = geo.M*geo.N;
for c0 = 1:CH:nf
    nc = min(CH, nf - c0 + 1);
    pw = abs(B*Sq(randi(rs, 4, MN, nc))).^2;
    ref(c0:c0+nc-1) = 10*log10(max(pw) ./ mean(pw)).';
end

% Result struct, with the conditions of the run.
result = struct('profile', pname, 'ic', [pts.ic].', 'ip', [pts.ip].', 'hash', [pts.hash].', ...
    'papr', {papr}, 'papr_ref', ref, 'n_frames', nf, 'host', string(getenv('COMPUTERNAME')), 'when', datetime('now'));
end

function [geo, pil, dmask] = frame_layout(par)
% The point's geometry, its fixed pilot vector and data mask, as its sim function builds the frame.

% Refuse what this measurement does not model.
if isfield(par,'pa_model'), error("papr_head:pa", 'PAPR is measured for a linear transmitter; this point sets pa_model.'); end
if isfield(par,'zero_pad') && logical(par.zero_pad), error("papr_head:zeroPad", 'zero_pad frames are not modelled.'); end
if string(par.shape) ~= "rrc", error("papr_head:shape", 'RRC pulse only; got "%s".', par.shape); end

% Geometry and the oddm_config frame constants (pilot row, guard, window).
geo = struct('M', par.M, 'N', par.N, 'T', par.T, 'alpha', par.alpha, 'Q', par.Q);
P = oddm_config('N',par.N,'M',par.M,'fc',par.Fc,'sub',1/par.T,'alpha',par.alpha,'Q',par.Q,'v_kmh',par.vel,'frame_layout',"guard_end");
MN = par.M*par.N; np0 = find(P.kbins==0, 1);
pil = zeros(MN, 1); dmask = true(MN, 1);

% Perfect CSI: data on every cell, no pilot.
if ~isfield(par,'csi_settings'), return; end
cs = par.csi_settings; method = string(cs.method);
gp = 10^(field_top(par, cs, 'gamma_p')/10);

% Superimposed pilots: K equal pilots at the simulator's rows, data everywhere (SI notes S15, S35).
if method == "SP-LDPC"
    nP = 1;
    if isfield(par,'n_pilots'), nP = par.n_pilots; elseif isfield(cs,'n_pilots'), nP = cs.n_pilots; end
    if nP > 1, mpl = P.mp - (0:nP-1)*floor((P.mp - P.L1)/(nP-1)); else, mpl = P.mp; end

    % Frame-end layout: the first pilot at M-L2-1, the others L rows apart (SI notes S40).
    if isfield(cs,'pilot_layout')
        if string(cs.pilot_layout) ~= "frame_end", error("papr_head:pilotLayout", 'csi_settings.pilot_layout accepts only "frame_end".'); end
        mpl = P.M - P.L2 - 1 - (0:nP-1)*P.L;
        if mpl(end) < P.L1, error("papr_head:tooManyPilots", '%d pilots of window %d do not fit M = %d.', nP, P.L, P.M); end
    end
    pil(mpl(:)*P.N + np0) = sqrt(gp*MN/nP);
    return;
end

% Guard frames: data off the guard (2L) or off the window (1L), one clean pilot (DDRELAX notes S10, DDRELAXL notes S6).
if any(method == ["DD-RELAX" "DD-RELAX-L"])
    if ~isfield(cs,'gamma_p_ref') || string(cs.gamma_p_ref) == "noise"
        error("papr_head:noiseRef", 'gamma_p_ref "noise" ties the pilot to N0; not modelled.');
    end
    if method == "DD-RELAX", off = P.guard; else, off = P.Rp; end
    rowsOff = reshape(off(:)*P.N + (1:P.N), [], 1);
    dmask(rowsOff) = false;
    pil(P.mp*P.N + np0) = sqrt(gp*nnz(dmask));
    return;
end
error("papr_head:method", 'csi_settings.method "%s" has no PAPR frame model here.', method);
end

function v = field_top(par, cs, f)
% A field defined at top level (a swept value) or inside csi_settings.
if isfield(par, f), v = par.(f); else, v = cs.(f); end
end

function result = load_latest(cws, pname, hashes)
% The newest saved measurement of this profile whose points match today's hashes.
d = dir(fullfile(cws,'Logs','papr', [regexprep(char(pname),'[^A-Za-z0-9]+','_') '_*.mat']));
if isempty(d)
    error("papr_head:noMeasurement", ['No PAPR measurement saved for "%s". Set Number of Trials ' ...
        '(frames per point, e.g. 5000) and press Simulate.'], pname);
end
[~, o] = sort([d.datenum], 'descend');
for k = o
    S = load(fullfile(d(k).folder, d(k).name), 'result');
    if isequal(sort(S.result.hash), sort(hashes(:)))
        result = S.result; result.file = string(fullfile(d(k).folder, d(k).name));
        return;
    end
end
error("papr_head:staleMeasurement", 'Every saved PAPR measurement of "%s" is for other points; measure again.', pname);
end
