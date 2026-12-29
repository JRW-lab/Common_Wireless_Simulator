function [Xpa, st, x, xpa] = pa_dd(X, pa, geo, frame)
%PA_DD  Pass DD-domain ODDM frames through a memoryless power amplifier on the continuous waveform and project back.
%   Created by: Claude (AI assistant) | Validated by user: no (marked 2026-12-29; code-only md5 in claude_work/MARKERS_README.md)
%
%   [Xpa, st] = pa_dd(X, pa, geo, frame)
%   [Xpa, st, x, xpa] = pa_dd(X, pa, geo, frame)
%
%   PURPOSE. The transmitter non-linearity of verify/pa/PA_METHOD.md S3 (ODDM
%   Superimposed Pilot DD-RELAX). Each column of X is one frame's DD symbols
%   in delay-major order (cell (m,n) at m*N+n+1). The frame is turned into
%   the continuous CP-free ODDM waveform x = B*X, sampled at Ts/RES, where
%   column m*N+n+1 of B is the RRC pulse train of gen_pulse_train delayed by
%   m*Ts and modulated by exp(j2*pi*n*F0*(t - m*Ts)) (the basis of
%   verify/papr/papr_continuous.m). The PA acts on x sample by sample and
%   its output is projected back onto the DD grid with the matched filter,
%   Xpa = (B'B) \ (B' xpa), which drops the out-of-band part as the
%   receive filter would. A linear PA therefore returns X to rounding.
%
%   The operating point is fixed by the LONG-RUN mean input power P_in of
%   the frame type (exact, from the basis and the frame description), not
%   by each frame: A_sat^2 = P_in * 10^(ibo_db/10). The output is scaled by
%   one constant g so that its long-run mean power equals P_in, i.e. Eb/N0
%   refers to the PA's output power (PA_METHOD.md S4(a)).
%
%   INPUTS
%     X      MN x c complex, c frames.
%     pa     struct: model "rapp" (needs p), "clip" (soft limiter) or
%            "saleh"; ibo_db, input backoff in dB.
%     geo    struct: M, N, T, alpha, Q (RRC pulse only).
%     frame  struct describing the frame type, for P_in and g:
%              det     MN x 1 deterministic part (pilots; zeros if none);
%              dataIdx indices carrying independent unit-energy QPSK.
%
%   OUTPUTS
%     Xpa    MN x c, the PA output on the DD grid.
%     st     struct: P_in, A_sat, g, obo_db (10log10 of the saturated
%            output power over the mean output power), oob (fraction of
%            the output energy outside span(B), this call's frames),
%            k_data (complex Bussgang gain of the data cells on the grid)
%            k_pilot (gain of each pilot cell over its nominal value,
%            one per non-zero entry of frame.det, in index order) and
%            k_row (M x 1, the data gain of each delay row; k_data for a
%            row without data).
%     x, xpa the waveforms before and after the PA (nt x c), on request.
%
%   LIMITS. Memoryless AM/AM, AM/PM only (no memory effects). RRC pulse
%   only, RES = 10 samples per Ts. One isolated frame (zero before and
%   after). Projection before the channel: distortion outside span(B) that
%   the channel's Doppler could move back in is ignored (PA_METHOD.md S3,
%   checked in verify/pa/pa_frame_study.m). Notes: notes/pa_dd_NOTES.md.

%% ===== 1. BASIS AND OPERATING POINT (CACHED) =====
% Builds the sparse waveform basis and its Gram factor once per geometry,
% and P_in, A_sat and the output scale g once per (geometry, PA, frame type).

% Persistent caches.
persistent basisKey Bc Rg nt
persistent opMap
if isempty(opMap), opMap = containers.Map('KeyType','char','ValueType','any'); end

% Basis key and build (notes S1).
RES = 10;
gk = sprintf('%d_%d_%.12g_%.12g_%d', geo.M, geo.N, geo.T, geo.alpha, geo.Q);
if isempty(basisKey) || ~strcmp(basisKey, gk)
    [Bc, nt] = build_basis(geo, RES);
    Rg = chol(Bc'*Bc);
    basisKey = gk;
end

% Operating-point key: geometry, PA and a fingerprint of the frame type.
dz = find(frame.det);
fp = sprintf('%d_%s_%s_%d_%d', numel(frame.dataIdx), mat2str(dz(:).'), num2str(full(frame.det(dz)).', '%.10g,'), ...
    sum(frame.dataIdx), sum(frame.dataIdx.^2));
ok = sprintf('%s|%s_%.6g_%.6g|%s', gk, string(pa.model), pa.ibo_db, getp(pa), fp);

% Long-run P_in (exact), A_sat, the output scale and the grid gains from 256 frames on a private stream (notes S2, S3).
if ~isKey(opMap, ok)
    bn = full(sum(abs(Bc).^2, 1)).';
    P_in = (sum(bn(frame.dataIdx)) + norm(Bc*frame.det)^2) / nt;
    A_sat = sqrt(P_in * 10^(pa.ibo_db/10));
    rs = RandStream('mrg32k3a', 'Seed', 7);
    Sq = [1+1j; 1-1j; -1+1j; -1-1j]/sqrt(2);
    Xs = repmat(full(frame.det), 1, 256);
    Xs(frame.dataIdx, :) = Xs(frame.dataIdx, :) + Sq(randi(rs, 4, numel(frame.dataIdx), 256));
    y = amp(Bc*Xs, pa, A_sat);
    g = sqrt(P_in / mean(abs(y).^2, 'all'));

    % Bussgang gains on the grid: the data cells off the pilots, and each pilot cell over its nominal value (notes S3).
    Ys = g * (Rg \ (Rg' \ (Bc'*y)));
    di = setdiff(frame.dataIdx(:), dz);
    k_data = sum(Ys(di,:) .* conj(Xs(di,:)), 'all') / sum(abs(Xs(di,:)).^2, 'all');
    k_pilot = mean(Ys(dz,:), 2) ./ full(frame.det(dz));

    % The data gain of each delay row: compression is local in time, strongest in the pilot's rows (notes S3).
    k_row = k_data * ones(geo.M, 1);
    for m = 0:geo.M-1
        c = intersect(di, m*geo.N + (1:geo.N).');
        if ~isempty(c), k_row(m+1) = sum(Ys(c,:) .* conj(Xs(c,:)), 'all') / sum(abs(Xs(c,:)).^2, 'all'); end
    end
    opMap(ok) = struct('P_in', P_in, 'A_sat', A_sat, 'g', g, 'obo_db', 10*log10((g*psat(pa, A_sat))^2 / P_in), ...
        'k_data', k_data, 'k_pilot', k_pilot, 'k_row', k_row);
end
st = opMap(ok);

%% ===== 2. PA AND PROJECTION =====
% Waveform, amplifier, output scale, matched-filter projection.

% Waveform, PA, output scale.
x = Bc*X;
xpa = st.g * amp(x, pa, st.A_sat);

% Project back: Xpa = (B'B) \ B' xpa, through the cached Cholesky factor.
Xpa = Rg \ (Rg' \ (Bc'*xpa));

% Share of the output energy outside span(B), for these frames.
st.oob = 1 - real(sum(conj(Xpa).*(Bc'*xpa), 'all')) / sum(abs(xpa).^2, 'all');
if nargout < 3, clear x xpa; end
end

%% ===== LOCAL FUNCTIONS =====

function y = amp(x, pa, A_sat)
% Memoryless AM/AM and AM/PM on complex samples.
A = abs(x);
switch string(pa.model)

    % Rapp solid-state PA: smooth compression, no AM/PM.
    case "rapp"
        y = x ./ (1 + (A/A_sat).^(2*pa.p)).^(1/(2*pa.p));

    % Ideal soft limiter: Rapp with p -> infinity.
    case "clip"
        y = x .* min(1, A_sat ./ max(A, eps));

    % Saleh TWT, normalised: output amplitude peaks at r = A/A_sat = 1, AM/PM (pi/6) r^2/(1+r^2).
    case "saleh"
        r = A / A_sat;
        y = x .* (2 ./ (1 + r.^2)) .* exp(1j*(pi/6)*r.^2 ./ (1 + r.^2));

    % Anything else is refused.
    otherwise
        error("pa_dd:model", 'pa.model = "%s"; expected "rapp", "clip" or "saleh".', pa.model);
end
end

function v = getp(pa)
% Rapp smoothness, or 0 for the other models.
if isfield(pa, 'p'), v = pa.p; else, v = 0; end
end

function a = psat(pa, A_sat)
% Saturated output amplitude for a unit small-signal gain.
if string(pa.model) == "saleh", a = A_sat; else, a = A_sat; end
end

function [B, nt] = build_basis(geo, RES)
% Sparse basis: column m*N+n+1 is the RRC pulse train delayed by m*Ts, times exp(j2*pi*n*F0*(t - m*Ts)) (notes S1).
M = geo.M; N = geo.N; T = geo.T; Ts = T/M; F0 = 1/(N*T); dt = Ts/RES;

% Pulse train as gen_pulse_train(RES,false,T,M,N,"rrc",Q,alpha), on samples t = k*dt.
tp = (0:dt:N*T).';
a1 = rrc_trunc((0:dt:geo.Q*Ts).' - geo.Q*Ts/2, geo.alpha, Ts, geo.Q/2);
g = zeros(numel(tp), 1);
for k = 0:N-1, g = g + rrc_trunc((tp - geo.Q*Ts/2) - k*T, geo.alpha, Ts, geo.Q/2); end
g = g / sqrt(N*sum(a1.^2));

% Non-zero samples, placed at integer sample offsets m*RES.
nz = find(g ~= 0); gv = g(nz); i0 = nz - 1;
nt = round((N*T + geo.Q*Ts)/dt) + 1;
I = zeros(numel(nz)*M*N, 1); J = I; V = complex(I); q = 0;
for m = 0:M-1
    ix = i0 + m*RES + 1;
    for n = 0:N-1
        k = q + (1:numel(nz));
        I(k) = ix; J(k) = m*N + n + 1; V(k) = gv .* exp(1j*2*pi*n*F0*((ix - 1)*dt - m*Ts));
        q = q + numel(nz);
    end
end
B = sparse(I, J, V, nt, M*N);
end

function r = rrc_trunc(t, alpha, Ts, q)
% Truncated RRC pulse, a copy of RRCt_trunc (Common Wireless Properties/CP-Free ODDM/Functions) so CWS is self-contained.
tol = 0.0001*Ts; R = 0.5/Ts; r = 0*t;
c1 = abs(t) < tol;
c2 = abs(abs(t) - (64*alpha^2*R^2)^(-1/2)) < tol;
c3 = (abs(t) - q*Ts) > tol;
c4 = ~(c1 | c2 | c3);

% The two removable singularities, then the general case.
r(c1) = sqrt(2*R) * (1 - alpha + 4*alpha/pi);
t2 = t(c2);
r(c2) = (sqrt(2*R) ./ (2*pi*R*(1 - 192*alpha^2*R^2*t2.^2))) .* (2*pi*R*(1-alpha)*cos(2*pi*R*(1-alpha)*t2) ...
    + 8*R*alpha*(cos(2*pi*R*(1+alpha)*t2) - 2*pi*R*(1+alpha)*t2.*sin(2*pi*R*(1+alpha)*t2)));
t4 = t(c4);
r(c4) = (sqrt(2*R) ./ (1 - 64*alpha^2*R^2*t4.^2)) .* (sin(2*pi*R*(1-alpha)*t4)./(2*pi*R*t4) + 4*alpha/pi*cos(2*pi*R*(1+alpha)*t4));
end
