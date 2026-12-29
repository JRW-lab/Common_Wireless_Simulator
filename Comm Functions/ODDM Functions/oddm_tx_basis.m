function [B, nt, dt] = oddm_tx_basis(geo, RES)
%ODDM_TX_BASIS  Sparse map from a DD frame to the continuous CP-free ODDM transmit waveform.
%   Created by: Claude (AI assistant) | Validated by user: no (marked 2026-12-29; code-only md5 in claude_work/MARKERS_README.md)
%
%   [B, nt, dt] = oddm_tx_basis(geo)
%   [B, nt, dt] = oddm_tx_basis(geo, RES)
%
%   PURPOSE. Returns B such that x = B*X is the transmitted CP-free ODDM
%   waveform of the DD frame X (delay-major, index m*N + n + 1), sampled at
%   dt = Ts/RES over [0, NT + Q*Ts]: column m*N+n+1 is the RRC pulse train
%   delayed by m*Ts, times exp(j*2*pi*n*F0*(t - m*Ts)). It is the basis of
%   pa_dd.m (its local build_basis, copied verbatim so the PA and the PAPR
%   measurement see the same waveform) and of the PAPR study
%   (ODDM Superimposed Pilot DD-RELAX/verify/papr, PAPR_NOTES S1).
%
%   INPUTS
%     geo  struct with M, N, T, alpha (RRC roll-off) and Q (pulse span, even).
%     RES  samples per Ts, default 10 (as pa_dd and the PAPR study).
%
%   OUTPUTS
%     B   nt x M*N sparse complex matrix.
%     nt  number of time samples; dt the sample spacing (s).
%
%   LIMITS. RRC pulse only; one isolated frame (nothing before or after it).
%   Used by papr_head.m (notes/papr_head_NOTES.md S1).

%% ===== 1. PULSE TRAIN =====
% The unit-energy RRC pulse train of gen_pulse_train(RES,false,T,M,N,"rrc",Q,alpha).

% Sample grid and the truncated RRC pulse's energy.
if nargin < 2 || isempty(RES), RES = 10; end
M = geo.M; N = geo.N; T = geo.T; Ts = T/M; F0 = 1/(N*T); dt = Ts/RES;
tp = (0:dt:N*T).';
a1 = rrc_trunc((0:dt:geo.Q*Ts).' - geo.Q*Ts/2, geo.alpha, Ts, geo.Q/2);

% N pulses one T apart, normalised to unit energy.
g = zeros(numel(tp), 1);
for k = 0:N-1, g = g + rrc_trunc((tp - geo.Q*Ts/2) - k*T, geo.alpha, Ts, geo.Q/2); end
g = g / sqrt(N*sum(a1.^2));

%% ===== 2. SPARSE BASIS =====
% Non-zero samples of the pulse train, placed at integer sample offsets m*RES, one column per DD cell.

% Index lists, one block of non-zeros per (m, n).
nz = find(g ~= 0); gv = g(nz); i0 = nz - 1;
nt = round((N*T + geo.Q*Ts)/dt) + 1;
I = zeros(numel(nz)*M*N, 1); J = I; V = complex(I); q = 0;

% Delay shift m*Ts and Doppler modulation n*F0 of each cell.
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
% Truncated RRC pulse, as pa_dd.m's copy of RRCt_trunc (Common Wireless Properties/CP-Free ODDM/Functions).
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
