function [tau_eff, P_true] = timing_offset_channel(tau_true, P, max_timing_offset)
%TIMING_OFFSET_CHANNEL  Path delays and delay support of the true channel seen through a receiver timing offset.
%   Created by: Claude (AI assistant) | Validated by user: no (marked 2026-12-29; code-only md5 in claude_work/MARKERS_README.md)
%
%   [tau_eff, P_true] = timing_offset_channel(tau_true, P, max_timing_offset)
%
%   PURPOSE. Applies a receiver timing (synchronisation) offset to the
%   true DD channel of the DD-RELAX scripts, following the perfect-CSI
%   CMC-MMSE script (sim_fun_ODDM_CMC_MMSE.m): there the offset
%   t_offset = max_timing_offset*Ts is passed to gen_HDD_direct, which
%   adds it to every path's delay argument,
%       e^{j2pi(nu_i + nF0)(l Ts - tau_i + t_offset)} A((l-m)Ts + t_offset - tau_i, ...),
%   i.e. it replaces tau_i by tau_i - t_offset in both terms. build_HDD
%   uses the same channel formula without t_offset, so passing
%   tau_eff = tau_true - t_offset reproduces that model exactly. The offset
%   is fixed (the same for every frame), as in the original, and the
%   receiver is not told about it: only the TRUE channel H uses tau_eff.
%   P_true widens the delay support (L1, L2) so H keeps every tap of the
%   shifted paths; the receiver's own P, and so its pilot window and
%   estimates, stay unchanged.
%
%   INPUTS
%     tau_true           EVA path delays (s), column vector.
%     P                  oddm_config struct (Ts, Q, L1, L2, M).
%     max_timing_offset  offset in units of Ts; |value| < 1, the limit the
%                        original's ambiguity table imposes.
%
%   OUTPUTS
%     tau_eff  tau_true - max_timing_offset*Ts.
%     P_true   P with L1 and L2 enlarged to cover tau_eff when needed;
%              identical to P when the offset is 0.
%
%   LIMITS. A positive offset makes the first EVA path's delay negative.
%   L1 + L2 < M must still hold after the widening (asserted).
%   Notes: notes/timing_offset_channel_NOTES.md.

%% ===== 1. VALIDATION =====
% The offset is a real scalar below one delay bin, as in the original.

% Refuse anything the original could not simulate.
if ~isscalar(max_timing_offset) || ~isreal(max_timing_offset) || abs(max_timing_offset) >= 1
    error("timing_offset_channel:range", ...
        "max_timing_offset must be a real scalar with |value| < 1 (units of Ts); got %s.", mat2str(max_timing_offset));
end

%% ===== 2. SHIFTED DELAYS AND SUPPORT =====
% The shifted delays, then the support oddm_config would give them.

% Zero offset: the channel and support are untouched (bit-identical to before).
tau_eff = tau_true;
P_true = P;
if max_timing_offset == 0, return; end

% Every path moves by the same offset.
t_offset = max_timing_offset * P.Ts;
tau_eff = tau_true - t_offset;

% Support before and after the paths, as oddm_config's L1 = Q, L2 = Q + floor(tau_max/Ts), never narrower than P's.
P_true.L1 = max(P.L1, P.Q + floor(-min(tau_eff) / P.Ts));
P_true.L2 = max(P.L2, P.Q + floor(max(tau_eff) / P.Ts));
assert(P_true.L1 + P_true.L2 < P.M, "timing_offset_channel:support", ...
    "Widened delay support L1 + L2 = %d does not fit M = %d.", P_true.L1 + P_true.L2, P.M);
end
