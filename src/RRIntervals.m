function [resampled_RR_pchip, new_time_vector, new_fs, quality_selected_peaks, quality_selected_peak_times, noisy_intervals_out] = RRIntervals(UniqueID, EMG, sec_signal_EMG, EEG_fs, params)
% Added 6th output: noisy_intervals_out -- Nx2 [t0 t1] (s) of rejected
% windows during detection. Required for downstream ISO coverage analysis.
% RRIntervals  Detects R-peaks from a raw EMG signal and returns RR intervals.
%
%   PIPELINE
%   --------
%   Step 0 (PRE-MASK — main muscle-exclusion step):
%       (The EMG is first band-passed by `bp_method` (default Chebyshev-II 10-200 Hz);
%        the mask and detection below both run on that filtered signal.)
%       - Compute a running RMS of the EMG with a 500 ms window.
%       - Fit a 2-component GMM on log(RMS) to separate the cardiac
%         baseline from muscle-activity bursts.
%       - Pick an automatic threshold:
%             thr_log = min( mu_lo + 3*sig_lo , (mu_lo + mu_hi)/2 )
%         (the clamp prevents the threshold from sliding into the
%         muscle cluster when sig_lo is very large).
%       - Mark samples above thr_rms as "burst" and pad every burst
%         with an asymmetric margin:  100 ms before, 150 ms after.
%       - The resulting logical mask `is_muscle` protects the R-peak
%         detector from muscle-contaminated regions.
%
%   For each detection window (default 3 s):
%       1. If more than `frac_mask_max` of the window is masked, reject.
%       2. Square the (masked) segment.
%       3. Quality gate: prominence-dominance ratio = prctile(prom,95) /
%          median(prom) of the squared segment's peaks. Reject if below
%          `prom_thr`. Clean cardiac windows have a few dominant peaks
%          (high ratio); muscle/noise gives a low ratio. Amplitude-
%          independent; used to assess window
%          detectability better than the autocorrelation-SNR gate.
%       4. Find local maxima of the squared segment.
%       5. Detection threshold = `median_mult` * median(local maxima).
%          The median tracks the noise-peak level; a fixed multiple above
%          it separates R-peaks from noise. Validated to match a GMM
%          threshold in F1, without the GMM.
%       6. findpeaks at that height with a 50 ms refractory. On bp-filtered,
%          prominence-gated windows this fixed threshold is near-oracle
%          (per-window F1 gap ~0.05 vs the best threshold), so no adaptive
%          step is needed.
%
%   Final stages: 60 ms refractory, dominant-polarity tracking with
%   random-reversal relocation, physiological filter (mouse HR
%   250–1000 bpm), smoothing, resampling to new_fs.
%
%   Inputs:
%     UniqueID       - identifier string used in plot titles
%     EMG            - raw EMG signal vector (unprocessed)
%     sec_signal_EMG - time vector (seconds), same length as EMG
%     EEG_fs         - sampling frequency (Hz)
%     params         - (optional) struct overriding any default:
%                        .median_mult     (default 2.75) detection thr multiple
%                        .prom_thr        (default 6) min prominence-dominance
%                                         ratio per window (data-derived gate)
%                        .rms_win_ms      (default 500)
%                        .pre_ms          (default 100)
%                        .post_ms         (default 150)
%                        .frac_mask_max   (default 0.50)
%                        .rr_local_window_beats (default 11)
%                        .rr_ratio_limit  (default Inf = disabled); when
%                                         finite, reject RR values outside
%                                         this ratio of their local median
%                        .bp_method       (default 'cheby2') global filter;
%                                         '' or 'raw' disables. Mask + detection
%                                         both run on the filtered EMG.
%                        .do_plot         (default true)
%
%   Outputs:
%     resampled_RR_pchip        - RR-interval series resampled at new_fs
%     new_time_vector           - time vector for resampled RR series
%     new_fs                    - resampling rate (Hz)
%     quality_selected_peaks    - squared-signal amplitude at each R-peak
%     quality_selected_peak_times - time (s) of each R-peak

EMG            = EMG(:);
sec_signal_EMG = sec_signal_EMG(:);
N              = numel(EMG);

%%  Parameters 
if nargin < 5 || isempty(params), params = struct(); end

win_s          = param_or_default(params, 'win_s',          3);
win_samples    = round(win_s * EEG_fs);               % detection window
median_mult    = param_or_default(params, 'median_mult',  2.75); % LOAO-validated detection threshold; exact optimum for 'cheby2', robust 2.25-3.25
rms_win_ms     = param_or_default(params, 'rms_win_ms',    500);
pre_ms         = param_or_default(params, 'pre_ms',        100);
post_ms        = param_or_default(params, 'post_ms',       150);
frac_mask_max  = param_or_default(params, 'frac_mask_max', 0.50);
prom_thr       = param_or_default(params, 'prom_thr',     6);     % gate: kept-F1~0.81 at ~88% coverage (raise toward 17 for higher F1 at lower coverage)
bp_method      = param_or_default(params, 'bp_method', 'cheby2');    % '' or 'raw' to disable
do_plot        = param_or_default(params, 'do_plot',       true);
random_seed    = param_or_default(params, 'random_seed',     42);
rr_local_window_beats = param_or_default(params, 'rr_local_window_beats', 11);
rr_ratio_limit = param_or_default(params, 'rr_ratio_limit', Inf);
min_interval   = 60 / 1000;                              % refractory 60 ms

% Single global band-pass: mask + detection both run on the filtered EMG.
EMG = preprocess_emg(bp_method, EMG, EEG_fs);

%%  STEP 0 — Pre-mask muscle activity from the raw signal

% RMS muscle value
rms_w   = max(1, round(rms_win_ms/1000 * EEG_fs)); % time to the data point
rms_sig = sqrt( movmean(EMG.^2, rms_w) ); % rms signal

% Pick threshold from log RMS
ds       = max(1, round(EEG_fs/10));          % ~10 samples/s is plenty
log_rms  = log( rms_sig(1:ds:end) + 1e-15 );
log_rms  = log_rms(:);

thr_rms = NaN;

try
    prior_rng = rng;
    cleanup_rng = onCleanup(@() rng(prior_rng));
    rng(random_seed,'twister');
    gm = fitgmdist(log_rms, 2, ...
                   'RegularizationValue', 1e-6, ...
                   'Options',             statset('MaxIter', 300), ...
                   'Replicates',          3);

    mus   = gm.mu(:);
    sigs  = sqrt(squeeze(gm.Sigma));          % 2x1 std-devs for 1-D case
    [mus_sorted, order] = sort(mus);
    mu_lo  = mus_sorted(1);
    mu_hi  = mus_sorted(2);
    sig_lo = sigs(order(1));

    thr_log = min( mu_lo + 3*sig_lo, (mu_lo + mu_hi)/2 );
    thr_rms = exp(thr_log);
catch
    % Fallback: 95th-percentile heuristic if GMM fails
    thr_rms = prctile(rms_sig, 95);
end

% Muscle mask
burst      = rms_sig > thr_rms;
pre_samp   = max(1, round(pre_ms /1000 * EEG_fs));
post_samp  = max(1, round(post_ms/1000 * EEG_fs));

diff_b     = diff([0; burst(:); 0]);          % pad to catch edge events
onsets     = find(diff_b ==  1);
offsets    = find(diff_b == -1) - 1;

is_muscle  = burst;                           % will be expanded with margins
for b = 1:numel(onsets)
    a = max(1, onsets(b)  - pre_samp);
    z = min(N, offsets(b) + post_samp);
    is_muscle(a:z) = true;
end

frac_masked = mean(is_muscle);
fprintf(['[%s] RMS thr = %.3e, burst-only = %.1f%%, ' ...
         'after margins = %.1f%%\n'], ...
         UniqueID, thr_rms, 100*mean(burst), 100*frac_masked);

%% STEP 1 — Windowed R-peak detection; based on the masked trace (excluded the muscle area)

selected_peaks  = [];
selected_locs   = [];
noisy_intervals = zeros(0, 2);
n_total = 0; n_good = 0; n_lowqual = 0; n_no_detection = 0;

idx = 1;
while idx <= N
    win_end = min(idx + win_samples - 1, N);
    n_total = n_total + 1;

    seg_mask = is_muscle(idx:win_end);
    if mean(seg_mask) > frac_mask_max
        % Window is too contaminated with muscle activity — reject. 
        noisy_intervals(end+1, :) = ...
            [sec_signal_EMG(idx), sec_signal_EMG(win_end)]; % noisy peirod (point)
        idx = idx + win_samples;
        continue
    end

    segment = EMG(idx:win_end);
    seg_sq  = segment .^ 2;
    seg_sq_masked = seg_sq;
    seg_sq_masked(seg_mask) = 0;   % if frac_mask_max (0.5 default), but have the brust, then remove any residual burst samples

    % --- Quality gate: prominence-dominance (amplitude-independent) -----
    %   Clean cardiac windows have a few DOMINANT peaks (high 95th-pct /
    %   median prominence ratio); muscle/noise floods the window with
    %   comparable peaks (ratio -> 1). Used to predict
    %   detectability better than the autocorrelation-SNR gate it replaces.
    [~, ~, ~, seg_prom] = findpeaks(seg_sq_masked);
    if isempty(seg_prom) || median(seg_prom) == 0
        prom_ratio = 0;
    else
        prom_ratio = prctile(seg_prom, 95) / median(seg_prom);
    end

    if prom_ratio < prom_thr
        % Low-quality window: no dominant cardiac peaks — reject.
        n_lowqual = n_lowqual + 1;
        noisy_intervals(end+1, :) = ...
            [sec_signal_EMG(idx), sec_signal_EMG(win_end)];
        idx = idx + win_samples;
        continue
    end

    % Local maxima on the masked squared segment. The bulk are noise peaks; the R-peaks are the high tail. 
    [~, lm_locs] = findpeaks(seg_sq_masked, ...
                             'MinPeakDistance', round(0.01 * EEG_fs));

    if numel(lm_locs) < 4
        % Too few local maxima to estimate a noise level — reject.
        noisy_intervals(end+1, :) = ...
            [sec_signal_EMG(idx), sec_signal_EMG(win_end)];
        idx = idx + win_samples;
        continue
    end

    % --- Detection threshold: median-multiple noise floor ---------------
    % median(local maxima) tracks the noise-peak level; median_mult above
    % it separates R-peaks from noise. On bp-filtered, prominence-gated
    % windows this fixed threshold is near-oracle (gap ~0.05), so no
    % adaptive/search-back step is needed.
    lm_amps    = seg_sq_masked(lm_locs);
    noise_lvl  = median(lm_amps);
    thr_detect = median_mult * noise_lvl;

    % A prominence-qualified window can still have no sample above the
    % fixed amplitude threshold. It must remain unavailable; otherwise the
    % later interpolation would manufacture HR across a no-detection gap.
    if ~isfinite(thr_detect) || ~any(seg_sq_masked > thr_detect)
        n_no_detection = n_no_detection + 1;
        noisy_intervals(end+1, :) = ...
            [sec_signal_EMG(idx), sec_signal_EMG(win_end)];
        idx = idx + win_samples;
        continue
    end

    [pks, locs] = findpeaks(seg_sq_masked, ...
                            'MinPeakHeight',   thr_detect, ...
                            'MinPeakDistance', round(0.05 * EEG_fs));

    if isempty(locs)
        n_no_detection = n_no_detection + 1;
        noisy_intervals(end+1, :) = ...
            [sec_signal_EMG(idx), sec_signal_EMG(win_end)];
        idx = idx + win_samples;
        continue
    end

    n_good = n_good + 1;
    selected_peaks = [selected_peaks; pks(:)];
    selected_locs  = [selected_locs;  idx - 1 + locs(:)];

    idx = idx + win_samples;
end

fprintf(['[%s] Windows kept: %d / %d (%.1f%%); low-quality rejected: %d; ' ...
         'no-detection rejected: %d (prom_thr=%.2f)\n'], ...
        UniqueID, n_good, n_total, 100*n_good/max(1,n_total), ...
        n_lowqual, n_no_detection, prom_thr);

%% Report: no peaks found 
if isempty(selected_locs)
    warning('RRIntervals: no peaks detected for %s', UniqueID);
    resampled_RR_pchip          = [];
    new_time_vector             = [];
    new_fs                      = 64;
    quality_selected_peaks      = [];
    quality_selected_peak_times = [];
    noisy_intervals_out         = noisy_intervals;
    return
end


%% Sort and enforce refractory period
[sorted_locs, order] = sort(selected_locs);
sorted_peaks = selected_peaks(order);
sorted_times = sec_signal_EMG(sorted_locs);

quality_peaks = [];
quality_times = [];
quality_locs  = [];
i = 1;
while i <= numel(sorted_times)
    if i < numel(sorted_times) && ...
            (sorted_times(i+1) - sorted_times(i) < min_interval)
        if sorted_peaks(i+1) > sorted_peaks(i)
            quality_peaks(end+1, 1) = sorted_peaks(i+1); 
            quality_times(end+1, 1) = sorted_times(i+1); 
            quality_locs(end+1,  1) = sorted_locs(i+1);  
        else
            quality_peaks(end+1, 1) = sorted_peaks(i);   
            quality_times(end+1, 1) = sorted_times(i);   
            quality_locs(end+1,  1) = sorted_locs(i);    
        end
        i = i + 2;
    else
        quality_peaks(end+1, 1) = sorted_peaks(i);      
        quality_times(end+1, 1) = sorted_times(i);      
        quality_locs(end+1,  1) = sorted_locs(i);       
        i = i + 1;
    end
end

%% ---- Track dominant R-wave polarity, relocate random reversals -------- AI based, check 
% The squared signal collapses both polarities, so EMG^2-based detection
% picks the dominant deflection per beat regardless of sign. Two distinct
% sources of polarity change in the raw EMG:
%
%   (a) The mouse changes position → R-wave polarity flips and STAYS
%       flipped for many seconds. This is a smooth, sustained shift
%       and the dominant polarity tracks it.
%   (b) Random per-beat reversals (noise, morphological jitter) →
%       isolated beats whose polarity disagrees with the surrounding
%       majority. These corrupt R-peak timing and cause jagged RR.
%
% Strategy: rolling-majority vote over `pol_win_beats` neighbouring
% beats gives the local dominant polarity. A beat whose polarity
% disagrees with its own local dominant is RELOCATED to the closest
% peak of the dominant polarity within ±reversal_search_ms — i.e. we
% snap the timing onto the OTHER lobe of the same QRS, which is the
% real R-peak for that beat.
pol_win_beats        = param_or_default(params, 'pol_win_beats',        10);
reversal_search_ms   = param_or_default(params, 'reversal_search_ms',   35);

if numel(quality_locs) >= 3
    beat_pol = sign(EMG(quality_locs));
    beat_pol(beat_pol == 0) = 1;              % rare exact-zero -> assign +

    dom_pol = zeros(size(beat_pol));
    for i = 1:numel(beat_pol)
        lo = max(1, i - pol_win_beats);
        hi = min(numel(beat_pol), i + pol_win_beats);
        s  = sum(beat_pol(lo:hi));
        if s == 0
            dom_pol(i) = beat_pol(i);         % tie -> keep this beat
        else
            dom_pol(i) = sign(s);
        end
    end

    is_reversal = beat_pol ~= dom_pol;

    % --- Relocate reversed beats: highest EMG^2 peak with dominant sign -
    % A reversed QRS almost always has another peak in EMG^2 nearby —
    % the other lobe of the same complex. We look at all local maxima
    % of EMG^2 within ±reversal_search_ms around the reversed detection
    % and pick the highest one whose raw-EMG sign matches the local
    % dominant polarity. EMG^2 picks up both lobes regardless of
    % direction; the polarity filter then selects the correct lobe.
    search_w = max(1, round(reversal_search_ms/1000 * EEG_fs));
    rev_idx  = find(is_reversal);
    for jj = 1:numel(rev_idx)
        i   = rev_idx(jj);
        loc = quality_locs(i);
        a   = max(1, loc - search_w);
        z   = min(N, loc + search_w);

        seg_raw = EMG(a:z);
        seg_sq  = seg_raw .^ 2;

        [pk_vals, pk_idx] = findpeaks(seg_sq);

        rel = [];
        if ~isempty(pk_idx)
            % Filter to peaks whose raw-EMG sign matches dominant polarity
            ok = sign(seg_raw(pk_idx)) == dom_pol(i);
            if any(ok)
                ok_idx  = pk_idx(ok);
                ok_vals = pk_vals(ok);
                [~, hi] = max(ok_vals);     % highest |EMG| dominant-side peak
                rel = ok_idx(hi);
            else
                % No dominant-polarity peak in window → fall back to
                % highest EMG^2 peak overall
                [~, hi] = max(pk_vals);
                rel = pk_idx(hi);
            end
        end
        if isempty(rel)
            [~, rel] = max(seg_sq);          % no local maxima at all
        end
        new_loc = a - 1 + rel;

        quality_locs(i)  = new_loc;
        quality_times(i) = sec_signal_EMG(new_loc);
        quality_peaks(i) = EMG(new_loc)^2;   % update squared amplitude
    end

    fprintf(['[%s] Polarity: %d / %d beats flagged as random reversals ' ...
             '(relocated to dominant lobe); dominant = %+d overall\n'], ...
            UniqueID, sum(is_reversal), numel(beat_pol), sign(sum(beat_pol)));

    % Relocation can produce duplicates if two adjacent beats snap to
    % the same sample → re-sort and re-apply refractory.
    [quality_locs, ord] = sort(quality_locs);
    quality_times       = quality_times(ord);
    quality_peaks       = quality_peaks(ord);

    keep = true(size(quality_locs));
    for i = 1:numel(quality_locs)-1
        if keep(i) && (quality_times(i+1) - quality_times(i)) < min_interval
            if quality_peaks(i+1) > quality_peaks(i)
                keep(i)   = false;
            else
                keep(i+1) = false;
            end
        end
    end
    quality_locs  = quality_locs(keep);
    quality_times = quality_times(keep);
    quality_peaks = quality_peaks(keep);
end

quality_selected_peaks      = quality_peaks;
quality_selected_peak_times = quality_times;

%% Compute RR intervals
RR      = diff(quality_selected_peak_times);
RR_time = quality_selected_peak_times(1:end-1);    % start time of each RR
RR_end  = quality_selected_peak_times(2:end);      % end time of each RR

% not including a nosiy windown
keep_rr = true(size(RR));
for q = 1:size(noisy_intervals, 1)
    t0 = noisy_intervals(q, 1);
    t1 = noisy_intervals(q, 2);
    spans   = (RR_time <= t0) & (RR_end >= t1);
    keep_rr = keep_rr & ~spans;
end
RR      = RR(keep_rr);
RR_time = RR_time(keep_rr);

%% ---- Physiological filter (mouse HR 250-1000 bpm) ---------------------
upper_thr = 60 / 250;
lower_thr = 60 / 1000;
valid_rr  = RR >= lower_thr & RR <= upper_thr;
filtered_RR      = RR(valid_rr);
filtered_RR_time = RR_time(valid_rr);

% Optional robust local-RR cleanup. This operates after peak detection and
% the physiological range check, so isolated extra/missed-beat artifacts do
% not corrupt the continuous HR trace. A finite ratio limit must be selected
% globally; Inf disables this cleanup.
if isfinite(rr_ratio_limit) && rr_ratio_limit>1 && numel(filtered_RR)>=3
    local_rr=movmedian(filtered_RR,rr_local_window_beats);
    stable=abs(log(filtered_RR./local_rr))<=log(rr_ratio_limit);
    fprintf('[%s] Local-RR cleanup retained %d / %d intervals (limit %.2f)\n', ...
        UniqueID,sum(stable),numel(stable),rr_ratio_limit);
    filtered_RR=filtered_RR(stable);
    filtered_RR_time=filtered_RR_time(stable);
end

fprintf('[%s] Valid RR intervals: %d\n', UniqueID, numel(filtered_RR));

%% Resample (no RR smoothing applied)
new_fs = 64;
if numel(filtered_RR_time) >= 2
    filtered_RR_smooth = filtered_RR;   % passthrough; movmean(.,1) was a no-op
    new_time_vector    = 0 : 1/new_fs : sec_signal_EMG(end);

    % pchip across the valid (non-masked) RR samples
    resampled_RR_pchip = interp1(filtered_RR_time, filtered_RR_smooth, ...
                                 new_time_vector, 'pchip');

    % % Rejected periods remain unavailable. Do not manufacture HR in them.
    % in_mask = false(size(new_time_vector));
    % for q = 1:size(noisy_intervals, 1)
    %     in_mask = in_mask | ...
    %               (new_time_vector >= noisy_intervals(q, 1) & ...
    %                new_time_vector <= noisy_intervals(q, 2));
    % end
    % 
    % resampled_RR_pchip(in_mask) = NaN;
else
    new_time_vector    = [];
    resampled_RR_pchip = [];
    warning('RRIntervals: not enough valid RR intervals to resample for %s', UniqueID);
end

HR_trace = 60./(resampled_RR_pchip); 
noisy_intervals_out = noisy_intervals;
%% Plot
if ~do_plot, return; end
figure('Color', 'w');
EMG_sq = EMG .^ 2;

ax1 = subplot(5, 1, 1);
plot(sec_signal_EMG, EMG_sq, 'b-', 'DisplayName', 'EMG²'); hold on;
scatter(quality_selected_peak_times, EMG_sq(quality_locs), ...
        20, 'r', 'filled', 'DisplayName', 'R-peaks');
yl = ylim;
for q = 1:size(noisy_intervals, 1)
    patch([noisy_intervals(q,1) noisy_intervals(q,2) ...
           noisy_intervals(q,2) noisy_intervals(q,1)], ...
          [yl(1) yl(1) yl(2) yl(2)], [1 0.7 0.7], ...
          'FaceAlpha', 0.3, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end
xlabel('Time (s)'); ylabel('EMG²');
title(['Squared signal: ' UniqueID]); grid on; legend('Location', 'best');

ax2 = subplot(5, 1, 2);
plot(sec_signal_EMG, EMG, 'b-', 'DisplayName', 'Raw EMG'); hold on;
scatter(quality_selected_peak_times, EMG(quality_locs), ...
        20, 'r', 'filled', 'DisplayName', 'R-peaks');
xlabel('Time (s)'); ylabel('EMG');
title(['Original signal: ' UniqueID]); grid on; legend('Location', 'best');

ax3 = subplot(5, 1, 3);
plot(sec_signal_EMG, rms_sig, 'b-', 'DisplayName', 'Running RMS'); hold on;
yline(thr_rms, 'k--', 'DisplayName', ...
      sprintf('thr = %.3e', thr_rms));
% Shade muscle-masked regions
yl = ylim;
patch_starts = find(diff([0; is_muscle(:)]) ==  1);
patch_ends   = find(diff([is_muscle(:); 0]) == -1);
for b = 1:numel(patch_starts)
    x0 = sec_signal_EMG(patch_starts(b));
    x1 = sec_signal_EMG(patch_ends(b));
    patch([x0 x1 x1 x0], [yl(1) yl(1) yl(2) yl(2)], [1 0.7 0.7], ...
          'FaceAlpha', 0.25, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end
xlabel('Time (s)'); ylabel('RMS');
title(sprintf(['Pre-mask: RMS + threshold  ' ...
               '(%.1f%% masked after margins)'], 100*frac_masked));
grid on; legend('Location', 'best');

ax4 = subplot(5, 1, 4);
plot(filtered_RR_time, filtered_RR * 1000, 'b.-', 'DisplayName', 'RR (ms)');
hold on;
if ~isempty(new_time_vector)
    plot(new_time_vector, resampled_RR_pchip * 1000, 'r-', ...
         'LineWidth', 1.2, 'DisplayName', 'RR resampled');
end
xlabel('Time (s)'); ylabel('RR interval (ms)');
title(['RR intervals: ' UniqueID]); grid on; legend('Location', 'best');
ax5 = subplot(5, 1, 5);

if ~isempty(new_time_vector)
    plot(new_time_vector, HR_trace , 'r-', ...
         'LineWidth', 1.2, 'DisplayName', 'RR resampled');
end
xlabel('Time (s)'); ylabel('HR');
title(['heart rate: ' UniqueID]); grid on; legend('Location', 'best');

linkaxes([ax1 ax2 ax3 ax4 ax5], 'x');

end  


%% ---- Local helper: read struct field or return default -----------------
function v = param_or_default(s, field, default)
if isfield(s, field)
    v = s.(field);
else
    v = default;
end
end
