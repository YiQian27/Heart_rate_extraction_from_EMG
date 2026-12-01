function y = preprocess_emg(method, x, fs)
% PREPROCESS_EMG  Single global filter for EMG before R-peak detection.
%
%   y = preprocess_emg(method, x, fs)
%
%   method:
%     'raw'              - passthrough (no filtering)
%     'bp_<lo>_<hi>'     - zero-phase Butterworth band-pass, e.g. 'bp_10_200'
%     'bw_<n>_<lo>_<hi>' - Butterworth band-pass of design order <n>, e.g.
%                          'bw_4_10_200' (identical to 'bp_10_200')
%     'cb2_<n>_<db>_<lo>_<hi>'
%                        - Chebyshev-II band-pass, design order <n>, stopband
%                          attenuation <db>, e.g. 'cb2_4_40_10_200' (identical
%                          to 'cheby2')
%     'highpass'         - zero-phase 10 Hz Butterworth high-pass
%     'cheby2'           - zero-phase Chebyshev-II band-pass 10-200 Hz (40 dB)
%     'notch'            - zero-phase 50 Hz IIR notch (European mains)
%     'savgol'           - Savitzky-Golay smoothing (order 3)
%     'movavg'           - short moving-average smoother
%     'kalman'           - local-level RTS Kalman smoother
%     'swt_<wname>'      - stationary-wavelet soft-threshold denoise, e.g.
%                          'swt_db4', 'swt_sym5', 'swt_coif3', 'swt_bior3.5'
%     'swtd_<wname>'     - as swt_, but the level-4 approximation is dropped,
%                          leaving only the thresholded detail bands
%     'submean_<ms>'     - subtract a running mean of <ms> ms (baseline removal)
%     'submed_<ms>'      - subtract a running median of <ms> ms
%     'morph_<ms>'       - subtract the morphological baseline (opening+closing)/2
%     'tkeo' / 'tkeoa'   - Teager-Kaiser energy, raw / sqrt of positive part
%     'deriv' / 'deriv2' - central first / second difference (sharpness)
%     'a>b'              - chain: apply a, then b (e.g. 'swt_bior3.5>submean_50')
%     'emd'              - EMD reconstruction (drop IMF1 noise + residual trend)
%
%   <n> is the order handed to butter/cheby2; for a band-pass MATLAB returns a
%   filter of twice that order. 'bw_'/'cb2_' exist so the band edges, order and
%   stopband can be swept; the unparameterised 'bp_'/'cheby2' names are kept so
%   earlier caches stay valid.
%
%   Linear filters are zero-phase (filtfilt) so R-peak timing is not shifted.
%   The high cut is clamped just below Nyquist so the same call is safe across
%   recordings with different fs (e.g. 610 vs 1017 Hz). swt/emd are intended to
%   be applied per padded detection window during method benchmarking,
%   not to a whole 24-h recording.

x = x(:);
ny = fs / 2;

% --- chain: 'a>b>c' applies a, then b, then c -------------------------
if contains(method, '>')
    parts = strsplit(method, '>');
    y = x;
    for q = 1:numel(parts)
        y = preprocess_emg(strtrim(parts{q}), y, fs);
    end
    return
end

% --- baseline removal: subtract a running mean / median ---------------
% submean_<ms> / submed_<ms>. Intended to follow a method that leaves a slow
% component behind (swt_* keeps its level-4 approximation untouched), because
% that wander inflates median(local maxima), which is what the detection
% threshold is scaled from.
tok = regexp(method, '^submean_(\d+)$', 'tokens', 'once');
if ~isempty(tok)
    w = max(3, round(str2double(tok{1})/1000 * fs));
    y = x - movmean(x, w); return
end
tok = regexp(method, '^submed_(\d+)$', 'tokens', 'once');
if ~isempty(tok)
    w = max(3, round(str2double(tok{1})/1000 * fs));
    y = x - movmedian(x, w); return
end

% --- sharpness operators: emphasise fast, peaked events ---------------
% Intended to follow baseline removal. The detector thresholds on
% median(local maxima) of the SQUARED signal, so anything that raises the
% QRS above the surrounding EMG in that statistic helps.
switch lower(method)
    case 'tkeo'
        % Teager-Kaiser energy: psi[n] = x[n]^2 - x[n-1]*x[n+1]. Responds to
        % amplitude AND instantaneous frequency, so a sharp spike scores far
        % above a smooth bump of equal height.
        y = zeros(size(x));
        y(2:end-1) = x(2:end-1).^2 - x(1:end-2).*x(3:end);
        y(1) = y(2); y(end) = y(end-1);
        return
    case 'tkeoa'
        % Amplitude-scaled TKEO: sqrt of the positive part, so the detector's
        % own squaring step does not take the signal to a fourth power.
        y = zeros(size(x));
        y(2:end-1) = x(2:end-1).^2 - x(1:end-2).*x(3:end);
        y(1) = y(2); y(end) = y(end-1);
        y = sqrt(max(y, 0));
        return
    case 'deriv'
        y = zeros(size(x));
        y(2:end-1) = (x(3:end) - x(1:end-2)) / 2;   % central difference
        y(1) = y(2); y(end) = y(end-1);
        return
    case 'deriv2'
        y = zeros(size(x));
        y(2:end-1) = x(3:end) - 2*x(2:end-1) + x(1:end-2);
        y(1) = y(2); y(end) = y(end-1);
        return
end

% --- morphological baseline: subtract (opening + closing)/2 ------------
% A baseline estimator that accommodates peaks of either polarity.
tok = regexp(method, '^morph_(\d+)$', 'tokens', 'once');
if ~isempty(tok)
    w = max(3, round(str2double(tok{1})/1000 * fs));
    opening = movmax(movmin(x, w), w);
    closing = movmin(movmax(x, w), w);
    y = x - 0.5*(opening + closing); return
end

if isempty(method) || strcmpi(method, 'raw')
    y = x; return
end

% --- linear band-pass: bp_<lo>_<hi> -----------------------------------
tok = regexp(method, '^bp_(\d+)_(\d+)$', 'tokens', 'once');
if ~isempty(tok)
    lo = str2double(tok{1});
    hi = min(str2double(tok{2}), floor(0.98*ny));
    if lo >= hi, error('preprocess_emg:band','Invalid band for fs=%g',fs); end
    [b, a] = butter(4, [lo hi]/ny, 'bandpass');
    y = filtfilt(b, a, x); return
end

% --- parameterised Butterworth: bw_<order>_<lo>_<hi> -------------------
tok = regexp(method, '^bw_(\d+)_(\d+)_(\d+)$', 'tokens', 'once');
if ~isempty(tok)
    n  = str2double(tok{1});
    lo = str2double(tok{2});
    hi = min(str2double(tok{3}), floor(0.98*ny));
    if lo >= hi, error('preprocess_emg:band','Invalid band for fs=%g',fs); end
    [b, a] = butter(n, [lo hi]/ny, 'bandpass');
    y = filtfilt(b, a, x); return
end

% --- parameterised Chebyshev-II: cb2_<order>_<stopdb>_<lo>_<hi> --------
tok = regexp(method, '^cb2_(\d+)_(\d+)_(\d+)_(\d+)$', 'tokens', 'once');
if ~isempty(tok)
    n  = str2double(tok{1});
    db = str2double(tok{2});
    lo = str2double(tok{3});
    hi = min(str2double(tok{4}), floor(0.98*ny));
    if lo >= hi, error('preprocess_emg:band','Invalid band for fs=%g',fs); end
    [b, a] = cheby2(n, db, [lo hi]/ny, 'bandpass');
    y = filtfilt(b, a, x); return
end

switch lower(method)
    case 'highpass'
        [b, a] = butter(4, 10/ny, 'high');
        y = filtfilt(b, a, x);

    case 'cheby2'
        hi = min(200, floor(0.98*ny));
        [b, a] = cheby2(4, 40, [10 hi]/ny, 'bandpass');
        y = filtfilt(b, a, x);

    case 'notch'
        % 50 Hz: these recordings are European mains. Changed from 60 Hz on
        % 2026-10-06 -- the spectra show a deep narrow trough at 50 Hz (already
        % notched at acquisition) and no 60 Hz line peak, so the previous value
        % was attenuating a band that carries no interference.
        f0 = min(50, 0.9*ny);
        [b, a] = iirnotch(f0/ny, (f0/ny)/35);    % Q ~ 35
        y = filtfilt(b, a, x);

    case 'savgol'
        fl = 2*round(0.005*fs) + 1;              % odd frame, ~10 ms
        fl = max(fl, 5);
        y = sgolayfilt(x, 3, fl);

    case 'movavg'
        w = max(3, round(0.003*fs));             % ~3 ms
        y = movmean(x, w);

    case 'kalman'
        y = kalman_smooth(x);

    otherwise
        sw = regexp(lower(method), '^swtd_(.+)$', 'tokens', 'once');
        if ~isempty(sw)
            y = swt_denoise(x, sw{1}, true); return   % drop the approximation
        end
        sw = regexp(lower(method), '^swt_(.+)$', 'tokens', 'once');
        if ~isempty(sw)
            y = swt_denoise(x, sw{1});
        elseif strcmpi(method, 'emd')
            y = emd_reconstruct(x);
        else
            error('preprocess_emg:method', 'Unrecognized method ''%s''', method);
        end
end
end

% ---- local-level (random-walk) RTS Kalman smoother --------------------
function y = kalman_smooth(x)
n  = numel(x);
R  = var(diff(x))/2 + eps;     % measurement noise ~ high-freq variance
Q  = R/50;                     % process noise (smoothing strength)
xf = zeros(n,1); Pf = zeros(n,1);
xp = x(1); Pp = var(x) + eps;
for t = 1:n
    K     = Pp/(Pp+R);
    xf(t) = xp + K*(x(t)-xp);
    Pf(t) = (1-K)*Pp;
    xp    = xf(t);
    Pp    = Pf(t) + Q;
end
y = xf;                        % RTS backward pass
for t = n-1:-1:1
    C    = Pf(t)/(Pf(t)+Q);
    y(t) = xf(t) + C*(y(t+1)-xf(t));
end
y = y(:);
end

% ---- stationary wavelet soft-threshold denoise ------------------------
function y = swt_denoise(x, wname, drop_approx)
if nargin < 3, drop_approx = false; end
n0 = numel(x);
L  = 4;                                   % decomposition level
m  = 2^L;
pad = ceil(n0/m)*m - n0;                  % SWT needs length divisible by 2^L
xp = [x; flipud(x(max(1,end-pad+1):end))];
xp = xp(1:n0+pad);
[swc] = swt(xp, L, wname);                % (L+1) x N: details 1..L, approx
sigma = median(abs(swc(1,:))) / 0.6745;   % noise from finest detail
thr   = sigma * sqrt(2*log(numel(xp)));   % universal threshold
for k = 1:L                               % soft-threshold detail rows
    d = swc(k,:);
    swc(k,:) = sign(d) .* max(abs(d)-thr, 0);
end
if drop_approx
    swc(L+1,:) = 0;                       % detail bands only: no slow component
end
yp = iswt(swc, wname);
y  = yp(1:n0).';
y  = y(:);
end

% ---- EMD: drop IMF1 (HF noise) and the residual trend -----------------
function y = emd_reconstruct(x)
[imf, residual] = emd(x, 'MaxNumIMF', 8, 'Display', 0); %#ok<ASGLU>
if size(imf,2) <= 1
    y = x;                                % nothing to recombine
else
    y = sum(imf(:,2:end), 2);             % exclude IMF1; residual excluded
end
y = y(:);
end
