function R = vlf_infraslow_sigma()
%VLF_INFRASLOW_SIGMA VLF HR power and infraslow HR--sigma coupling from EMG.
C = manuscript_config();
df = 0.002; min_bout_s = 120; max_gap_s = 1;
vlf_band = [0.01 0.152]; iso_band = [0.01 0.02];
f_vlf = (0.004:df:0.2)'; f_iso = (0.004:df:0.1)';
f_band = (iso_band(1):df:iso_band(2))';
spectra = cell(0,1); bands = cell(0,1); support = cell(0,1);
iso_spectra = cell(0,1); iso_bouts = cell(0,1);
for i = 1:numel(C.analysis_ids)
    P = load_emg_recording(C.analysis_ids{i});
    fs = P.fs; t = P.t;
    hr = fillmissing(P.hr, 'linear', 'SamplePoints', t, ...
        'MaxGap', max_gap_s + 1/fs, 'EndValues', 'none');
    periods = nrem_ma_bouts(P.hyp, C.ma_max_s);
    periods = periods(periods(:,2)-periods(:,1) >= min_bout_s, :);
    coverage = arrayfun(@(k) mean(isfinite(P.hr_raw( ...
        t >= periods(k,1) & t < periods(k,2)))), ...
        (1:size(periods,1))');
    outliers = emg_rr_outlier_fraction(P.peak_times, periods, C);
    periods = periods(coverage >= 0.70 & ...
        outliers <= C.max_rr_outlier_fraction, :);
    periods = periods(emg_analysable_bouts(hr, fs, periods, min_bout_s), :);
    window = @(f) max(min_bout_s, round(2./f*fs)/fs);

    hr = detrend_bouts(hr, fs, periods);
    [vlf_psd, n_windows, seconds] = adaptive_welch( ...
        hr, fs, periods, f_vlf, window(f_vlf), df);
    spectra{end+1,1} = table( ...
        repmat(string(P.id), numel(f_vlf), 1), f_vlf, vlf_psd, ...
        'VariableNames', {'mouse','freq','psd'}); %#ok<AGROW>
    bands{end+1,1} = table(string(P.id), ...
        integrate_band(f_vlf, vlf_psd, vlf_band), seconds, ...
        size(periods,1), 'VariableNames', ...
        {'mouse','VLF','seconds','n_bouts'}); %#ok<AGROW>
    support{end+1,1} = table( ...
        repmat(string(P.id), numel(f_vlf), 1), f_vlf, n_windows, ...
        'VariableNames', {'mouse','freq','n_windows'}); %#ok<AGROW>

    [sigma_t, sigma_power] = sigma_power_trace(P.file);
    sigma = interp1(sigma_t, sigma_power, t, 'linear', NaN);
    sigma(~isfinite(hr)) = NaN;
    sigma = detrend_bouts(sigma, fs, periods);
    [hr_psd, ~] = adaptive_welch(hr, fs, periods, ...
        f_iso, window(f_iso), df);
    [sigma_psd, ~] = adaptive_welch(sigma, fs, periods, ...
        f_iso, window(f_iso), df);
    for pair = {"HR", hr_psd; "sigma", sigma_psd}'
        iso_spectra{end+1,1} = table( ...
            repmat(string(P.id), numel(f_iso), 1), ...
            repmat(pair{1}, numel(f_iso), 1), f_iso, pair{2}, ...
            'VariableNames', {'mouse','signal','freq','psd'}); %#ok<AGROW>
    end

    n = size(periods,1); values = nan(n,2);
    for b = 1:n
        [a, ~] = adaptive_welch(hr, fs, periods(b,:), ...
            f_band, window(f_band), df);
        [z, ~] = adaptive_welch(sigma, fs, periods(b,:), ...
            f_band, window(f_band), df);
        if all(isfinite(a)) && all(isfinite(z))
            values(b,:) = [trapz(f_band,a), trapz(f_band,z)];
        end
    end
    iso_bouts{end+1,1} = table( ...
        repmat(string(P.id), n, 1), periods(:,1), ...
        periods(:,2)-periods(:,1), all(isfinite(values),2), ...
        values(:,1), values(:,2), 'VariableNames', ...
        {'mouse','t0','duration_s','adequate','hr_iso_power','sigma_iso_power'}); %#ok<AGROW>
end
R.vlf_spectra = vertcat(spectra{:});
R.vlf_band_power = vertcat(bands{:});
R.vlf_support = vertcat(support{:});
R.infraslow_spectra = vertcat(iso_spectra{:});
R.infraslow_bouts = vertcat(iso_bouts{:});
R.within_mouse = within_mouse_association(R.infraslow_bouts, C.analysis_ids);
writetable(R.vlf_spectra, fullfile(C.result_dir, 'vlf_spectra.csv'));
writetable(R.vlf_band_power, fullfile(C.result_dir, 'vlf_band_power.csv'));
writetable(R.vlf_support, fullfile(C.result_dir, 'vlf_support.csv'));
writetable(R.infraslow_spectra, fullfile(C.result_dir, 'infraslow_spectra.csv'));
writetable(R.infraslow_bouts, fullfile(C.result_dir, 'infraslow_bouts.csv'));
writetable(R.within_mouse, fullfile(C.result_dir, 'infraslow_within_mouse.csv'));
end

function T = within_mouse_association(B, ids)
ids = string(ids(:));
rows = cell(numel(ids), 1);
for i = 1:numel(ids)
    b = B(B.mouse == ids(i) & B.adequate, :);
    x = log10(b.hr_iso_power); y = log10(b.sigma_iso_power);
    if numel(x) >= 3
        [r,p] = corr(x,y);
        slope = polyfit(x,y,1); slope = slope(1);
    else
        r = NaN; p = NaN; slope = NaN;
    end
    rows{i} = table(ids(i), numel(x), r, slope, p, ...
        'VariableNames', {'mouse','n_bouts','r','slope','p'});
end
T = vertcat(rows{:});
end

function x = detrend_bouts(x, fs, periods)
for b = 1:size(periods,1)
    ix = (floor(periods(b,1)*fs)+1: ...
        min(numel(x),floor(periods(b,2)*fs)))';
    good = ix(isfinite(x(ix)));
    if numel(good) <= 5, continue; end
    [coef,~,scale] = polyfit(good,x(good),5);
    x(good) = x(good) - polyval(coef,good,[],scale);
end
end

function [psd, n_windows, seconds] = adaptive_welch(x,fs,periods,f,win_s,df)
f = f(:); win_s = win_s(:);
psd = nan(size(f)); n_windows = zeros(size(f)); seconds = 0;
for w = unique(win_s)'
    [grid,p,n,sec] = welch_psd_periods(x,fs,periods,w, ...
        max(round(fs/df),round(w*fs)));
    ix = win_s == w;
    [~,nearest] = min(abs(grid-f(ix)'),[],1);
    psd(ix) = p(nearest); n_windows(ix) = n;
    if w == min(win_s), seconds = sec; end
end
end

function value = integrate_band(f,psd,limits)
if all(~isfinite(psd)), value = NaN; return; end
grid = unique([limits(1); f(f > limits(1) & f < limits(2)); limits(2)]);
value = trapz(grid, interp1(f,psd,grid,'linear'));
end
