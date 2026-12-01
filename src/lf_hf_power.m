function R = lf_hf_power()
%LF_HF_POWER EMG-derived HR spectra in uninterrupted NREM and REM bouts.
C = manuscript_config();
win_s = 20; df = 0.005; max_gap_s = 1;
LF = [0.152 1.24]; HF = [1.24 3];
states = ["NREM", "REM"]; codes = [2 3];
spectra = cell(0,1); bands = cell(0,1);
for i = 1:numel(C.analysis_ids)
    P = load_emg_recording(C.analysis_ids{i});
    fs = P.fs;
    hr = fillmissing(P.hr, 'linear', 'SamplePoints', P.t, ...
        'MaxGap', max_gap_s + 1/fs, 'EndValues', 'none');
    for s = 1:2
        periods = state_bouts(P.hyp, codes(s));
        periods = periods(periods(:,2)-periods(:,1) >= win_s, :);
        coverage = arrayfun(@(k) mean(isfinite(P.hr_raw( ...
            P.t >= periods(k,1) & P.t < periods(k,2)))), ...
            (1:size(periods,1))');
        outliers = emg_rr_outlier_fraction(P.peak_times, periods, C);
        periods = periods(coverage >= 0.70 & ...
            outliers <= C.max_rr_outlier_fraction, :);
        periods = periods(emg_analysable_bouts(hr, fs, periods, win_s), :);
        [f, psd, n_windows, seconds] = welch_psd_periods( ...
            hr, fs, periods, win_s, round(fs/df));
        keep = f >= 0.1 & f <= 3.2;
        spectra{end+1,1} = table( ...
            repmat(string(P.id), nnz(keep), 1), ...
            repmat(states(s), nnz(keep), 1), f(keep), psd(keep), ...
            'VariableNames', {'mouse','state','freq','psd'}); %#ok<AGROW>
        bands{end+1,1} = table(string(P.id), states(s), ...
            integrate_band(f, psd, LF), integrate_band(f, psd, HF), ...
            n_windows, seconds, size(periods,1), ...
            'VariableNames', {'mouse','state','LF','HF', ...
            'n_windows','seconds','n_bouts'}); %#ok<AGROW>
    end
end
R = struct('spectra', vertcat(spectra{:}), ...
    'bands', vertcat(bands{:}), 'LF', LF, 'HF', HF, ...
    'window_s', win_s, 'frequency_grid_hz', df);
writetable(R.spectra, fullfile(C.result_dir, 'lf_hf_spectra.csv'));
writetable(R.bands, fullfile(C.result_dir, 'lf_hf_band_power.csv'));
end

function periods = state_bouts(hyp, code)
inside = hyp(:) == code;
d = diff([false; inside; false]);
on = find(d == 1); off = find(d == -1) - 1;
periods = [on - 1, off];
end

function value = integrate_band(f, psd, limits)
if all(~isfinite(psd)), value = NaN; return; end
grid = unique([limits(1); f(f > limits(1) & f < limits(2)); limits(2)]);
value = trapz(grid, interp1(f, psd, grid, 'linear'));
end
