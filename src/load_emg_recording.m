function P = load_emg_recording(id)
%LOAD_EMG_RECORDING EMG-derived HR and scoring on the 10 Hz HR time base.
C = manuscript_config();
idx = find(strcmp(C.all_ids, id), 1);
assert(~isempty(idx), 'emgHR:id', 'Unknown recording ID: %s', id);
E = get_emg_hr(id, false);
H = load(C.all_files{idx}, 'FullHypno');
t = E.time(:);
P = struct('id', id, 'file', C.all_files{idx}, 't', t, ...
    'fs', 1/median(diff(t)), 'hr', E.hr(:), 'hr_raw', E.hr(:), ...
    'peak_times', E.peak_times(:), 'hyp', double(H.FullHypno(:)));
end
