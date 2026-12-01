function periods = nrem_ma_bouts(hyp, ma_max_s)
%NREM_MA_BOUTS Consecutive NREM episodes with short wake bouts merged in.
hyp = hyp(:);
wake = hyp == 1;
d = diff([false; wake; false]);
on = find(d == 1); off = find(d == -1) - 1;
ma = false(size(hyp));
for k = 1:numel(on)
    if off(k) - on(k) + 1 < ma_max_s
        ma(on(k):off(k)) = true;
    end
end
inside = hyp == 2 | ma;
d = diff([false; inside; false]);
on = find(d == 1); off = find(d == -1) - 1;
periods = [on - 1, off];
end
