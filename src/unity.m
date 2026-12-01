function U = unity(A)
% Standardize each signal column using its mean and sample standard deviation.
U=(A-mean(A,'omitnan'))./std(A,0,1,'omitnan');
end
