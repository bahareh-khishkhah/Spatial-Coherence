function test_synthetic()
% Smoke test only: this synthesizes data to exercise the code path.
% Synthetic observations must NEVER be reported as the supplied CSV results.
root=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'matlab'));
rng(7,'twister');
M=256; N=1207; fs=50e6;
t=(0:N-1)/fs;
X=zeros(M,N);
for i=1:M
    delay=(1.5e-6 + 0.001e-6*abs(i-128));
    X(i,:)=exp(-((t-delay)/(0.7e-6)).^2).*sin(2*pi*0.8e6*(t-delay))+0.015*randn(1,N);
end
p=fullfile(tempdir,'pa_synthetic_for_unit_test.csv');
writematrix(X,p);
R=run_analysis(p,fullfile(tempdir,'pa_synthetic_test_results'));
assert(isequal(size(R.zero_lag_corr),[256 256]));
assert(max(abs(R.zero_lag_corr(:)))<=1+1e-9);
assert(all(abs(diag(R.zero_lag_corr)-1)<1e-12));
assert(isequal(size(R.band_similarity),[256 256 3]));
assert(all(isfinite(R.band_similarity(:))));
assert(R.uniform_relative_error(end)==0);
assert(R.greedy_relative_error(end)==0);
assert(all(R.uniform_relative_error(1:3)>=0));
assert(numel(R.coherence_span_sensors)==3);
disp('PASS: synthetic smoke test. Do not use synthetic results in paper.');
end
