function test_reference_values()
%TEST_REFERENCE_VALUES Reproduce stored reference metrics from uploaded CSV.
%  Run after copying sensor_data_Linear_Top.csv into data/.
%  Requires MATLAB R2019b+, no Signal Processing Toolbox.
root=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'matlab'));
A=fullfile(root,'data','sensor_data_Linear_Top.csv');
R=run_analysis(A,fullfile(root,'results','matlab_verification'));
expected=readtable(fullfile(root,'tests','reference_expectations.csv'));
for k=1:height(expected)
    name=expected.Metric{k};
    switch name
        case 'median_centroid_MHz'
            got=median(R.freq_centroid_MHz);
        case 'median_bandwidth_MHz'
            got=median(R.bandwidth_MHz);
        case 'first_crossing_low_sensors'
            got=R.coherence_span_sensors(1);
        case 'first_crossing_mid_sensors'
            got=R.coherence_span_sensors(2);
        case 'first_crossing_high_sensors'
            got=R.coherence_span_sensors(3);
        case 'low_power_fraction'
            got=R.band_energy_fraction(1);
        case 'mid_power_fraction'
            got=R.band_energy_fraction(2);
        case 'high_power_fraction'
            got=R.band_energy_fraction(3);
        case 'uniform_K64_heldout'
            got=R.uniform_relative_error(R.K==64);
        case 'greedy_K64_heldout'
            got=R.greedy_relative_error(R.K==64);
        case 'random_K64_mean_heldout'
            got=R.random_mean_relative_error(R.K==64);
        otherwise
            error('Unknown expectation %s',name)
    end
    assert(abs(got-expected.Expected(k))<=expected.Tolerance(k), ...
        'Mismatch %s: got %.9f expected %.9f +/- %.9f', ...
        name,got,expected.Expected(k),expected.Tolerance(k));
end
fprintf('PASS: %d quantitative MATLAB checks against independent Python results.\n',height(expected));
end
