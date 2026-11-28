function results = run_all_tests(cfg)
%RUN_ALL_TESTS Run the core and extension test suites.
%
%   run_all_tests
%   run_all_tests(cfg)     % toolbox locations taken from cfg.paths
%
% setup adds the repository folders and initializes EEGLAB/FieldTrip when
% available. Tests whose dependency is missing are filtered, not failed, and
% are reported as unverified. test_demo runs the full synthetic demo once and
% then every extension on its derivatives.

repoRoot = fileparts(mfilename('fullpath'));
addpath(repoRoot);
if nargin < 1 || isempty(cfg)
    cfg = struct();
end
setup(cfg);

files = {'test_core.m', 'test_graph.m', 'test_statistics.m', ...
         'test_vigilance.m', 'test_source.m', 'test_powercorr_mi.m', ...
         'test_demo.m'};
suite = [];
for k = 1:numel(files)
    suite = [suite, matlab.unittest.TestSuite.fromFile( ...
        fullfile(repoRoot, 'tests', files{k}))]; %#ok<AGROW>
end
runner = matlab.unittest.TestRunner.withTextOutput();
results = runner.run(suite);

failedMask = [results.Failed];
incompleteMask = [results.Incomplete];
passed = sum([results.Passed]);
failed = sum(failedMask);
% Failed tests can also be incomplete; do not count those twice.
filtered = sum(incompleteMask & ~failedMask);
fprintf('\nAll modules: %d passed, %d failed, %d filtered/incomplete\n', ...
        passed, failed, filtered);
if filtered > 0
    fprintf('Filtered/incomplete tests remain unverified; see diagnostics above.\n');
end

% Dependency versions and per-test outcomes.
recordFile = fullfile(repoRoot, 'validation_record.txt');
fid = fopen(recordFile, 'w');
if fid < 0
    warning('run_all_tests:recordNotWritten', 'Cannot write validation_record.txt.');
else
    closer = onCleanup(@() fclose(fid));
    fprintf(fid, 'Test run: %s\nMATLAB: %s\n', datestr(now, 30), version);
    write_dependencies(fid);
    fprintf(fid, '\n%d passed, %d failed, %d filtered/incomplete\n', passed, failed, filtered);
    for k = 1:numel(results)
        fprintf(fid, '%s: passed=%d failed=%d incomplete=%d\n', ...
                results(k).Name, results(k).Passed, results(k).Failed, results(k).Incomplete);
    end
    clear closer;
    fprintf('Saved validation_record.txt (versions and per-test results).\n');
end

if nargout == 0
    if failed > 0
        error('run_all_tests:failures', '%d test(s) failed.', failed);
    end
    clear results;
end

end

function write_dependencies(fid)

software = ver;
used = {'Signal Processing Toolbox'};
for k = 1:numel(software)
    if any(strcmp(software(k).Name, used))
        fprintf(fid, '%s: %s\n', software(k).Name, software(k).Version);
    end
end
if exist('eeg_getversion', 'file') == 2
    fprintf(fid, 'EEGLAB: %s\n', eeg_getversion);
end

fieldtrip = 'not found';
if exist('ft_version', 'file') == 2
    fieldtrip = ft_version;
end
fprintf(fid, 'FieldTrip: %s\n', fieldtrip);
end