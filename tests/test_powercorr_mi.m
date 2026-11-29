function tests = test_powercorr_mi()
%TEST_POWERCORR_MI Binned MI estimator, PowerCorr/MI and runner integration.
tests = functiontests(localfunctions);
end

%% Binned MI estimator

function test_nonlinear_dependence_exceeds_shuffle(testCase)
rng(7); x=randn(5000,1); y=x.^2 + 0.15*randn(size(x));
ysh=y(randperm(numel(y)));
a=estimate_binned_mi(x,y,10,'miller-madow',true);
b=estimate_binned_mi(x,ysh,10,'miller-madow',true);
verifyGreaterThan(testCase,a.correctedBits,b.correctedBits+0.10);
end

function test_scale_and_offset_invariance(testCase)
rng(8); x=randn(3000,1); y=0.7*x+0.4*randn(size(x));
a=estimate_binned_mi(x,y,8,'miller-madow',true);
b=estimate_binned_mi(3*x+11,-2*y+4,8,'miller-madow',true);
verifyEqual(testCase,a.correctedBits,b.correctedBits,'AbsTol',1e-12);
end

function test_independent_corrected_mi_is_small(testCase)
rng(9); x=randn(8000,1); y=randn(8000,1);
a=estimate_binned_mi(x,y,8,'miller-madow',true);
verifyLessThan(testCase,a.correctedBits,0.03);
end

%% PowerCorr / MI

function test_shared_alpha_envelope_is_recovered(testCase)
assumeTrue(testCase, exist('bandpass', 'file') == 2 && ...
                     exist('hilbert', 'file') == 2, ...
           'Signal Processing Toolbox functions are unavailable.');
[EEG,labels]=fixture_shared_envelope();
cfg=compute_settings(8);
conn=compute_powercorr_mi(EEG,labels,cfg);
r=conn.results(strcmp({conn.results.label},'A'));
C=r.powercorr(:,:,1); M=r.mi(:,:,1);
verifyGreaterThan(testCase,C(1,2),C(1,3)+0.15);
verifyGreaterThan(testCase,M(1,2),M(1,3));
verifyEqual(testCase,diag(C),zeros(3,1),'AbsTol',1e-12);
verifyEqual(testCase,diag(M),zeros(3,1),'AbsTol',1e-12);
verifyEqual(testCase,C,C','AbsTol',1e-12);
verifyEqual(testCase,M,M','AbsTol',1e-12);
end

function test_positive_rescaling_preserves_measures(testCase)
assumeTrue(testCase, exist('bandpass', 'file') == 2 && ...
                     exist('hilbert', 'file') == 2, ...
           'Signal Processing Toolbox functions are unavailable.');
[EEG,labels]=fixture_shared_envelope();
cfg=compute_settings(8);
a=compute_powercorr_mi(EEG,labels,cfg);
EEG2=EEG; EEG2.data(1,:,:)=4*EEG2.data(1,:,:); EEG2.data(2,:,:)=0.25*EEG2.data(2,:,:);
b=compute_powercorr_mi(EEG2,labels,cfg);
ra=a.results(strcmp({a.results.label},'A')); rb=b.results(strcmp({b.results.label},'A'));
verifyEqual(testCase,ra.powercorr,rb.powercorr,'AbsTol',5e-3);
verifyEqual(testCase,ra.mi,rb.mi,'AbsTol',1e-10);
end

function test_below_minimum_condition_is_skipped(testCase)
assumeTrue(testCase, exist('bandpass', 'file') == 2 && ...
                     exist('hilbert', 'file') == 2, ...
           'Signal Processing Toolbox functions are unavailable.');
[EEG,labels]=fixture_shared_envelope(); labels.condition(1:3)={'B'};
cfg=compute_settings(4);
conn=compute_powercorr_mi(EEG,labels,cfg);
r=conn.results(strcmp({conn.results.label},'B'));
verifyTrue(testCase,r.skipped); verifyEmpty(testCase,r.powercorr); verifyEmpty(testCase,r.mi);
end

function test_analysis_window_limits_pooled_samples(testCase)
assumeTrue(testCase, exist('bandpass', 'file') == 2 && ...
                     exist('hilbert', 'file') == 2, ...
           'Signal Processing Toolbox functions are unavailable.');
[EEG,labels]=fixture_shared_envelope();
cfg=compute_settings(8);
whole=compute_powercorr_mi(EEG,labels,cfg);
cfg.windowSec=[0.5 1.5];
part=compute_powercorr_mi(EEG,labels,cfg);
nWhole=whole.results(strcmp({whole.results.label},'A')).nSamplesPerBand;
nPart=part.results(strcmp({part.results.label},'A')).nSamplesPerBand;
verifyEqual(testCase,nPart,12*251);        % 0.5-1.5 s at 250 Hz, 12 epochs
verifyLessThan(testCase,nPart,nWhole);
end

function ccfg=compute_settings(minTrials)
% cfg.powercorrMI plus the shared values the runner injects.
cfg=config_example();
ccfg=cfg.powercorrMI;
ccfg.bands=struct('name',{'alpha'},'range',{[8 13]});
ccfg.minTrialsPerCondition=minTrials;
ccfg.windowSec=[];
ccfg.verbose=false;
end

function [EEG,labels]=fixture_shared_envelope()
rng(12); fs=250; dur=2; nS=fs*dur; nT=12; t=(0:nS-1)/fs;
X=zeros(3,nS,nT);
for k=1:nT
    env=1+0.65*sin(2*pi*0.7*t+0.4*k)+0.08*randn(1,nS);
    c1=env.*sin(2*pi*10*t+0.1*k)+0.25*randn(1,nS);
    c2=env.*sin(2*pi*10*t+0.7+0.1*k)+0.25*randn(1,nS);
    c3=randn(1,nS);
    X(:,:,k)=[c1;c2;c3];
end
EEG.data=X; EEG.srate=fs; EEG.times=t*1000; EEG.chanlocs=struct('labels',{'F1','F2','P1'});
labels.condition=repmat({'A'},nT,1); labels.transition=repmat({''},nT,1);
end

%% Runner integration

function test_runner_respects_qc_and_writes_outputs(testCase)
assumeTrue(testCase, exist('bandpass', 'file') == 2 && ...
                     exist('hilbert', 'file') == 2, ...
           'Signal Processing Toolbox functions are unavailable.');
temporary=testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
[EEG,labels]=fixture();
records(1)=struct('id','r1','EEG',EEG,'labels',labels,'include',true,'reason','');
records(2)=struct('id','r2','EEG',EEG,'labels',labels,'include',false,'reason','upstream bad channels');
cfg=config_example(temporary.Folder);
cfg.connectivity.bands=struct('name',{'alpha'},'range',{[8 13]});
cfg.connectivity.minTrials=4;
cfg.verbose=false;
out=run_powercorr_mi(cfg,records);
folder=fullfile(cfg.paths.derivatives,'powercorr_mi');
verifyEqual(testCase,numel(out.recordings),1);
verifyEqual(testCase,out.recordings(1).id,'r1');
verifyEqual(testCase,height(out.summary),1); verifyEqual(testCase,height(out.skipped),1);
verifyTrue(testCase,isfile(fullfile(folder,'powercorr_mi_results.mat')));
verifyTrue(testCase,isfile(fullfile(folder,'powercorr_mi_summary.csv')));
verifyFalse(testCase,any(strcmp(fieldnames(out.recordings(1).connectivity),'pac')));
end

function [EEG,labels]=fixture()
rng(33); fs=200; nS=300; nT=8; t=(0:nS-1)/fs;
X=zeros(3,nS,nT);
for k=1:nT
    X(1,:,k)=sin(2*pi*10*t)+0.2*randn(1,nS);
    X(2,:,k)=0.8*sin(2*pi*10*t+0.4)+0.2*randn(1,nS);
    X(3,:,k)=randn(1,nS);
end
EEG.data=X; EEG.srate=fs; EEG.times=t*1000; EEG.chanlocs=struct('labels',{'C1','C2','C3'});
labels.condition=[repmat({'A'},4,1); repmat({'B'},4,1)]; labels.transition=repmat({''},nT,1);
end

function test_existing_output_requires_explicit_overwrite(testCase)
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
cfg = config_example(folder.Folder);
cfg.verbose = false;
cfg.overwrite = false;
mkdir(fullfile(cfg.paths.derivatives, 'subjects'));
outDir = fullfile(cfg.paths.derivatives, 'powercorr_mi');
if ~isfolder(outDir), mkdir(outDir); end
sentinel = 123;
file = fullfile(outDir, 'powercorr_mi_results.mat');
save(file, 'sentinel');
verifyError(testCase, @() run_powercorr_mi(cfg), 'run_powercorr_mi:existingOutput');
saved = load(file, 'sentinel');
verifyEqual(testCase, saved.sentinel, sentinel);
end
