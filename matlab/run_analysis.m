function R = run_analysis(csvPath, outDir)
%RUN_ANALYSIS Reproducible photoacoustic spatial/spectral coherence study.
%  R = RUN_ANALYSIS() reads data/sensor_data_Linear_Top.csv (or raw_sensor_data_Linear_Top.csv).
%  R = RUN_ANALYSIS(csvPath) reads a specified CSV.
%  R = RUN_ANALYSIS(csvPath,outDir) sets the results directory.
%  Requires MATLAB R2019b or newer; no specialized toolbox needed.
%  No optical model or image reconstruction is performed in this script.
%
%  IMPORTANT: frequency-band integrated similarity is NOT a single-bin
%  magnitude-squared coherence estimator; see README.md and manuscript.

root = fileparts(fileparts(mfilename('fullpath')));
if nargin < 1 || isempty(csvPath)
    csvPath = fullfile(root,'data','sensor_data_Linear_Top.csv');
    if ~exist(csvPath,'file')
        csvPath = fullfile(root,'data','raw_sensor_data_Linear_Top.csv');
    end
end
if nargin < 2 || isempty(outDir)
    outDir = fullfile(root,'results');
end
if ~exist(outDir,'dir'); mkdir(outDir); end
figDir = fullfile(outDir,'figures');
if ~exist(figDir,'dir'); mkdir(figDir); end
if ~exist(csvPath,'file')
    error(['DATA FILE NOT FOUND: ',csvPath,newline, ...
        'Put the original 256 x 1207 CSV in data/ or pass its full path.']);
end
rng(42,'twister');

A = readmatrix(csvPath);
if any(~isfinite(A(:)))
    error('CSV contains non-finite entries; please check the original export.');
end
if size(A,1)~=256 && size(A,2)==256
    A = A.';
    fprintf('Transposed input to 256 sensors x time.\n');
end
assert(size(A,1)==256,'Expected exactly 256 sensor rows.');
assert(size(A,2)>=400,'Too few temporal samples for this analysis.');
X = double(A) - mean(double(A),2);
[M,N] = size(X);

fs = 50e6; % Inferred from k-Wave CFL=0.3, dx=0.1mm, c=1500m/s.
dt = 1/fs;
t = (0:N-1)*dt*1e6;
idx = (1:M).';

% Time-domain features.
rmsA = sqrt(mean(X.^2,2));
energy = sum(X.^2,2);
rawCorr = X * X.';
rawCorr = rawCorr ./ max(sqrt(energy*energy.'),eps);
rawCorr(1:M+1:end) = 1;

% Windowed FFT + deterministic one-sided spectrum.
w = 0.5-0.5*cos(2*pi*(0:N-1)/(N-1)); % Hann: base MATLAB.
F = fft(bsxfun(@times,X,w),[],2);
F = F(:,1:(floor(N/2)+1));
freqMHz = (0:(size(F,2)-1)) * fs/N/1e6;
P = abs(F).^2;
featureMask = (freqMHz>=0.1 & freqMHz<=7.5);
fFeat = freqMHz(featureMask);
PFeat = P(:,featureMask);
den = sum(PFeat,2);
centroid = (PFeat * fFeat.') ./ max(den,eps);
bw = sqrt(sum(bsxfun(@times,PFeat,bsxfun(@minus,fFeat,centroid).^2),2) ./ max(den,eps));
[~,ii] = max(PFeat,[],2);
peakMHz = fFeat(ii).';
peakMHz = peakMHz(:);
pn = bsxfun(@rdivide,PFeat,max(den,eps));
entropyNormalized = -sum(pn.*log(max(pn,eps)),2)/log(size(PFeat,2));

% Frequency-band-integrated spatial similarity:
% S_ij(B)=abs(sum_{f in B} F_i(f)*conj(F_j(f))) /
%          sqrt(sum_B |F_i|^2 * sum_B |F_j|^2).
% It is a bounded descriptive metric; one-bin coherence is degenerate.
bandsMHz = [0.1 0.8; 0.8 1.8; 1.8 3.5];
nb = size(bandsMHz,1);
Cband = zeros(M,M,nb);
fracEnergy = zeros(1,nb);
for b=1:nb
    include=(freqMHz>=bandsMHz(b,1)) & (freqMHz<bandsMHz(b,2));
    Fb=F(:,include);
    if isempty(Fb)
        error('Frequency band %.2f-%.2f MHz contains no FFT bins.',bandsMHz(b,1),bandsMHz(b,2));
    end
    G = Fb * Fb';
    e = real(diag(G));
    D = sqrt(max(e,eps)*max(e,eps).');
    Cb = abs(G)./D;
    Cb = min(max(real(Cb),0),1);
    Cb(1:M+1:end)=1;
    Cband(:,:,b)=Cb;
    fracEnergy(b)=sum(e)/max(sum(P(:)),eps);
end
Cmix=mean(Cband,3);  % Equal weighting, avoid highest energy band dominance.

distance=(1:M-1).';
meanCorr0=zeros(M-1,1);
meanBand=zeros(M-1,nb);
for d=1:M-1
    meanCorr0(d)=mean(abs(diag(rawCorr,d)));
    for b=1:nb
        meanBand(d,b)=mean(diag(Cband(:,:,b),d));
    end
end
threshold=0.5;
cohSpan = nan(nb,1);
for b=1:nb
    cross=find(meanBand(:,b) < threshold,1,'first');
    if ~isempty(cross), cohSpan(b)=cross; end
end

% Adjacent-sensor maximum normalized cross-correlation.
maxLag=24;    % +/-0.48 microseconds, appropriate only for adjacent sensors.
neighborLag=zeros(M-1,1);
neighborPeak=zeros(M-1,1);
for i=1:M-1
    [neighborLag(i),neighborPeak(i)] = local_lag(X(i,:),X(i+1,:),maxLag);
end
neighborLagNs=neighborLag*dt*1e9;

% Sensor-subset study: interpolation in sensor domain, held-out error only.
% Frozen random permutations reproduce exactly the published Python baseline.
% Important: this greedy subset uses the *entire* recorded array to select
% sensors, so this is a retrospective benchmark (not deployable selection).
Klist=[32 64 128 256];
permFile=fullfile(root,'tests','fixed_random_permutations.csv');
perms = readmatrix(permFile);
assert(isequal(size(perms),[100 M]),'Permutation bank must be 100 x 256.');
assert(all(isfinite(perms(:))),'Permutation bank contains invalid entries.');
numTrials=size(perms,1);
nk=numel(Klist);
errorsU=nan(nk,1);
errorsG=nan(nk,1);
errorsRand=nan(nk,numTrials);
selectedUniform=cell(nk,1);
selectedGreedy=cell(nk,1);
for j=1:nk
    K=Klist(j);
    uniform=unique(round(linspace(1,M,K))).';
    greedy=select_diverse(Cmix,rmsA,K);
    selectedUniform{j}=uniform;
    selectedGreedy{j}=greedy;
    errorsU(j)=heldout_error(X,uniform);
    errorsG(j)=heldout_error(X,greedy);
    for r=1:numTrials
        random=sort(perms(r,1:K)).';
        errorsRand(j,r)=heldout_error(X,random);
    end
end
randomMean=mean(errorsRand,2);
randomStd=std(errorsRand,0,2);

R=struct();
R.input_csv=csvPath; R.data_size=size(X); R.fs_Hz=fs;
R.bands_MHz=bandsMHz; R.band_energy_fraction=fracEnergy;
R.rms=rmsA; R.energy=energy; R.freq_peak_MHz=peakMHz;
R.freq_centroid_MHz=centroid; R.bandwidth_MHz=bw;
R.spectral_entropy=entropyNormalized;
R.zero_lag_corr=rawCorr; R.band_similarity=Cband;
R.mean_abs_corr_by_distance=meanCorr0; R.band_similarity_by_distance=meanBand;
R.threshold=threshold; R.coherence_span_sensors=cohSpan;
R.neighbor_delay_ns=neighborLagNs; R.neighbor_corr_peak=neighborPeak;
R.K=Klist; R.uniform_relative_error=errorsU; R.greedy_relative_error=errorsG;
R.random_mean_relative_error=randomMean; R.random_std_relative_error=randomStd;
R.selected_uniform=selectedUniform; R.selected_greedy=selectedGreedy;

% Machine-readable numeric outputs.
features=table(idx,rmsA,energy,peakMHz,centroid,bw,entropyNormalized, ...
    'VariableNames',{'Sensor','RMS','Energy','PeakFrequency_MHz', ...
    'Centroid_MHz','Bandwidth_MHz','SpectralEntropy'});
writetable(features,fullfile(outDir,'per_sensor_features.csv'));
distanceTable=table(distance,meanCorr0,meanBand(:,1),meanBand(:,2),meanBand(:,3),...
    'VariableNames',{'Separation_elements','MeanAbsZeroLagCorrelation',...
    'Similarity_0p1_0p8MHz','Similarity_0p8_1p8MHz','Similarity_1p8_3p5MHz'});
writetable(distanceTable,fullfile(outDir,'coherence_vs_distance.csv'));
selTable=table(Klist.',errorsU,errorsG,randomMean,randomStd, ...
    'VariableNames',{'NumSensors','UniformHeldoutError',...
    'CoherenceInformedHeldoutError','RandomMeanHeldoutError','RandomSDHeldoutError'});
writetable(selTable,fullfile(outDir,'subset_comparison.csv'));
lagTable=table((1:M-1).',neighborLagNs,neighborPeak, ...
    'VariableNames',{'Sensor_i','Lag_i_to_iPlus1_ns','PeakNormalizedCorrelation'});
writetable(lagTable,fullfile(outDir,'adjacent_sensor_lags.csv'));
save(fullfile(outDir,'analysis_results.mat'),'R','-v7');

% Figures (base MATLAB only).
fig=figure('Visible','off','Color','w','Position',[100 100 900 560]);
subplot(2,1,1);
imagesc(t,1:M,X); axis tight; colorbar;
xlabel('Time (microseconds)'); ylabel('Sensor index');
title('(a) Recorded photoacoustic pressure field (top linear array)');
subplot(2,1,2);
maskPlot=freqMHz<=5;
plot(freqMHz(maskPlot),mean(P(:,maskPlot),1), 'k','LineWidth',1.5);
xlabel('Frequency (MHz)'); ylabel('Mean windowed power (a.u.)'); grid on;
title('(b) Array-mean power spectrum');
export_figure(fig,fullfile(figDir,'Fig1_data_and_spectrum.png'));

fig=figure('Visible','off','Color','w','Position',[100 100 950 650]);
chs=[32 128 224];
for k=1:3
    [ft,tt,sm]=simple_stft(X(chs(k),:),fs,160,24);
    mask=ft>=0.1 & ft<=3.5;
    sm=sm(mask,:);
    sm_db=20*log10(max(sm,eps)/max(sm(:)));
    subplot(3,1,k); imagesc(tt,ft(mask),sm_db);
    axis xy; caxis([-40 0]); colorbar;
    ylabel('Frequency (MHz)');
    title(sprintf('Sensor %d: peak-normalized STFT (dB)',chs(k)));
end
xlabel('Time (microseconds)');
export_figure(fig,fullfile(figDir,'Fig2_stft_three_sensors.png'));

fig=figure('Visible','off','Color','w','Position',[100 100 1050 470]);
subplot(1,2,1); imagesc(abs(rawCorr),[0 1]); axis image; colorbar;
xlabel('Sensor');ylabel('Sensor');title('(a) |Zero-lag correlation|');
subplot(1,2,2); imagesc(Cmix,[0 1]); axis image; colorbar;
xlabel('Sensor');ylabel('Sensor');title('(b) Band-integrated similarity (mean)');
export_figure(fig,fullfile(figDir,'Fig3_spatial_matrices.png'));

fig=figure('Visible','off','Color','w','Position',[100 100 940 520]);
subplot(1,2,1);
imagesc(distance,1:nb,meanBand.'); axis xy; colorbar;
yticks(1:nb); yticklabels({'0.1-0.8','0.8-1.8','1.8-3.5'});
xlabel('Sensor separation (elements)'); ylabel('Frequency band (MHz)');
title('(a) Frequency-dependent spatial similarity');
subplot(1,2,2);
plot(distance,meanBand,'LineWidth',1.3); hold on;
plot(distance,meanCorr0,'k--','LineWidth',1.2); hold off;
xlabel('Sensor separation (elements)'); ylabel('Mean pairwise similarity');
legend({'0.1-0.8','0.8-1.8','1.8-3.5','Zero-lag |r|'},'Location','northeast');
ylim([0 1]); grid on;
title('(b) Coherence decay versus separation');
export_figure(fig,fullfile(figDir,'Fig4_frequency_dependent_coherence.png'));

fig=figure('Visible','off','Color','w','Position',[100 100 920 450]);
subplot(1,2,1);
plot(1:M-1,neighborLagNs,'b-'); xlabel('Sensor pair i, i+1');
ylabel('Estimated delay (ns)'); grid on;
title('(a) Neighboring-sensor delay');
subplot(1,2,2);
plot(idx,rmsA,'k-','LineWidth',1.1);
xlabel('Sensor index'); ylabel('RMS amplitude'); grid on;
title('(b) Sensor-wise signal strength');
export_figure(fig,fullfile(figDir,'Fig5_delays_and_rms.png'));

fig=figure('Visible','off','Color','w','Position',[100 100 780 490]);
errorbar(Klist,randomMean,randomStd,'ko-','LineWidth',1.1); hold on;
plot(Klist,errorsU,'bs-','LineWidth',1.5);
plot(Klist,errorsG,'rd-','LineWidth',1.5); hold off;
xlim([28 260]); ylim([0 max(0.05,1.1*max([errorsU;errorsG;randomMean+randomStd]))]);
xlabel('Number of retained sensors');
ylabel('Held-out trace interpolation relative error');
legend({'Random mean +/- 1 SD','Uniform','Coherence-informed'},'Location','northeast');
grid on; title('Sensor subset validation (reference = complete sensor data)');
export_figure(fig,fullfile(figDir,'Fig6_subset_comparison.png'));

% Text snippet to paste into the manuscript only after running this script.
fid=fopen(fullfile(outDir,'paper_results_snippet.txt'),'w');
fprintf(fid,'DATA: %d sensors x %d time samples; assumed fs = %.1f MHz.\n',M,N,fs/1e6);
fprintf(fid,'Centroid median %.3f MHz, bandwidth median %.3f MHz.\n',median(centroid),median(bw));
for b=1:nb
    fprintf(fid,'Band %.1f-%.1f MHz; total relative power %.3f; first mean-similarity below %.2f at separation = %g sensors.\n',...
        bandsMHz(b,1),bandsMHz(b,2),fracEnergy(b),threshold,cohSpan(b));
end
for j=1:nk
    fprintf(fid,'K=%d: uniform error %.4f, coherence-informed error %.4f, random %.4f +/- %.4f.\n',...
        Klist(j),errorsU(j),errorsG(j),randomMean(j),randomStd(j));
end
fprintf(fid,'All estimates are from one simulated event; sensor channels are NOT independent experimental repeats.\n');
fclose(fid);

fprintf('Analysis complete. CSV reports, figures, and MATLAB results in: %s\n',outDir);
end

function [lagBest,corrBest]=local_lag(x,y,maxlag)
x=x(:).'; y=y(:).';
lagBest=0; corrBest=0; highest=-Inf;
for lag=-maxlag:maxlag
    if lag>=0
        a=x(1:end-lag); b=y(1+lag:end);
    else
        a=x(1-lag:end); b=y(1:end+lag);
    end
    r=sum(a.*b)/max(sqrt(sum(a.^2)*sum(b.^2)),eps);
    if abs(r)>highest
        highest=abs(r); lagBest=lag; corrBest=r;
    end
end
end

function pick=select_diverse(C,signalRms,K)
M=size(C,1);
if K==M
    pick=(1:M).'; return;
end
q=signalRms / max(signalRms);
% Retain edges to prevent an unbounded extrapolation of the aperture.
pick=[1;M];
if K>=3
    [~,mx]=max(signalRms);
    if ~ismember(mx,pick); pick=[pick;mx]; end
end
while numel(pick)<K
    remaining=setdiff((1:M).',pick);
    localRedundancy=max(C(remaining,pick),[],2);
    score=1-localRedundancy+0.12*q(remaining);
    [~,pos]=max(score);
    pick=[pick;remaining(pos)]; %#ok<AGROW>
end
pick=sort(pick);
end

function err=heldout_error(X,chosen)
M=size(X,1);
if numel(chosen)==M
    err=0; return;
end
chosen=sort(chosen(:));
missing=setdiff((1:M).',chosen);
% interp1 uses sensor coordinate as the independent variable; no temporal
% information is used from the held-out channels in fitting predictions.
Xhat=interp1(double(chosen),X(chosen,:),double(missing),'linear','extrap');
err=norm(X(missing,:)-Xhat,'fro')/max(norm(X(missing,:),'fro'),eps);
end

function [f,t,magnitude]=simple_stft(x,fs,winLen,hop)
x=x(:).'; N=numel(x);
starts=1:hop:(N-winLen+1);
w=(0.5-0.5*cos(2*pi*(0:winLen-1)/(winLen-1)));
coeff=zeros(floor(winLen/2)+1,numel(starts));
for k=1:numel(starts)
    y=x(starts(k):starts(k)+winLen-1).*w;
    ft=fft(y);
    coeff(:,k)=abs(ft(1:size(coeff,1))).';
end
f=(0:floor(winLen/2))*fs/winLen/1e6;
t=((starts-1)+(winLen-1)/2)/fs*1e6;
magnitude=coeff;
end

function export_figure(h,path)
set(h,'PaperPositionMode','auto');
print(h,path,'-dpng','-r185');
close(h);
end
