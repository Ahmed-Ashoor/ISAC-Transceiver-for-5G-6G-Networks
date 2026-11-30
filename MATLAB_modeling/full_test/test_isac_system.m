%% isac_system_test.m
% OFDM ISAC chain test: ONE data type per run, multiple seeds.
%
% Flow:
%   1. dt = 'double'  -> check the algorithm, inspect ranges
%   2. dt = 'single'
%   3. dt = 'FxPt'    -> change WL (or the *_data_types files) and rerun
%                        until every block meets TARGET_SQNR_dB
%
% The instrumented MEX files are rebuilt on every run, so they always match
% the selected types.

clear; clc; close all; clear mex;

%% ========================================================================
% 1. Run options
%% ========================================================================
dt             = 'double';   % 'double' | 'single' | 'FxPt'
nSeeds         = 1000;        % raise for the final run
TARGET_SQNR_dB = 50;         % set your target
doPlot         = true;
doFPD          = false;       % open the Fixed-Point Designer reports

% FxPt only: word length per block. [] = keep the *_data_types file.
% A number is applied to every fi type of that block (integer bits are kept).
WL.qam = [];
WL.rom = [];
WL.tx  = [];
WL.fft = [];
WL.rx  = [];

%% ========================================================================
% 2. System parameters
%% ========================================================================
N    = 4096;                 % FFT / IFFT length
Ncp  = 288;                  % cyclic prefix (30 kHz, normal CP)
Nocc = 3276;                 % occupied subcarriers (273 RB)
M    = Nocc/2;               % comm bins = sensing bins = 1638
fs   = 122.88e6;             % sample rate
c0   = 299792458;            % speed of light
G    = 64;                   % RX gain in front of the ADC

P.pmode = 'ambm';            % 'ambm' | 'max' | 'sq'
P.shift = 8;                 % 2^-shift after the multiplier
P.MAXPK = 8;
P.NG    = 1;
P.NT    = 8;
P.imin  = 12;                % must be >= P.NG + P.NT
P.imax  = 2000;
if strcmp(P.pmode, 'sq')
    P.kcfar = 25;            % power domain
else
    P.kcfar = 5;             % amplitude domain
end
P.K = c0 / (2*fs);           % metres per delay sample

SNR_dB = 20;
tgt_d  = [300            600            1000          1500     ];
tgt_a  = [1.0   0.5*exp(0.7i) 0.25*exp(-2.1i) 0.1*exp(1.9i)];

%% ========================================================================
% 3. Bin mapping (interleaved: even = sensing, odd = comm)
%% ========================================================================
u    = (0:Nocc-1).';
bin  = mod(u - Nocc/2, N) + 1;   % occupied band centred on DC (1-based)
sbin = bin(1:2:end);
cbin = bin(2:2:end);
perm = bit_reverse_perm(N);
Nr    = 2048;                % range IFFT length (even = sensing bins)
perm_r = bit_reverse_perm(Nr);

%% ========================================================================
% 4. Types for the selected data type
%% ========================================================================
Tqam = qam256_mapper_data_types(dt);
Trom = chirp_rom_data_types(dt);
Ttx  = sdf_dit_ifft_data_types(dt);
Tfft = sdf_fft_data_types(dt);
Trx  = radar_rx_data_types(dt, P.pmode);

if strcmp(dt, 'FxPt')
    Tqam = set_wl(Tqam, WL.qam);
    Trom = set_wl(Trom, WL.rom);
    Ttx  = set_wl(Ttx,  WL.tx);
    Tfft = set_wl(Tfft, WL.fft);
    Trx  = set_wl(Trx,  WL.rx);
end

%% ========================================================================
% 5. Build instrumented MEX files
%% ========================================================================
fprintf('=== Building instrumented MEX files (%s) ===\n', dt);

data0 = uint8(zeros(M, 1));
x0    = cast(complex(zeros(N,1)), 'like', Ttx.x);
adc0  = cast(complex(zeros(N,1)), 'like', Tfft.x);
R0    = cast(complex(zeros(N,1)), 'like', Trx.R);
C0    = cast(complex(zeros(N,1)), 'like', Trx.C);

buildInstrumentedMex qam256_mapper -args {data0, Tqam}
buildInstrumentedMex chirp_rom     -args {Trom}
buildInstrumentedMex sdf_dit_ifft  -args {x0, Ttx}
buildInstrumentedMex sdf_fft       -args {adc0, Tfft}
buildInstrumentedMex radar_rx      -args {R0, C0, Trx, P}

%% ========================================================================
% 6. Run the seeds
%% ========================================================================
fprintf('\n=== Running %d seeds (%s) ===\n', nSeeds, dt);

sqnr   = zeros(nSeeds, 3);      % [TX IFFT, RX FFT, range IFFT]
evm_dB = zeros(nSeeds, 1);
nerr   = zeros(nSeeds, 1);
nmiss  = zeros(nSeeds, 1);
nfalse = zeros(nSeeds, 1);
novf   = zeros(nSeeds, 1);

% Reference constellation for the ideal demapper
[Iref, Qref] = qam256_mapper(uint8(0:255), qam256_mapper_data_types('double'));
ref   = complex(double(Iref(:)), double(Qref(:)));
truth = tgt_d(tgt_d >= P.imin & tgt_d <= P.imax);

for s = 1:nSeeds
    rng(s);

    % --- TX ---
    data   = uint8(randi([0 255], M, 1));
    [I, Q] = qam256_mapper_mex(data, Tqam);
    C      = chirp_rom_mex(Trom);

    X       = cast(complex(zeros(N,1)), 'like', Ttx.x);
    X(cbin) = cast(complex(I, Q), 'like', Ttx.x);
    X(sbin) = cast(C, 'like', Ttx.x);

    x  = sdf_dit_ifft_mex(X(perm), Ttx);       % bit-reversed in, natural out
    tx = [x(N-Ncp+1:N); x];

    sqnr(s,1) = sqnr_dB(ifft(double(X)), double(x));

    % --- comm loopback ---
    r_comm = channel(tx, 0, 1, Inf);
    adc    = cast(G * r_comm(Ncp+1 : Ncp+N), 'like', Tfft.x);
    R      = sdf_fft_mex(adc, Tfft);           % natural in, bit-reversed out

    Rnat       = complex(zeros(N,1));
    Rnat(perm) = double(R);                    % back to natural order

    sqnr(s,2) = sqnr_dB(fft(double(adc)), Rnat);

    rxsym     = Rnat(cbin) / G;
    [~, k]    = min(abs(rxsym - ref.'), [], 2);
    nerr(s)   = sum(uint8(k-1) ~= data);
    sent      = ref(double(data) + 1);
    evm_dB(s) = 10*log10(sum(abs(rxsym - sent).^2) / sum(abs(sent).^2));

    % --- radar ---
    r_rad = channel(tx, tgt_d, tgt_a, SNR_dB);
    adc   = cast(G * r_rad(Ncp+1 : Ncp+N), 'like', Tfft.x);
    R     = sdf_fft_mex(adc, Tfft);

    Cgrid       = cast(complex(zeros(N,1)), 'like', Trx.C);
    Cgrid(sbin) = cast(C, 'like', Trx.C);
    Rin         = cast(R, 'like', Trx.R);      % match the MEX input type

    [Y, yi, npk, pk_idx, ~, ~, ovf] = radar_rx_mex(Rin, Cgrid(perm), Trx, P);

    Ynat         = complex(zeros(Nr,1));
    Ynat(perm_r) = double(Y);                  % Y: Nr x 1, bit-reversed
    sqnr(s,3)    = sqnr_dB(ifft(Ynat), double(yi));

    found     = double(pk_idx(1:double(npk)));
    found     = found(:);
    nmiss(s)  = sum(~arrayfun(@(t) any(abs(found - t) <= 1), truth));
    nfalse(s) = sum(~arrayfun(@(f) any(abs(truth - f) <= 1), found));
    novf(s)   = double(any(ovf(:)));

    if mod(s, 10) == 0 || s == nSeeds
        fprintf('  seed %d/%d: SQNR TX %.1f | FFT %.1f | rng %.1f dB | err %d\n', ...
            s, nSeeds, sqnr(s,1), sqnr(s,2), sqnr(s,3), nerr(s));
    end
end

%% ========================================================================
% 7. Summary
%% ========================================================================
names = {'TX IFFT', 'RX FFT', 'Range IFFT'};

fprintf('\n=== %s summary over %d seeds (target %.1f dB) ===\n', ...
    dt, nSeeds, TARGET_SQNR_dB);
for b = 1:3
    if mean(sqnr(:,b)) >= TARGET_SQNR_dB
        status = 'MET';
    else
        status = 'NOT MET';
    end
    fprintf('  %-10s : mean %6.1f dB | min %6.1f dB | %s\n', ...
        names{b}, mean(sqnr(:,b)), min(sqnr(:,b)), status);
end
fprintf('  comm       : %d symbol errors, mean EVM %.1f dB\n', sum(nerr), mean(evm_dB));
fprintf('  radar      : %d missed, %d false, %d seeds with overflow\n', ...
    sum(nmiss), sum(nfalse), sum(novf));

%% ========================================================================
% 8. Figures and Fixed-Point Designer
%% ========================================================================
if doPlot
    figure;
    for b = 1:3
        subplot(3,1,b);
        plot(1:nSeeds, sqnr(:,b), 'LineWidth', 2); hold on; grid on;
        plot([1 nSeeds], TARGET_SQNR_dB*[1 1], 'r--');
        title(names{b}); xlabel('Seed'); ylabel('SQNR (dB)');
    end

    figure;                                    % last seed
    plot(real(rxsym), imag(rxsym), '.', real(ref), imag(ref), 'r+');
    axis equal; grid on; title('Constellation');

    figure;                                    % last seed, full IFFT range
    n     = (0:Nr-1).';
    yd    = abs(double(yi));
    yd_dB = 20*log10(yd + eps);
    yl    = [max(yd_dB)-80, max(yd_dB)+5];
    plot(n*P.K, yd_dB); hold on;
    plot(found*P.K, yd_dB(found+1), 'ro');
    plot(P.imax*P.K*[1 1], yl, 'k--');         % CFAR search limit (CP)
    xlim([0 Nr*P.K]); ylim(yl); grid on;
    legend('|yi|', 'Detected peaks', 'Search limit');
    title('Range profile'); xlabel('range [m]'); ylabel('|yi| [dB]');

    figure;                                    % TX time domain, last seed (with CP)
    tx_d = double(tx);
    t_us = (0:numel(tx_d)-1).' / fs * 1e6;
    subplot(2,1,1);
    plot(t_us, real(tx_d)); grid on; axis tight;
    title('TX time domain (comm + sensing) - I'); xlabel('Time (\mus)'); ylabel('Amplitude');
    subplot(2,1,2);
    plot(t_us, imag(tx_d)); grid on; axis tight;
    title('TX time domain (comm + sensing) - Q'); xlabel('Time (\mus)'); ylabel('Amplitude');

    figure;                                    % TX spectrum, last seed (CP removed)
    Xf     = fftshift(fft(double(x)));
    f_MHz  = (-N/2 : N/2-1).' * fs / N / 1e6;
    Xf_dB  = 20*log10(abs(Xf) + eps);
    cidx   = mod(cbin - 1 + N/2, N) + 1;       % bin positions after fftshift
    sidx   = mod(sbin - 1 + N/2, N) + 1;
    plot(f_MHz, Xf_dB, 'Color', [0.7 0.7 0.7]); hold on; grid on;
    plot(f_MHz(cidx), Xf_dB(cidx), 'b.');
    plot(f_MHz(sidx), Xf_dB(sidx), 'r.');
    xlim([f_MHz(1) f_MHz(end)]); ylim([max(Xf_dB)-100, max(Xf_dB)+5]);
    legend('All bins', 'Comm', 'Sensing', 'Location', 'south');
    title('TX frequency domain (comm + sensing)'); xlabel('Frequency (MHz)'); ylabel('|X| (dB)');
end

if doFPD
    showInstrumentationResults qam256_mapper_mex -proposeFL -defaultDT numerictype(1,32)
    showInstrumentationResults chirp_rom_mex     -proposeFL -defaultDT numerictype(1,32)
    showInstrumentationResults sdf_dit_ifft_mex  -proposeFL -defaultDT numerictype(1,32)
    showInstrumentationResults sdf_fft_mex       -proposeFL -defaultDT numerictype(1,32)
    showInstrumentationResults radar_rx_mex      -proposeFL -defaultDT numerictype(1,32)
end

%% ========================================================================
% Local functions
%% ========================================================================
function T = set_wl(T, wl)
% New word length for every fixed-point fi field of T; integer bits are kept.
    if isempty(wl), return; end
    f = fieldnames(T);
    for k = 1:numel(f)
        p = T.(f{k});
        if isstruct(p)                         % nested table, e.g. T.ifft
            T.(f{k}) = set_wl(p, wl);
            continue;
        end
        if ~isfi(p) || ~isfixed(p), continue; end
        nt = numerictype(p);
        il = nt.WordLength - nt.FractionLength;
        nt.WordLength     = wl;
        nt.FractionLength = wl - il;
        q = fi([], nt);
        if isfimathlocal(p), q.fimath = p.fimath; end
        T.(f{k}) = q;
    end
end

function r = channel(tx, d, a, snr_dB)
% Sum of delayed, scaled copies of the TX stream + complex white noise.
    s = double(tx);
    r = complex(zeros(size(s)));
    for q = 1:numel(d)
        r = r + a(q) * [zeros(d(q),1); s(1:end-d(q))];
    end
    sigma = sqrt(mean(abs(s).^2)) * 10^(-snr_dB/20);
    r = r + sigma/sqrt(2) * complex(randn(size(s)), randn(size(s)));
end

function v = sqnr_dB(ref, out)
    v = 10*log10(mean(abs(ref).^2) / mean(abs(out - ref).^2));
end

function perm = bit_reverse_perm(N)
% perm(m+1) = bitrev(m) + 1   (1-based, for indexing)
    nb   = round(log2(N));
    perm = zeros(N,1);
    for m = 0:N-1
        r = 0;  v = m;
        for k = 1:nb
            r = 2*r + mod(v, 2);
            v = floor(v / 2);
        end
        perm(m+1) = r + 1;
    end
end