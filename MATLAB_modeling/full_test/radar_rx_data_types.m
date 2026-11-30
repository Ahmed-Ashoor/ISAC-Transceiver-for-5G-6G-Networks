function T = radar_rx_data_types(dt, pmode)
% dt   : 'double' | 'single' | 'FxPt'
% pmode: 'ambm' (default) | 'max' | 'sq'    -> only changes the magnitude/power types

if nargin < 2, pmode = 'ambm'; end

switch dt
    case 'double'
        T.R    = double([]);   % echo spectrum (FFT output)
        T.C    = double([]);   % chirp reference ROM
        T.Sc   = double([]);   % conjugated reference
        T.Y    = double([]);   % multiplier output (IFFT input)
        T.yi   = double([]);   % IFFT output
        T.mag  = double([]);   % magnitude / power
        T.sum  = double([]);   % CFAR training-cell sum
        T.kcf  = double([]);   % CFAR scale constant
        T.k38  = double([]);   % constant 3/8
        T.idx  = double([]);   % peak index
        T.K    = double([]);   % metres per index
        T.dist = double([]);   % distance

    case 'single'
        T.R    = single([]);
        T.C    = single([]);
        T.Sc   = single([]);
        T.Y    = single([]);
        T.yi   = single([]);
        T.mag  = single([]);
        T.sum  = single([]);
        T.kcf  = single([]);
        T.k38  = single([]);
        T.idx  = single([]);
        T.K    = single([]);
        T.dist = single([]);

    case 'FxPt'
        % Floor = truncation, to match the rtl (same as the FFT / IFFT models)
        % all signed, WL = 16, FL = 16 - integer bits, integer bits = 32 - proposed FL
        fm = fimath('RoundingMethod','Floor');

        T.R    = fi([], 1, 9+7, 7, fm);   % = sdf_fft output type (y)
        T.C    = fi([], 1, 2+14, 14, fm);
        T.Sc   = fi([], 1, 2+14, 14, fm);
        T.Y    = fi([], 1, 1+15, 15, fm);   % = range IFFT input type (x)
        T.yi   = fi([], 1, -1+17, 17, fm);   % = range IFFT output type (y)

        switch pmode
            case 'sq'    % not covered by the 'ambm' log, confirm with a run
                T.mag = fi([], 1, -3+19, 19, fm);
                T.sum = fi([], 1, -2+18, 18, fm);
                T.kcf = fi([], 1, 2+14, 14, fm);   % 25/16
            otherwise    % 'ambm' / 'max'
                T.mag = fi([], 1, -1+17, 17, fm);
                T.sum = fi([], 1, 0+16, 16, fm);   % +/-0.5 (log max 0.443)
                T.kcf = fi([], 1, 0+16, 16, fm);   % 5/16
        end
        T.k38  = fi([], 1, 0+16, 16, fm);
        T.idx  = fi([], 1, 16+0, 0, fm);
        T.K    = fi([], 1, 2+14, 14, fm);
        T.dist = fi([], 1, 13+3, 3, fm);   % up to about 4095 m (covers P.imax)

    otherwise
        error('unknown data type');
end

T.ifft = sdf_dit_ifft_2048_data_types(dt);   % internal types of the range IFFT

end