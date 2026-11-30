function y = sdf_dit_ifft_2048(x, T) %#codegen
% 2048-point radar range IFFT
% dit core: bit-reversed order in, natural order out
% 1/N = 2^-11, applied at the output
% x: samples 1:2048 of the 4096 bit-reversed grid (the even = sensing bins)

N  = 2048;
sc = 1/N;

% twiddle ROM in hardware
idxVec         = (0:1023).';
twTable_double = exp(+1i * 2 * pi * idxVec / N);   % double
twTable        = cast(twTable_double, 'like', T.WN);   % casting

%stage 1: period=2, half=1 (twiddle always 1 -- no multiply/cast needed)
stg_1 = cast(complex(zeros(2048,1)), 'like', T.stg1);
for i = 1:2048
    p = mod(i-1, 2);
    if p < 1
        stg_1(i) = cast(x(i) + x(i + 1), 'like', T.stg1);
    else
        stg_1(i) = cast(x(i - 1) - x(i), 'like', T.stg1);
    end
end

%stage 2: period=4, half=2, exponent step = 512
stg_2 = cast(complex(zeros(2048,1)), 'like', T.stg2);
for i = 1:2048
    p = mod(i-1, 4);
    if p < 2
        n  = p;
        Wp = twTable(512*n + 1);
        stg_2(i) = cast(stg_1(i) + stg_1(i + 2) * Wp, 'like', T.stg2);
    else
        n  = p - 2;
        Wp = twTable(512*n + 1);
        stg_2(i) = cast(stg_1(i - 2) - stg_1(i) * Wp, 'like', T.stg2);
    end
end

%stage 3: period=8, half=4, exponent step = 256
stg_3 = cast(complex(zeros(2048,1)), 'like', T.stg3);
for i = 1:2048
    p = mod(i-1, 8);
    if p < 4
        n  = p;
        Wp = twTable(256*n + 1);
        stg_3(i) = cast(stg_2(i) + stg_2(i + 4) * Wp, 'like', T.stg3);
    else
        n  = p - 4;
        Wp = twTable(256*n + 1);
        stg_3(i) = cast(stg_2(i - 4) - stg_2(i) * Wp, 'like', T.stg3);
    end
end

%stage 4: period=16, half=8, exponent step = 128
stg_4 = cast(complex(zeros(2048,1)), 'like', T.stg4);
for i = 1:2048
    p = mod(i-1, 16);
    if p < 8
        n  = p;
        Wp = twTable(128*n + 1);
        stg_4(i) = cast(stg_3(i) + stg_3(i + 8) * Wp, 'like', T.stg4);
    else
        n  = p - 8;
        Wp = twTable(128*n + 1);
        stg_4(i) = cast(stg_3(i - 8) - stg_3(i) * Wp, 'like', T.stg4);
    end
end

%stage 5: period=32, half=16, exponent step = 64
stg_5 = cast(complex(zeros(2048,1)), 'like', T.stg5);
for i = 1:2048
    p = mod(i-1, 32);
    if p < 16
        n  = p;
        Wp = twTable(64*n + 1);
        stg_5(i) = cast(stg_4(i) + stg_4(i + 16) * Wp, 'like', T.stg5);
    else
        n  = p - 16;
        Wp = twTable(64*n + 1);
        stg_5(i) = cast(stg_4(i - 16) - stg_4(i) * Wp, 'like', T.stg5);
    end
end

%stage 6: period=64, half=32, exponent step = 32
stg_6 = cast(complex(zeros(2048,1)), 'like', T.stg6);
for i = 1:2048
    p = mod(i-1, 64);
    if p < 32
        n  = p;
        Wp = twTable(32*n + 1);
        stg_6(i) = cast(stg_5(i) + stg_5(i + 32) * Wp, 'like', T.stg6);
    else
        n  = p - 32;
        Wp = twTable(32*n + 1);
        stg_6(i) = cast(stg_5(i - 32) - stg_5(i) * Wp, 'like', T.stg6);
    end
end

%stage 7: period=128, half=64, exponent step = 16
stg_7 = cast(complex(zeros(2048,1)), 'like', T.stg7);
for i = 1:2048
    p = mod(i-1, 128);
    if p < 64
        n  = p;
        Wp = twTable(16*n + 1);
        stg_7(i) = cast(stg_6(i) + stg_6(i + 64) * Wp, 'like', T.stg7);
    else
        n  = p - 64;
        Wp = twTable(16*n + 1);
        stg_7(i) = cast(stg_6(i - 64) - stg_6(i) * Wp, 'like', T.stg7);
    end
end

%stage 8: period=256, half=128, exponent step = 8
stg_8 = cast(complex(zeros(2048,1)), 'like', T.stg8);
for i = 1:2048
    p = mod(i-1, 256);
    if p < 128
        n  = p;
        Wp = twTable(8*n + 1);
        stg_8(i) = cast(stg_7(i) + stg_7(i + 128) * Wp, 'like', T.stg8);
    else
        n  = p - 128;
        Wp = twTable(8*n + 1);
        stg_8(i) = cast(stg_7(i - 128) - stg_7(i) * Wp, 'like', T.stg8);
    end
end

%stage 9: period=512, half=256, exponent step = 4
stg_9 = cast(complex(zeros(2048,1)), 'like', T.stg9);
for i = 1:2048
    p = mod(i-1, 512);
    if p < 256
        n  = p;
        Wp = twTable(4*n + 1);
        stg_9(i) = cast(stg_8(i) + stg_8(i + 256) * Wp, 'like', T.stg9);
    else
        n  = p - 256;
        Wp = twTable(4*n + 1);
        stg_9(i) = cast(stg_8(i - 256) - stg_8(i) * Wp, 'like', T.stg9);
    end
end

%stage 10: period=1024, half=512, exponent step = 2
stg_10 = cast(complex(zeros(2048,1)), 'like', T.stg10);
for i = 1:2048
    p = mod(i-1, 1024);
    if p < 512
        n  = p;
        Wp = twTable(2*n + 1);
        stg_10(i) = cast(stg_9(i) + stg_9(i + 512) * Wp, 'like', T.stg10);
    else
        n  = p - 512;
        Wp = twTable(2*n + 1);
        stg_10(i) = cast(stg_9(i - 512) - stg_9(i) * Wp, 'like', T.stg10);
    end
end

%stage 11: period=2048, half=1024, exponent step = 1
stg_11 = cast(complex(zeros(2048,1)), 'like', T.stg11);
for i = 1:2048
    if i <= 1024
        n  = i - 1;
        Wp = twTable(n + 1);
        stg_11(i) = cast(stg_10(i) + stg_10(i + 1024) * Wp, 'like', T.stg11);
    else
        n  = i - 1025;
        Wp = twTable(n + 1);
        stg_11(i) = cast(stg_10(i - 1024) - stg_10(i) * Wp, 'like', T.stg11);
    end
end

y = cast(stg_11 .* sc, 'like', T.y);
end