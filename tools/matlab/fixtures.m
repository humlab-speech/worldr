function fixtures(voxit_repo, wav_dir, out_dir)
% Reference output of the MATLAB WORLD code. Run through tools/matlab/run.sh.
addpath(fullfile(voxit_repo, 'WORLD'));
maxNumCompThreads(1);
% case, file, sampling rate to claim (0: the file's own), last sample (0: all)
cases = { ...
    'addf8',    'addf8.wav',        0,     0; ...
    'arctic',   'arctic_a0007.wav', 0,     0; ...
    'vaiueo2d', 'vaiueo2d.wav',     0,     0; ...
    'a1',       'a1.wav',           0,     60000; ...
    'as11025',  'addf8.wav',        11025, 0; ...
    'as32000',  'a1.wav',           32000, 40000; ...
    'as48000',  'a1.wav',           48000, 60000; ...
    'as96000',  'a1.wav',           96000, 60000};
for k = 1:size(cases, 1)
    [x, fs] = audioread(fullfile(wav_dir, cases{k, 2})); x = x(:, 1);
    if cases{k, 3}, fs = cases{k, 3}; end
    if cases{k, 4}, x = x(1:cases{k, 4}); end
    d = fullfile(out_dir, cases{k, 1}); if ~exist(d, 'dir'), mkdir(d); end
    put(d, 'x', x); put(d, 'fs', fs);

    h = Harvest(x, fs); put(d, 'harvest', [h.temporal_positions; h.f0; h.vuv]);
    o = struct('f0_floor', 50, 'f0_ceil', 400, 'frame_period', 7);
    q = Harvest(x, fs, o); put(d, 'harvest_opt', [q.temporal_positions; q.f0; q.vuv]);
    p = Dio(x, fs); put(d, 'dio', [p.temporal_positions; p.f0; p.vuv]);
    o = struct('f0_floor', 60, 'f0_ceil', 500, 'frame_period', 4, 'channels_in_octave', 4, 'allowed_range', 0.2);
    q = Dio(x, fs, o); put(d, 'dio_opt', [q.temporal_positions; q.f0; q.vuv]);
    put(d, 'stonemask', StoneMask(x, fs, p.temporal_positions, p.f0));

    rng('default'); c = CheapTrick(x, fs, h);
    a = D4C(x, fs, h); r = D4CRequiem(x, fs, h);
    cols = 1:17:size(c.spectrogram, 2);
    put(d, 'cols', cols); put(d, 'sp', c.spectrogram(:, cols)); put(d, 'ap', a.aperiodicity(:, cols));
    put(d, 'linpower', sum(c.spectrogram ./ max(max(c.spectrogram)))');
    put(d, 'bap', r.band_aperiodicity);
    y = Synthesis(a, c); put_thin(d, 'synthesis', y);
    clear SynthesisRequiem                                      % GenerateNoise keeps a persistent index
    s = GetSeedsSignals(fs); put(d, 'pulse', s.pulse); put_thin(d, 'noise1', s.noise(:, 1));
    put_thin(d, 'requiem', SynthesisRequiem(r, c, s));
    if fs <= 16000   % larger FFT and lower threshold options
        rng('default'); c = CheapTrick(x, fs, h, struct('fft_size', 4096, 'q1', -0.09));
        a = D4C(x, fs, h, struct('fft_size', 4096, 'threshold', 0.5));
        rows = thin(size(c.spectrogram, 1));
        put(d, 'sp_opt', c.spectrogram(rows, cols)); put(d, 'ap_opt', a.aperiodicity(rows, cols));
    end
    fprintf('%s done\n', cases{k, 1});
end
rng('default'); put(out_dir, 'rand', rand(1, 5)); rng(1); put(out_dir, 'rand1', rand(1, 5));
rng(1); put(out_dir, 'randi', randi(7, 1, 20));
rng(1); z = randn(1, 50000); put(out_dir, 'randn', z(1:5:end));   % long enough for all branches of the ziggurat
for r = [2 3 4 5 6 11 12 24], put_thin(out_dir, sprintf('decimate%d', r), decimate(cumsum(x) , r, 3)); end
end

% Every 7th value and the last one, to keep the package small
function i = thin(n)
i = unique([1:7:n, n]);
end

function put_thin(d, n, v)
put(d, n, v(thin(numel(v)))); put(d, [n '_n'], numel(v));
end

function put(d, n, v)
fid = fopen(fullfile(d, sprintf('%s_%dx%d.bin', n, size(v, 1), size(v, 2))), 'w', 'ieee-le');
fwrite(fid, v, 'double'); fclose(fid);
end
