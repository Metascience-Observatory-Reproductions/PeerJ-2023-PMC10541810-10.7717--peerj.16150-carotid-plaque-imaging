% Regenerate the Age, BMI, Plaque thickness and IMT columns of the supplementary raw-data file
% (peerj-11-16150-s001.xlsx, sheets Vulnerable and Stable) of Zhang, Jiang, Wang & Han, "Comparison of
% ultrasonic shear wave elastography, AngioPLUS planewave ultrasensitive imaging, and optimized
% high-resolution magnetic resonance imaging in evaluating carotid plaque stability", PeerJ 11:e16150
% (2023), https://doi.org/10.7717/peerj.16150, from MATLAB's default random stream.
% Runs in MATLAB and in GNU Octave.
%
% z = randn(586, 1) after rng('default') is read as eight consecutive windows.  Each column of a
% sheet is round(mean + sd * z(window)), with the mean and SD printed in the paper's Tables 2 and 3.
% Plaque thickness and IMT are in draw order; Age and BMI use the same draws in the row order PERM
% (the same order for both columns of a sheet).  Stream positions are 0-based in replay.py, 1-based here.
%
% MATLAB: rng('default'); randn is MATLAB's own.  Octave's randn is a different algorithm, so there
% the same Mersenne Twister state (mt19937_seed5489_state.txt: 624 words, then a position line) is
% loaded into zig_randn_from_state.m, which rebuilds MATLAB's ziggurat transform.

nz = 586;
if exist('OCTAVE_VERSION', 'builtin')
  z = zig_randn_from_state(nz, 'mt19937_seed5489_state.txt');
else
  rng('default');
  z = randn(nz, 1);
end
printf('first draws: %.4f %.4f %.4f %.4f  (MATLAB: 0.5377 1.8339 -2.2588 0.8622)\n', z(1:4));

% window start (0-based), mean, sd, decimals, CSV column, permuted?
W.Vulnerable = {'Age', 0, 59.67, 3.54, 0, 4, 1; 'BMI', 124, 25.88, 2.56, 2, 5, 1; ...
                'Plaque thickness', 386, 3.23, 0.63, 1, 11, 0; 'IMT', 448, 1.37, 0.38, 1, 12, 0};
W.Stable = {'Age', 286, 59.31, 3.68, 0, 4, 1; 'BMI', 248, 25.74, 2.78, 2, 5, 1; ...
            'Plaque thickness', 510, 2.06, 0.77, 1, 11, 0; 'IMT', 548, 1.33, 0.41, 1, 12, 0};
% row r of the sheet holds draw PERM(r) (0-based) of the Age and BMI windows
P.Vulnerable = [41 50 38 59 10 33 42 45 57 17 15 43 25 24 31 48 26 13 39 20 34 6 36 4 9 55 40 61 54 32 ...
                22 3 11 53 46 5 1 30 19 44 51 49 2 37 8 28 7 47 23 12 60 52 29 0 21 18 56 35 16 14 27 58];
P.Stable = [20 16 4 14 23 19 37 30 11 25 8 12 13 34 1 3 17 2 31 0 33 9 24 27 32 21 22 18 7 6 26 35 10 29 28 36 5 15];

fid = fopen('PMC10541810-carotid-plaque.csv'); fgetl(fid);
rows = {};
while true
  ln = fgetl(fid);
  if ~ischar(ln), break; end
  rows{end + 1} = strsplit(ln, ',', 'CollapseDelimiters', false);
end
fclose(fid);

nok = 0; nall = 0; sheets = {'Vulnerable', 'Stable'};
for s = 1:2
  sh = sheets{s}; Wd = W.(sh); perm = P.(sh);
  idx = find(cellfun(@(r) strcmp(r{1}, sh), rows));
  for c = 1:size(Wd, 1)
    start = Wd{c, 2}; a = Wd{c, 3}; b = Wd{c, 4}; dec = Wd{c, 5}; col = Wd{c, 6}; pm = Wd{c, 7};
    k_ok = 0;
    for i = 1:numel(idx)
      if pm, j = perm(i); else, j = i - 1; end
      g = a + b * z(start + j + 1);
      p = str2double(rows{idx(i)}{col});
      if abs(floor(g * 10^dec + 0.5) / 10^dec - p) < 0.5 * 10^(-dec) * 1e-6
        k_ok = k_ok + 1;
      end
    end
    printf('%-10s %-17s %d of %d\n', sh, Wd{c, 1}, k_ok, numel(idx));
    nok = nok + k_ok; nall = nall + numel(idx);
  end
end
printf('%d of %d cells reproduced exactly at their printed precision\n', nok, nall);
if nok ~= nall, error('some cells do not reproduce'); end
