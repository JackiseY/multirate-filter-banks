%% Analysis: tree structure -> 8-channel regular structure
clear; close all;

%% Prototype filters (ideal, truncated to |n|<=Nh)
Nh = 200;  n = -Nh:Nh;
p = zeros(size(n)); p(n==0) = 1/4;
nz = n~=0; p(nz) = sin(pi*n(nz)/4)./(pi*n(nz));   
h0 = 2*cos(pi*n/2).*p;                        
h1 = double(n==0) - h0;                        

%% Zero inserts: L-1 zeros between samples  <->  H(L*w)
zins = @(h,L) reshape([h; zeros(L-1,numel(h))], 1, []);
S = { {h0, h1}, {zins(h0,2), zins(h1,2)}, {zins(h0,4), zins(h1,4)} };

%% DTFT on dense grid, [-pi, pi)
Nfft = 8192;  w = (-Nfft/2:Nfft/2-1)*2*pi/Nfft;
dtft = @(h) abs(fftshift(fft(h, Nfft)));

%% Part A: six stage responses
rowsA = {S{1}{1}, S{2}{1}, S{3}{1}, S{1}{2}, S{2}{2}, S{3}{2}};
labA  = {'H_0^{(2)}(\omega)','H_0^{(2)}(2\omega)','H_0^{(2)}(4\omega)', ...
         'H_1^{(2)}(\omega)','H_1^{(2)}(2\omega)','H_1^{(2)}(4\omega)'};
plotRows(w, cellfun(dtft, rowsA, 'UniformOutput', false), labA, 'Part A');

%% Part B: h_k = h_a * (h_b with 1 zero inserted) * (h_c with 3 zeros inserted)
hk = cell(1,8);  labC = cell(1,8);
for k = 0:7
    a = bitget(k,3);  b = bitget(k,2);  c = bitget(k,1);  
    hk{k+1}   = conv(conv(S{1}{a+1}, S{2}{b+1}), S{3}{c+1});
    labC{k+1} = sprintf('H_%d(\\omega) [%d%d%d]', k, a, b, c);
end

%% The three complementary sums give delays Nh, 2*Nh and 4*Nh.
hsum = sum(cat(1, hk{:}), 1);
[~, i0] = max(abs(hsum));  assert(i0-1 == 7*Nh); hsum(i0) = hsum(i0) - 1;
assert(max(abs(hsum)) < 1e-12);
fprintf('max |sum_k h_k - delta| = %g\n', max(abs(hsum)));   

%% Part C: eight equivalent analysis filters
plotRows(w, cellfun(dtft, hk, 'UniformOutput', false), labC, 'Part C');

function plotRows(w, Hs, labels, name)
    figure('Name', name, 'Color', 'w', 'Position', [60 60 1100 850]);
    tiledlayout(numel(Hs), 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    for r = 1:numel(Hs)
        ax = nexttile;  plot(ax, w, Hs{r}, 'LineWidth', 1.2);
        xlim(ax, [-pi pi]);  ylim(ax, [-0.1 1.2]);  yticks(ax, [0 1]);  grid(ax, 'on');
        ylabel(ax, labels{r}, 'Rotation', 0, 'HorizontalAlignment', 'right');
        ax.XAxis.MinorTickValues = (-16:16)*pi/16;  ax.XMinorGrid = 'on';  
        if r == numel(Hs)
            xlabel_pi_fractions(ax, 8);  xlabel(ax, '\omega (rad/sample)');
        else
            xticks(ax, (-8:8)*pi/8);  xticklabels(ax, {});
        end
    end
end
