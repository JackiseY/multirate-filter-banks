%% Reconstruction: 4-channel PRFB, orthogonal length-4 filters
clear; close all;
A = [ 1  3  5  7;
     -3  1 -7  5;
     -5  7  1 -3;
     -7 -5  3  1];            % row k+1 = h_k[n], n = 0..3
M = 4;

%% (ii) orthogonality + equal energy
disp('A*A.'' ='); disp(A*A.');
disp('A.''*A ='); disp(A.'*A);

%% (ii) time-domain PR conditions (KeyNotes Part 2), causal g_k[n] = h_k[3-n]
n  = 0:M-1;
Rd = zeros(1,2*M-1);  Ra = zeros(M-1,2*M-1);
for k = 1:M
    h = A(k,:);  g = fliplr(h);                    
    Rd = Rd + conv(h, g);                          
    for r = 1:M-1
        Ra(r,:) = Ra(r,:) + conv(exp(1j*2*pi*r*n/M).*h, g);  
    end
end
disp('sum_k r_k[l], l = -3..3:'); disp(Rd);             
fprintf('max |alias sums| = %g\n', max(abs(Ra(:))));     

%% Direct structure: h_k -> down 4 -> up 4 -> g_k -> sum
rng(538); x  = randn(1,400);  Lx = numel(x);
Nb = numel(1:M:Lx+M-1);                            
yd = zeros(1,Lx);  Zd = zeros(M,Nb);
for k = 1:M
    h = A(k,:);  g = fliplr(h);
    w = conv(x, h);  z = w(1:M:end);              
    v = zeros(1, M*numel(z));  v(1:M:end) = z;     
    yf = conv(v, g);                               
    yd = yd + yf(M:M+Lx-1);                        
    Zd(k,:) = z;
end
fprintf('direct    : max|y - 84x| = %g\n', max(abs(yd - 84*x)));

%% (iii) Efficient analysis: z[m] = A*[x[4m]; x[4m-1]; x[4m-2]; x[4m-3]]
xpad = [zeros(1,M-1), x, zeros(1,M*Nb)];           
Ze = zeros(M,Nb);
for m = 0:Nb-1
    Ze(:,m+1) = A * xpad(4*m - (0:M-1) + M).';
end
fprintf('analysis  : max|Z_eff - Z_direct| = %g\n', max(abs(Ze(:) - Zd(:))));

%% (iv) Efficient synthesis: [y[4m]; y[4m-1]; y[4m-2]; y[4m-3]] = A.'*z[m]
ye = zeros(1, M*Nb + M);                           
for m = 0:Nb-1
    ye(4*m - (0:M-1) + M) = (A.' * Ze(:,m+1)).';   
end
ye = ye(M + (0:Lx-1));
fprintf('efficient : max|y - 84x| = %g\n', max(abs(ye - 84*x)));

assert(max(abs(Ra(:))) < 1e-10);
assert(max(abs(Ze(:) - Zd(:))) < 1e-10);
assert(max(abs(yd - 84*x)) < 1e-10);
assert(max(abs(ye - 84*x)) < 1e-10);

%% Frequency responses: 
Nfft = 1024;  wg = (-Nfft/2:Nfft/2-1)*2*pi/Nfft;
H = fftshift(fft(A.', Nfft), 1);                   
figure('Color','w');
subplot(2,1,1); plot(wg, abs(H), 'LineWidth', 1.2); grid on; xlim([-pi pi]);
legend('|H_0|','|H_1|','|H_2|','|H_3|'); title('|H_k(\omega)|');
xlabel_pi_fractions(gca, 4);
subplot(2,1,2); plot(wg, sum(abs(H).^2, 2), 'LineWidth', 1.2); grid on;
xlim([-pi pi]); ylim([0 400]); title('\Sigma_k |H_k(\omega)|^2  (= 4\cdot84 = 336, flat)');
xlabel_pi_fractions(gca, 4);  xlabel('\omega (rad/sample)');
