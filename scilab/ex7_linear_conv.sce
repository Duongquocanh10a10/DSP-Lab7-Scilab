// =========================================================================
// Lab 7 - Exercise 7: Linear Convolution via FFT with Zero-Padding
// Handles unequal-length sequences and verifies against Scilab conv/convol
// =========================================================================
clear; clc;

fig_dir = "c:/Users/QUOC ANH PC/Downloads/Lab 7/figures/";

// Linear convolution of arbitrary-length sequences x and h using FFT + zero-padding
function y = lconv_fft(x, h)
    x = matrix(x, 1, -1);
    h = matrix(h, 1, -1);
    L = length(x);
    M = length(h);
    N_lin = L + M - 1;
    // Pad to next power of 2 >= N_lin for optimal radix-2 FFT efficiency
    N_fft = 2 ^ ceil(log2(N_lin));
    x_pad = [x, zeros(1, N_fft - L)];
    h_pad = [h, zeros(1, N_fft - M)];
    y_full = ifft(fft(x_pad) .* fft(h_pad));
    y = y_full(1:N_lin);
    if isreal(x) & isreal(h) then
        y = real(y);
    end
endfunction

mprintf("============================================================\n");
mprintf("[Exercise 7] Linear Convolution via FFT vs Scilab conv\n");

// Test 1: Short unequal-length sequences (L=5, M=3 -> N_lin=7)
x1 = [1, 2, 3, 4, 2];
h1 = [1, -1, 0.5];
y1_fft  = lconv_fft(x1, h1);
y1_conv = conv(x1, h1);
y1_cvol = convol(x1, h1);
mprintf("  Test 1 (L=5, M=3, N_lin=7):\n");
mprintf("    lconv_fft : "); disp(y1_fft);
mprintf("    conv      : "); disp(y1_conv);
mprintf("    max |lconv_fft - conv|   = %.3e\n", max(abs(y1_fft - y1_conv)));
mprintf("    max |lconv_fft - convol| = %.3e\n", max(abs(y1_fft - y1_cvol)));

// Test 2: Longer random unequal-length sequences (L=45, M=28 -> N_lin=72)
rand("seed", 2410053);
x2 = rand(1, 45) - 0.5;
h2 = rand(1, 28) - 0.5;
y2_fft  = lconv_fft(x2, h2);
y2_conv = conv(x2, h2);
err2 = max(abs(y2_fft - y2_conv));
mprintf("  Test 2 (L=45, M=28, N_lin=72): max |lconv_fft - conv| = %.3e\n", err2);

// Test 3: Complex unequal-length sequences (L=7, M=4 -> N_lin=10)
x3 = (rand(1, 7) - 0.5) + %i * (rand(1, 7) - 0.5);
h3 = (rand(1, 4) - 0.5) + %i * (rand(1, 4) - 0.5);
y3_fft  = lconv_fft(x3, h3);
y3_conv = conv(x3, h3);
err3 = max(abs(y3_fft - y3_conv));
mprintf("  Test 3 (Complex L=7, M=4)    : max |lconv_fft - conv| = %.3e\n", err3);

// Visualization on Test 2
n2 = 0:length(y2_fft)-1;
f = scf(107); clf(f);
f.visible = "off";
f.axes_size = [980, 640];
f.background = -2;

subplot(2, 1, 1);
plot2d3(n2, y2_conv, style=2);
plot(n2, y2_conv, "bo"); c1 = gce(); h_conv = c1.children(1);
plot(n2, y2_fft, "rx");  c2 = gce(); h_fft  = c2.children(1);
a = gca(); a.margins = [0.10, 0.05, 0.15, 0.20];
xgrid(color("gray80"));
title("$\text{Exercise 7: Linear Convolution (L=45, M=28, } N_{\mathrm{lin}}=72,\; N_{\mathrm{FFT}}=128)$", "fontsize", 3);
xlabel("$n$", "fontsize", 3); ylabel("$y(n)$", "fontsize", 3);
legend([h_conv, h_fft], ["$\text{Scilab built-in } \mathrm{conv}(x,h)$", "$\text{Zero-padded FFT } \mathrm{lconv\_fft}(x,h)$"], 1);

subplot(2, 1, 2);
diff2 = abs(y2_fft - y2_conv);
plot2d3(n2, diff2, style=5);
plot(n2, diff2, "ro");
a = gca(); a.margins = [0.10, 0.05, 0.15, 0.20];
xgrid(color("gray80"));
title("$\text{Exercise 7: Absolute Error } |y_{\mathrm{FFT}}(n) - y_{\mathrm{conv}}(n)| \text{ (Machine Precision)}$", "fontsize", 3);
xlabel("$n$", "fontsize", 3); ylabel("$\text{Error}$", "fontsize", 3);

xs2png(f, fig_dir + "ex7_linear_conv.png");
close(f);
mprintf("Saved ex7_linear_conv.png\n");
