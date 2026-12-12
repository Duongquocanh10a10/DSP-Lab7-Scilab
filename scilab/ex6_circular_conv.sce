// =========================================================================
// Lab 7 - Exercise 6: Circular Convolution Property Verification in Scilab
// Two functions: cconv_fft(x, h) via DFT/FFT and cconv_direct(x, h) direct
// =========================================================================
clear; clc;

fig_dir = "c:/Users/QUOC ANH PC/Downloads/Lab 7/figures/";

// Function 1: Circular convolution using DFT (FFT / IFFT)
function y = cconv_fft(x, h)
    x = matrix(x, 1, -1);
    h = matrix(h, 1, -1);
    if length(x) <> length(h) then
        error("cconv_fft: Input sequences must have equal length.");
    end
    y = ifft(fft(x) .* fft(h));
    if isreal(x) & isreal(h) then
        y = real(y);
    end
endfunction

// Function 2: Circular convolution computed directly in the time domain
function y = cconv_direct(x, h)
    x = matrix(x, 1, -1);
    h = matrix(h, 1, -1);
    N = length(x);
    if length(h) <> N then
        error("cconv_direct: Input sequences must have equal length.");
    end
    y = zeros(1, N);
    for n = 0:N-1
        acc = 0;
        for m = 0:N-1
            idx = modulo(n - m + N, N) + 1;
            acc = acc + x(m + 1) * h(idx);
        end
        y(n + 1) = acc;
    end
endfunction

mprintf("============================================================\n");
mprintf("[Exercise 6] Circular Convolution: Direct vs FFT\n");

// Test 1: Exercise 4 sequences (N = 4)
g1 = [1, 2, 1, -1];
h1 = [0, 1/3, -1/3, 1/3];
y1_fft = cconv_fft(g1, h1);
y1_dir = cconv_direct(g1, h1);
err1 = max(abs(y1_fft - y1_dir));
mprintf("  Test 1 (Ex 4, N=4)        : max |y_fft - y_dir| = %.3e\n", err1);

// Test 2: Random real sequences (N = 16)
rand("seed", 2410053);
x2 = rand(1, 16) - 0.5;
h2 = rand(1, 16) - 0.5;
y2_fft = cconv_fft(x2, h2);
y2_dir = cconv_direct(x2, h2);
err2 = max(abs(y2_fft - y2_dir));
mprintf("  Test 2 (Random real, N=16): max |y_fft - y_dir| = %.3e\n", err2);

// Test 3: Complex sequences (N = 8)
x3 = (rand(1, 8) - 0.5) + %i * (rand(1, 8) - 0.5);
h3 = (rand(1, 8) - 0.5) + %i * (rand(1, 8) - 0.5);
y3_fft = cconv_fft(x3, h3);
y3_dir = cconv_direct(x3, h3);
err3 = max(abs(y3_fft - y3_dir));
mprintf("  Test 3 (Complex, N=8)     : max |y_fft - y_dir| = %.3e\n", err3);

// Visualization on Test 2 (N = 16)
n2 = 0:15;
f = scf(106); clf(f);
f.visible = "off";
f.axes_size = [980, 640];
f.background = -2;

subplot(2, 1, 1);
plot2d3(n2, y2_dir, style=2);
plot(n2, y2_dir, "bo"); c1 = gce(); h_dir = c1.children(1);
plot(n2, y2_fft, "rx"); c2 = gce(); h_fft = c2.children(1);
a = gca(); a.margins = [0.10, 0.05, 0.15, 0.20];
xgrid(color("gray80"));
title("$\text{Exercise 6: Circular Convolution (N=16) — Direct vs FFT Method}$", "fontsize", 3);
xlabel("$n$", "fontsize", 3); ylabel("$y(n)$", "fontsize", 3);
legend([h_dir, h_fft], ["$\text{Direct time-domain}$", "$\text{FFT-based } \mathrm{IFFT}(X \cdot H)$"], 1);

subplot(2, 1, 2);
diff2 = abs(y2_fft - y2_dir);
plot2d3(n2, diff2, style=5);
plot(n2, diff2, "ro");
a = gca(); a.margins = [0.10, 0.05, 0.15, 0.20];
xgrid(color("gray80"));
title("$\text{Exercise 6: Absolute Difference } |y_{\mathrm{FFT}}(n) - y_{\mathrm{direct}}(n)| \text{ (Machine Precision)}$", "fontsize", 3);
xlabel("$n$", "fontsize", 3); ylabel("$\text{Error}$", "fontsize", 3);

xs2png(f, fig_dir + "ex6_circular_conv.png");
close(f);
mprintf("Saved ex6_circular_conv.png\n");
