// =========================================================================
// Lab 7 - Exercise 5: 20-Point Sinusoid and Its Analytical vs FFT DFT
// x(n) = sin(2*pi*2*n / N), 0 <= n <= N-1, N = 20
// =========================================================================
clear; clc;

fig_dir = "c:/Users/QUOC ANH PC/Downloads/Lab 7/figures/";

N = 20;
n = 0:N-1;
k = 0:N-1;

x = sin(2 * %pi * 2 * n / N);
X_fft = fft(x);

// Analytical DFT: X(2) = -10j, X(18) = +10j, 0 elsewhere
X_ana = zeros(1, N);
X_ana(2 + 1)  = -10 * %i;
X_ana(18 + 1) =  10 * %i;

err_max = max(abs(X_fft - X_ana));
mprintf("============================================================\n");
mprintf("[Exercise 5] x(n) = sin(2*pi*2*n/20), N = 20\n");
mprintf("  X_fft(2)  = %8.4f %+8.4fj (Analytical: 0 - 10j)\n", real(X_fft(3)), imag(X_fft(3)));
mprintf("  X_fft(18) = %8.4f %+8.4fj (Analytical: 0 + 10j)\n", real(X_fft(19)), imag(X_fft(19)));
mprintf("  Max |X_fft - X_ana| over k=0..19 : %.3e\n", err_max);

// Mask phase where |X(k)| < 1e-10
magX = abs(X_fft);
phX = atan(imag(X_fft), real(X_fft));
phX_clean = phX;
phX_clean(magX < 1e-10) = 0;

f = scf(105); clf(f);
f.visible = "off";
f.axes_size = [980, 760];
f.background = -2;

subplot(3, 1, 1);
plot2d3(n, x, style=2);
plot(n, x, "bo");
// Dashed continuous envelope for visual clarity
n_fine = linspace(0, 19, 400);
plot(n_fine, sin(2 * %pi * 2 * n_fine / N), "b--");
a = gca(); a.margins = [0.10, 0.05, 0.20, 0.22];
a.data_bounds = [-0.5, -1.25; 19.5, 1.25];
xgrid(color("gray80"));
title("$\text{Exercise 5(a): Signal } x(n) = \sin(4\pi n / 20),\; 0 \le n \le 19$", "fontsize", 3);
xlabel("$n$", "fontsize", 3); ylabel("$x(n)$", "fontsize", 3);

subplot(3, 1, 2);
plot2d3(k, magX, style=5);
plot(k, magX, "ro");
a = gca(); a.margins = [0.10, 0.05, 0.16, 0.22];
a.data_bounds = [-0.5, 0; 19.5, 11.8];
xgrid(color("gray80"));
title("$\text{Exercise 5(b): DFT Magnitude } |X(k)| \text{ (Nonzero at } k=2, 18 \text{ with } |X|=10)$", "fontsize", 3);
xlabel("$k$", "fontsize", 3); ylabel("$|X(k)|$", "fontsize", 3);

subplot(3, 1, 3);
idx_nz = find(magX >= 1e-10);
plot2d3(k, phX_clean, style=3);
plot(k(idx_nz), phX_clean(idx_nz), "gs");
a = gca(); a.margins = [0.10, 0.05, 0.16, 0.22];
a.data_bounds = [-0.5, -2.0; 19.5, 2.0];
xgrid(color("gray80"));
title("$\text{Exercise 5(b): DFT Phase } \angle X(k) \text{ (rad, } -\pi/2 \text{ at } k=2,\; +\pi/2 \text{ at } k=18)$", "fontsize", 3);
xlabel("$k$", "fontsize", 3); ylabel("$\angle X(k)\text{ (rad)}$", "fontsize", 3);

xs2png(f, fig_dir + "ex5_signal_and_dft.png");
close(f);
mprintf("Saved ex5_signal_and_dft.png\n");
