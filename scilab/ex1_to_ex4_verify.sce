// =========================================================================
// Lab 7 - Exercises 1 to 4: Numerical Verification & Visualization
// Course: Digital Signal Processing (CO2036) - HCMUT - HK261
// Student: Duong Quoc Anh (2410053)
// =========================================================================
clear; clc;

fig_dir = "c:/Users/QUOC ANH PC/Downloads/Lab 7/figures/";

mprintf("============================================================\n");
mprintf("LAB 7 - EXERCISES 1 TO 4 NUMERICAL VERIFICATION\n");
mprintf("============================================================\n");

// -------------------------------------------------------------------------
// Exercise 1(a): 2-point DFT of x = [20, 5]
// -------------------------------------------------------------------------
x1a = [20, 5];
X1a_fft = fft(x1a);
X1a_hand = [25, 15];
err1a = max(abs(X1a_fft - X1a_hand));
mprintf("\n[Exercise 1a] x = [20, 5]\n");
mprintf("  Hand DFT : [%.1f, %.1f]\n", X1a_hand(1), X1a_hand(2));
mprintf("  Scilab   : [%.1f, %.1f]\n", real(X1a_fft(1)), real(X1a_fft(2)));
mprintf("  Max err  : %.3e\n", err1a);

// -------------------------------------------------------------------------
// Exercise 1(b): 4-point DFT of x = [3, 2, 5, 1]
// -------------------------------------------------------------------------
x1b = [3, 2, 5, 1];
X1b_fft = fft(x1b);
X1b_hand = [11, -2 - %i, 5, -2 + %i];
err1b = max(abs(X1b_fft - X1b_hand));
mprintf("\n[Exercise 1b] x = [3, 2, 5, 1]\n");
for k = 0:3
    mprintf("  k=%d: Hand = %6.2f %+6.2fj | Scilab = %6.2f %+6.2fj\n", ...
        k, real(X1b_hand(k+1)), imag(X1b_hand(k+1)), ...
        real(X1b_fft(k+1)), imag(X1b_fft(k+1)));
end
mprintf("  Max err  : %.3e\n", err1b);

// -------------------------------------------------------------------------
// Exercise 2: 9-point real signal DFT conjugate symmetry
// -------------------------------------------------------------------------
X2 = zeros(1, 9);
X2(0+1) = 3.1;
X2(2+1) = 2.5 + 4.6*%i;
X2(4+1) = -1.7 + 5.2*%i;
X2(6+1) = 9.3 + 6.3*%i;
X2(8+1) = 5.5 - 8.0*%i;

// Missing odd samples via X(k) = conj(X(N-k)), N = 9
X2(1+1) = conj(X2(8+1)); // 5.5 + 8.0j
X2(3+1) = conj(X2(6+1)); // 9.3 - 6.3j
X2(5+1) = conj(X2(4+1)); // -1.7 - 5.2j
X2(7+1) = conj(X2(2+1)); // 2.5 - 4.6j

x2_rec = ifft(X2);
max_imag_x2 = max(abs(imag(x2_rec)));
mprintf("\n[Exercise 2] 9-point real signal DFT reconstruction\n");
for k = 0:8
    mprintf("  X(%d) = %6.2f %+6.2fj\n", k, real(X2(k+1)), imag(X2(k+1)));
end
mprintf("  Reconstructed x(n) = ");
for n = 0:8
    mprintf("%.4f ", real(x2_rec(n+1)));
end
mprintf("\n  Max |Im{x(n)}| = %.3e (confirms x(n) is purely real)\n", max_imag_x2);

// -------------------------------------------------------------------------
// Exercise 3: 5-point DFT circular frequency shift g(n) = W5^(-2n) x(n)
// -------------------------------------------------------------------------
X3 = [5, 6, 1, 2, 9];
N3 = 5;
n3 = 0:N3-1;
x3 = ifft(X3);
W5 = exp(-%i * 2 * %pi / N3);
g3 = (W5 .^ (-2 * n3)) .* x3;
G3_fft = fft(g3);
G3_hand = [2, 9, 5, 6, 1];
err3 = max(abs(G3_fft - G3_hand));
mprintf("\n[Exercise 3] g(n) = W_5^(-2n) x(n)\n");
mprintf("  X(k)     : [%d, %d, %d, %d, %d]\n", X3(1), X3(2), X3(3), X3(4), X3(5));
mprintf("  Hand G(k): [%d, %d, %d, %d, %d]\n", G3_hand(1), G3_hand(2), G3_hand(3), G3_hand(4), G3_hand(5));
mprintf("  FFT G(k) : [%.2f, %.2f, %.2f, %.2f, %.2f]\n", ...
    real(G3_fft(1)), real(G3_fft(2)), real(G3_fft(3)), real(G3_fft(4)), real(G3_fft(5)));
mprintf("  Max err  : %.3e\n", err3);

// -------------------------------------------------------------------------
// Exercise 4: 4-point circular convolution of g and h
// -------------------------------------------------------------------------
g4 = [1, 2, 1, -1];
h4 = [0, 1/3, -1/3, 1/3];
N4 = 4;
y4_direct = zeros(1, N4);
for n = 0:N4-1
    s = 0;
    for m = 0:N4-1
        idx = modulo(n - m + N4, N4);
        s = s + g4(m+1) * h4(idx+1);
    end
    y4_direct(n+1) = s;
end
y4_fft = real(ifft(fft(g4) .* fft(h4)));
y4_hand = [0, 1, 0, 0];
err4_dir = max(abs(y4_direct - y4_hand));
err4_fft = max(abs(y4_fft - y4_hand));
mprintf("\n[Exercise 4] 4-point circular convolution\n");
mprintf("  G(k) = "); disp(fft(g4));
mprintf("  H(k) = "); disp(fft(h4));
mprintf("  Hand y(n)   : [%.2f, %.2f, %.2f, %.2f]\n", y4_hand(1), y4_hand(2), y4_hand(3), y4_hand(4));
mprintf("  Direct y(n) : [%.4f, %.4f, %.4f, %.4f] (err=%.3e)\n", ...
    y4_direct(1), y4_direct(2), y4_direct(3), y4_direct(4), err4_dir);
mprintf("  FFT y(n)    : [%.4f, %.4f, %.4f, %.4f] (err=%.3e)\n", ...
    y4_fft(1), y4_fft(2), y4_fft(3), y4_fft(4), err4_fft);

// =========================================================================
// Plot 1: Exercises 1(b) & 2
// =========================================================================
f1 = scf(101); clf(f1);
f1.visible = "off";
f1.axes_size = [1000, 680];
f1.background = -2;

k1 = 0:3;
subplot(2, 2, 1);
plot2d3(k1, abs(X1b_fft), style=2);
plot(k1, abs(X1b_fft), "bo");
a = gca(); a.margins = [0.13, 0.06, 0.14, 0.18];
a.data_bounds = [-0.5, 0; 3.5, 12.5];
xgrid(color("gray80"));
title("$\text{Ex 1(b): Magnitude } |X(k)| \text{ of } x=[3,2,5,1]$", "fontsize", 3);
xlabel("$k$", "fontsize", 3); ylabel("$|X(k)|$", "fontsize", 3);

subplot(2, 2, 2);
ph1 = atan(imag(X1b_fft), real(X1b_fft));
plot2d3(k1, ph1, style=5);
plot(k1, ph1, "ro");
a = gca(); a.margins = [0.13, 0.06, 0.14, 0.18];
a.data_bounds = [-0.5, -%pi; 3.5, %pi];
xgrid(color("gray80"));
title("$\text{Ex 1(b): Phase } \angle X(k) \text{ (rad)}$", "fontsize", 3);
xlabel("$k$", "fontsize", 3); ylabel("$\angle X(k)\text{ (rad)}$", "fontsize", 3);

k2 = 0:8;
subplot(2, 2, 3);
plot2d3(k2, abs(X2), style=2);
plot(k2, abs(X2), "bo");
a = gca(); a.margins = [0.13, 0.06, 0.14, 0.18];
a.data_bounds = [-0.5, 0; 8.5, 13];
xgrid(color("gray80"));
title("$\text{Ex 2: Full 9-Point DFT Magnitude } |X(k)|$", "fontsize", 3);
xlabel("$k$", "fontsize", 3); ylabel("$|X(k)|$", "fontsize", 3);

subplot(2, 2, 4);
plot2d3(k2, real(x2_rec), style=3);
plot(k2, real(x2_rec), "go");
a = gca(); a.margins = [0.13, 0.06, 0.14, 0.18];
a.data_bounds = [-0.5, -5; 8.5, 6];
xgrid(color("gray80"));
title("$\text{Ex 2: Reconstructed Real Signal } x(n) = \mathrm{IDFT}\{X(k)\}$", "fontsize", 3);
xlabel("$n$", "fontsize", 3); ylabel("$x(n)$", "fontsize", 3);

xs2png(f1, fig_dir + "ex1_ex2_dft.png");
close(f1);

// =========================================================================
// Plot 2: Exercises 3 & 4
// =========================================================================
f2 = scf(102); clf(f2);
f2.visible = "off";
f2.axes_size = [1000, 680];
f2.background = -2;

k3 = 0:4;
subplot(2, 2, 1);
plot2d3(k3, X3, style=2);
plot(k3, X3, "bo");
a = gca(); a.margins = [0.13, 0.06, 0.14, 0.18];
a.data_bounds = [-0.5, 0; 4.5, 10.5];
xgrid(color("gray80"));
title("$\text{Ex 3: Original DFT } X(k) = [5,6,1,2,9]$", "fontsize", 3);
xlabel("$k$", "fontsize", 3); ylabel("$X(k)$", "fontsize", 3);

subplot(2, 2, 2);
plot2d3(k3, real(G3_fft), style=5);
plot(k3, real(G3_fft), "ro");
a = gca(); a.margins = [0.13, 0.06, 0.14, 0.18];
a.data_bounds = [-0.5, 0; 4.5, 10.5];
xgrid(color("gray80"));
title("$\text{Ex 3: Shifted DFT } G(k) = X((k-2))_5 = [2,9,5,6,1]$", "fontsize", 3);
xlabel("$k$", "fontsize", 3); ylabel("$G(k)$", "fontsize", 3);

n4 = 0:3;
subplot(2, 2, 3);
plot2d3(n4 - 0.08, g4, style=2);
plot(n4 - 0.08, g4, "bo"); c1 = gce(); h_g = c1.children(1);
plot2d3(n4 + 0.08, h4, style=5);
plot(n4 + 0.08, h4, "rs"); c2 = gce(); h_h = c2.children(1);
a = gca(); a.margins = [0.13, 0.06, 0.14, 0.18];
a.data_bounds = [-0.5, -1.3; 3.5, 2.4];
xgrid(color("gray80"));
title("$\text{Ex 4: Input Sequences } g(n) \text{ and } h(n)$", "fontsize", 3);
xlabel("$n$", "fontsize", 3); ylabel("$\text{Amplitude}$", "fontsize", 3);
legend([h_g, h_h], ["$g(n)$", "$h(n)$"], 1);

subplot(2, 2, 4);
plot2d3(n4, y4_fft, style=3);
plot(n4, y4_fft, "go");
a = gca(); a.margins = [0.13, 0.06, 0.14, 0.18];
a.data_bounds = [-0.5, -0.2; 3.5, 1.3];
xgrid(color("gray80"));
title("$\text{Ex 4: Circular Convolution } y(n) = g \circledast_4 h = [0,1,0,0]$", "fontsize", 3);
xlabel("$n$", "fontsize", 3); ylabel("$y(n)$", "fontsize", 3);

xs2png(f2, fig_dir + "ex3_ex4_props.png");
close(f2);
mprintf("\nSaved ex1_ex2_dft.png and ex3_ex4_props.png\n");
