// =========================================================================
// Lab 7 - Exercise 8: Analysis & Empirical Verification of 4 Linear
// Convolution Methods for x = rand(1, 126), g = rand(1, 126)
// =========================================================================
clear; clc;

fig_dir = "c:/Users/QUOC ANH PC/Downloads/Lab 7/figures/";

rand("seed", 2410053);
x = rand(1, 126);
g = rand(1, 126);

// METHOD 1: Direct linear convolution (length 251)
y1 = conv(x, g);

// METHOD 2: FFT with 120 zeros -> N = 246 < 251 (WRONG: time-domain aliasing!)
X2 = fft([x zeros(1, 120)]);
G2 = fft([g zeros(1, 120)]);
Y2 = X2 .* G2;
y2 = real(ifft(Y2));

// METHOD 3: FFT with 125 zeros -> N = 251 (VALID, PRIME length -> LEAST EFFICIENT)
X3 = fft([x zeros(1, 125)]);
G3 = fft([g zeros(1, 125)]);
Y3 = X3 .* G3;
y3 = real(ifft(Y3));

// METHOD 4: FFT with 130 zeros -> N = 256 = 2^8 (VALID, POWER OF 2 -> MOST EFFICIENT)
X4 = fft([x zeros(1, 130)]);
G4 = fft([g zeros(1, 130)]);
Y4 = X4 .* G4;
y4 = real(ifft(Y4));

mprintf("============================================================\n");
mprintf("[Exercise 8] Accuracy Verification (L = 126, M = 126, N_lin = 251)\n");
mprintf("  Length y1 (Method 1, conv)         : %d\n", length(y1));
mprintf("  Length y2 (Method 2, N=246)        : %d (MISSING 5 samples!)\n", length(y2));
mprintf("  Length y3 (Method 3, N=251 prime)  : %d\n", length(y3));
mprintf("  Length y4 (Method 4, N=256 = 2^8)  : %d (5 trailing zeros)\n", length(y4));

err_m2_first5 = max(abs(y2(1:5) - y1(1:5)));
err_m2_rest   = max(abs(y2(6:246) - y1(6:246)));
err_m2_wrap   = max(abs((y2(1:5) - y1(1:5)) - y1(247:251)));
err_m3        = max(abs(y3 - y1));
err_m4_valid  = max(abs(y4(1:251) - y1));
err_m4_tail   = max(abs(y4(252:256)));

mprintf("  Method 2 error on n=0..4 (aliased) : %.6f\n", err_m2_first5);
mprintf("  Method 2 error on n=5..245         : %.3e\n", err_m2_rest);
mprintf("  Check wrap-around (y2-y1)-y1(n+246): %.3e\n", err_m2_wrap);
mprintf("  Method 3 max |y3 - y1|             : %.3e\n", err_m3);
mprintf("  Method 4 max |y4(1:251) - y1|      : %.3e\n", err_m4_valid);
mprintf("  Method 4 max |y4(252:256)|         : %.3e\n", err_m4_tail);

// Runtime benchmark in Scilab (2000 trials per valid method)
n_trials = 2000;
// Warm-up
for r = 1:50
    tmp = conv(x, g);
    tmp = ifft(fft([x zeros(1,125)]) .* fft([g zeros(1,125)]));
    tmp = ifft(fft([x zeros(1,130)]) .* fft([g zeros(1,130)]));
end

tic();
for r = 1:n_trials
    yt = conv(x, g);
end
t1 = toc();

tic();
for r = 1:n_trials
    Xt = fft([x zeros(1, 125)]);
    Gt = fft([g zeros(1, 125)]);
    yt = ifft(Xt .* Gt);
end
t3 = toc();

tic();
for r = 1:n_trials
    Xt = fft([x zeros(1, 130)]);
    Gt = fft([g zeros(1, 130)]);
    yt = ifft(Xt .* Gt);
end
t4 = toc();

// Also benchmark direct manual convolution (explicit O(L*M) loop) vs built-in conv
mprintf("\n[Exercise 8] Scilab Empirical Runtime (%d iterations)\n", n_trials);
mprintf("  Method 1 (conv, N=251)       : %.4f s (%.4f ms/call)\n", t1, 1000*t1/n_trials);
mprintf("  Method 3 (FFT N=251, prime)  : %.4f s (%.4f ms/call)\n", t3, 1000*t3/n_trials);
mprintf("  Method 4 (FFT N=256 = 2^8)   : %.4f s (%.4f ms/call)\n", t4, 1000*t4/n_trials);
mprintf("  Speedup M4 vs M3             : %.2fx\n", t3 / t4);

// Theoretical complex / real arithmetic operation counts:
// Method 1 (Direct real linear conv): 126^2 = 15876 real mults, 125^2 = 15625 real adds -> 31,501 real ops
// Method 3 (Direct DFT for prime N=251, 3 transforms + 251 pointwise cmults):
//   cmult = 3*(251^2) + 251 = 189,254; cadd = 3*(251*250) = 188,250
//   real ops (4 rmult + 2 radd per cmult, 2 radd per cadd): 1,512,024 real ops
// Method 4 (Radix-2 FFT for N=256 = 2^8, 3 transforms + 256 pointwise cmults):
//   Standard complex FFT: cmult = 3*(128*8)+256 = 3,328; cadd = 3*(256*8) = 6,144
//   Exploiting real-valued inputs (2 real FFTs packed in 1 complex FFT + half-spectrum + 1 real IFFT):
//   ~1,664 cmult + 3,072 cadd -> ~16,128 real ops
ops_m1_real = 126^2 + 125^2;               // 31,501
ops_m3_cmul = 3 * 251^2 + 251;             // 189,254
ops_m3_cadd = 3 * 251 * 250;               // 188,250
ops_m3_real = 6 * ops_m3_cmul + 2 * ops_m3_cadd; // 1,512,024
ops_m4_cmul = 3 * (128 * 8) + 256;         // 3,328
ops_m4_cadd = 3 * (256 * 8);               // 6,144
ops_m4_real_std = 6 * ops_m4_cmul + 2 * ops_m4_cadd; // 32,256
ops_m4_real_opt = 6 * 1664 + 2 * 3072;     // 16,128 (real-input FFT optimization)

mprintf("\n[Exercise 8] Theoretical Arithmetic Counts\n");
mprintf("  Method 1 (Direct)     : 15,876 real mults, 15,625 real adds (Total: %d real ops)\n", ops_m1_real);
mprintf("  Method 3 (Prime 251)  : %d cmults, %d cadds (Total: %d real ops)\n", ops_m3_cmul, ops_m3_cadd, ops_m3_real);
mprintf("  Method 4 (Radix-2 256): %d cmults, %d cadds (Std: %d / Real-FFT: %d real ops)\n", ...
    ops_m4_cmul, ops_m4_cadd, ops_m4_real_std, ops_m4_real_opt);

// =========================================================================
// Plot 1: Time-Domain Aliasing in Method 2 vs Exact Methods 1/3/4
// =========================================================================
f1 = scf(108); clf(f1);
f1.visible = "off";
f1.axes_size = [1000, 680];
f1.background = -2;

n_all = 0:250;
subplot(2, 1, 1);
plot(n_all, y1, "b-");
plot(0:245, y2, "r--");
a = gca(); a.margins = [0.10, 0.05, 0.15, 0.20];
a.data_bounds = [0, 0; 255, max(y1)*1.12];
xgrid(color("gray80"));
title("$\text{Exercise 8: Exact Linear Convolution (M1/M3/M4) vs Aliased Method 2 (N=246)}$", "fontsize", 3);
xlabel("$n$", "fontsize", 3); ylabel("$y(n)$", "fontsize", 3);
legend(["$\text{Exact } y_1(n) \text{ (Methods 1, 3, 4)}$", "$\text{Method 2 } y_2(n) \text{ (N=246, WRONG)}$"], 1);

subplot(2, 1, 2);
n_zoom = 0:15;
err_zoom = y2(1:16) - y1(1:16);
wrap_tail = [y1(247:251), zeros(1, 11)];
plot2d3(n_zoom, err_zoom, style=5);
plot(n_zoom, err_zoom, "ro"); c1 = gce(); h_err = c1.children(1);
plot(n_zoom, wrap_tail, "bs"); c2 = gce(); h_wrap = c2.children(1);
a = gca(); a.margins = [0.10, 0.05, 0.15, 0.20];
a.data_bounds = [-0.5, -0.1; 15.5, max(err_zoom)*1.2];
xgrid(color("gray80"));
title("$\text{Exercise 8: Time-Domain Aliasing Error } y_2(n) - y_1(n) = y_1(n+246) \text{ for } n=0..4$", "fontsize", 3);
xlabel("$n$", "fontsize", 3); ylabel("$\text{Aliasing Error}$", "fontsize", 3);
legend([h_err, h_wrap], ["$y_2(n) - y_1(n)$", "$\text{Wrapped tail } y_1(n+246)$"], 1);

xs2png(f1, fig_dir + "ex8_aliasing_compare.png");
close(f1);

// =========================================================================
// Plot 2: Efficiency Comparison (Theoretical Complexity & Empirical Runtime)
// =========================================================================
f2 = scf(109); clf(f2);
f2.visible = "off";
f2.axes_size = [1000, 500];
f2.background = -2;

subplot(1, 2, 1);
vals_ops = [ops_m1_real, ops_m3_real, ops_m4_real_opt];
bar([1, 2, 3], log10(vals_ops), 0.5, "blue");
a = gca(); a.margins = [0.15, 0.06, 0.15, 0.20];
a.data_bounds = [0.3, 0; 3.7, 7.0];
a.x_ticks = tlist(["ticks", "locations", "labels"], [1; 2; 3], ["M1 (conv)"; "M3 (N=251)"; "M4 (N=256)"]);
xgrid(color("gray80"));
title("$\text{Theoretical Cost: } \log_{10}(\text{Real Arithmetic Ops})$", "fontsize", 3);
xlabel("$\text{Valid Method}$", "fontsize", 3);
ylabel("$\log_{10}(\text{Real Ops})$", "fontsize", 3);

subplot(1, 2, 2);
ms_per_call = [1000*t1/n_trials, 1000*t3/n_trials, 1000*t4/n_trials];
bar([1, 2, 3], ms_per_call, 0.5, "red");
a = gca(); a.margins = [0.15, 0.06, 0.15, 0.20];
a.data_bounds = [0.3, 0; 3.7, max(ms_per_call)*1.25];
a.x_ticks = tlist(["ticks", "locations", "labels"], [1; 2; 3], ["M1 (conv)"; "M3 (N=251)"; "M4 (N=256)"]);
xgrid(color("gray80"));
title("$\text{Empirical Scilab Runtime (ms / call, 2000 trials)}$", "fontsize", 3);
xlabel("$\text{Valid Method}$", "fontsize", 3);
ylabel("$\text{Time (ms)}$", "fontsize", 3);

xs2png(f2, fig_dir + "ex8_efficiency.png");
close(f2);
mprintf("\nSaved ex8_aliasing_compare.png and ex8_efficiency.png\n");
