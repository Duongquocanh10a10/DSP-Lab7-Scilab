# DSP Lab 7 — Discrete Fourier Transform (DFT) & FFT in Scilab

- **Môn học:** Xử lý Tín hiệu Số (CO2036) — Trường Đại học Bách Khoa, ĐHQG-HCM
- **Học kỳ:** HK261
- **Sinh viên:** Dương Quốc Anh — MSSV: `2410053`
- **Phần mềm:** Scilab 2026.1.0

## Cấu trúc thư mục

```text
.
├── HK261_Report_L01_Lab7_2410053.pdf   # Báo cáo hoàn chỉnh nộp BKeL
├── HK261_Report_L01_Lab7_2410053.tex   # Mã nguồn LaTeX (chuẩn Overleaf)
├── scilab/
│   ├── run_all.sce                     # Chạy toàn bộ 5 script kiểm chứng & vẽ hình
│   ├── ex1_to_ex4_verify.sce           # Kiểm chứng Bài 1, 2, 3, 4 (DFT, đối xứng, dịch tần số, tích chập vòng)
│   ├── ex5_dft_sine.sce                # Bài 5: Tín hiệu hình sin 20 điểm và phổ DFT
│   ├── ex6_circular_conv.sce           # Bài 6: Hai hàm cconv_fft & cconv_direct
│   ├── ex7_linear_conv.sce             # Bài 7: Hàm lconv_fft dùng zero-padding so với conv
│   └── ex8_conv_methods.sce            # Bài 8: So sánh 4 phương pháp tích chập tuyến tính (aliasing & hiệu năng)
└── figures/
    ├── ex1_ex2_dft.png
    ├── ex3_ex4_props.png
    ├── ex5_signal_and_dft.png
    ├── ex6_circular_conv.png
    ├── ex7_linear_conv.png
    ├── ex8_aliasing_compare.png
    └── ex8_efficiency.png
```

## Hướng dẫn chạy lại trên Scilab 2026.1.0

```powershell
& "D:\scilab-2026.1.0\bin\WScilex-cli.exe" -nb -f "scilab\run_all.sce"
```

## Tóm tắt kết quả chính

| Bài | Nội dung | Kết quả / Sai số kiểm chứng Scilab |
|---|---|---|
| Bài 1(a) | DFT 2 điểm $x=[20, 5]$ | $X=[25, 15]$ (`err = 0`) |
| Bài 1(b) | DFT 4 điểm $x=[3, 2, 5, 1]$ | $X=[11, -2-j, 5, -2+j]$ (`err = 0`) |
| Bài 2 | Khôi phục mẫu lẻ DFT 9 điểm tín hiệu thực | $X(1)=5.5+8.0j,\; X(3)=9.3-6.3j,\; X(5)=-1.7-5.2j,\; X(7)=2.5-4.6j$ (`max\|Im(x)\| = 0`) |
| Bài 3 | Dịch tần số vòng $g(n)=W_5^{-2n}x(n)$ | $G=[2, 9, 5, 6, 1]$ (`err = 1.94e-15`) |
| Bài 4 | Tích chập vòng 4 điểm $g \circledast_4 h$ | $y=[0, 1, 0, 0]$ (`err = 0`) |
| Bài 5 | $x(n)=\sin(4\pi n/20)$, $N=20$ | $X(2)=-10j,\; X(18)=+10j$, còn lại $0$ (`err = 2.81e-15`) |
| Bài 6 | `cconv_fft` vs `cconv_direct` | Khớp tới $3.34\times 10^{-16}$ trên cả dãy thực và phức |
| Bài 7 | `lconv_fft` (zero-padding) vs `conv` | Khớp tới $4.44\times 10^{-16}$ cho hai dãy khác độ dài |
| Bài 8 | Phân tích 4 phương pháp tích chập ($L=126$) | **M2 sai** ($N=246<251$, aliasing 5 mẫu đầu); **M3 kém nhất** ($N=251$ nguyên tố); **M4 tối ưu nhất** ($N=256=2^8$, nhanh hơn M3 `2.88x`) |
