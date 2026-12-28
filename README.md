# dsa-lab

Mô hình đồ chơi **exact** (lõi số hữu tỉ `fractions.Fraction`; float chỉ ở
chỗ ghi rõ: hệ số Fourier `arctan`, trị riêng Jacobi, power iteration) về
**source iteration (SI) + diffusion synthetic acceleration (DSA)** cho bài
toán vận chuyển bức xạ tán xạ đẳng hướng: tỉ số tán xạ $c$, rò rỉ qua biên
miền bị chặn so với môi trường vô hạn/tuần hoàn, hiệu chỉnh khuếch tán khử
mode lỗi trơn, hệ số biến thiên theo không gian, đuôi hiệu chỉnh kiểu
spherical harmonics $\sim 1/N$, năng lượng mở rộng ra exterior hấp thụ
thuần, và thang coercivity theo $\sigma_t$.

Lấy cảm hứng từ abstract của arXiv:2612.40690, *"Convergence of diffusion
synthetic acceleration in several space dimensions"* (Matthias Schlottbom,
nộp 24/12/2026): ở mức liên tục với điều kiện biên inflow, bán kính phổ
trên mọi miền lồi bị chặn (tới 3 chiều, $\sigma_t$ hằng) nhỏ nghiêm ngặt
hơn tốc độ Fourier của môi trường vô hạn đồng nhất; vẫn đúng khi
$\sigma_s$ biến thiên, với bán kính phổ $\le 0{,}2247$ lần cận trên của tỉ
số tán xạ; hạng tử biên trong dạng even-parity bằng năng lượng cực tiểu
của mở rộng ra exterior hấp thụ thuần; tốc độ Fourier là cận tối ưu đều
theo miền; hiệu chỉnh spherical harmonics bậc chẵn $\le N$ decay như
$1/N$; coercivity đều theo tỉ số tán xạ tới 1 với hằng số bậc tối ưu
$\sigma_t^{-2}$ khi tán xạ thuần và $\sigma_t\to\infty$; $\sigma_t$ biến
thiên bị chặn hai phía thì bán kính phổ nhỏ nghiêm ngặt hơn cận trên tỉ
số tán xạ, với cận tường minh theo tỉ số hai cận.

**Lab này không tái lập toán tử, chứng minh hay hằng số của bài báo**
(chỉ đọc abstract). Nó tự hình thức hoá các cơ chế abstract nêu tên trên
lưới hữu tỉ nhỏ, liệt kê toàn bộ (census, không ngẫu nhiên). Hằng số đồ
chơi dưới đây (vd cực đại Fourier $0{,}322$) là của toán tử đồ chơi,
**không** so trực tiếp được với $0{,}2247$ của bài báo.

## Thiết lập đồ chơi

- Kernel tán xạ miền bị chặn: $K_{ij}=\frac{1-r}{1+r}r^{|i-j|}$ trên $n$
  ô — kernel đường thẳng vô hạn chuẩn hoá tổng hàng $=1$ rồi cắt vào miền
  bị chặn, nên mọi tổng hàng $<1$ và phần hụt là rò rỉ biên. $r$ là hệ số
  truyền qua một ô ($r$ nhỏ = ô dày quang học, kernel cục bộ; $r\to1$ =
  ô mỏng, khối lượng trải ra ngoài miền). Bản tuần hoàn (vòng) có mọi
  tổng hàng đúng $=1$.
- SI: toán tử truyền lỗi $cK$. DSA đồ chơi: $(I-G)cK$ với
  $G=(I+\frac13 L)^{-1}$, $L$ Laplacian đồ thị đường — quét một bước rồi
  trừ hiệu chỉnh khuếch tán $G$ áp lên lỗi đã quét. $G$ giữ nguyên hằng
  số nên $(I-G)$ khử phần trơn của lỗi.
- Fourier môi trường vô hạn (float): $\omega_{SI}(\lambda)=
  c\,\arctan\lambda/\lambda$; DSA đồ chơi nhân thêm ký hiệu của $(I-G)$,
  $\frac{a\lambda^2}{1+a\lambda^2}$ với $a=1/3$.
- Hệ số biến thiên: hàng $i$ nhân tỉ số tán xạ riêng $c_i$.
- Đuôi hiệu chỉnh: $\sum_{2m>N}1/(2m)^2$ exact từng phần; năng lượng mở
  rộng exterior: chuỗi hình học tỉ số $\rho$ cho năng lượng tối ưu
  $(1-\rho)x_0^2$ mỗi phía so với $x_0^2$ của mở rộng 0.

## Phát hiện chính (kiểm chứng bằng test + benchmark)

1. **Miền bị chặn luôn nhanh hơn môi trường vô hạn, và khoảng cách đóng
   dần khi miền lớn**: $r=1/2$, tổng hàng lớn nhất $1/2, 3/4, 15/16,
   0{,}996$ tại $n=2,4,8,16$ và $\rho(K)=0{,}500, 0{,}695, 0{,}857,
   0{,}948$ — tiến về $1$ (giá trị tuần hoàn/vô hạn, ở đó $\rho(cK)=c$
   exact vì vector hằng là vector riêng) nhưng không bao giờ chạm.
2. **Ô mỏng rò rỉ thắng cả tán xạ**: $n=8$, $\rho(K)$ giảm đơn điệu
   $1 \to 0{,}955 \to 0{,}857 \to 0{,}623 \to 0{,}326 \to 0{,}039$ khi
   $r=0, 1/4, 1/2, 3/4, 9/10, 99/100$. Bài toán khó cho SI là ô dày
   quang học + $c$ gần 1, không phải ô mỏng.
3. **DSA đồ chơi thắng SI ở mọi census**: 64 tổ hợp
   $n\in\{4,6,8,12\}$, $r\in\{1/4,1/2,3/4,9/10\}$,
   $c\in\{1/2,9/10,99/100,1\}$ đều có $\rho_{DSA}<\rho_{SI}$, tỉ số xấu
   nhất $0{,}237$. Vd $n=8, r=1/2, c=99/100$: $0{,}849 \to 0{,}079$.
4. **DSA giết mode trơn, mode dao động là phần còn lại**: một bước,
   $n=8, r=1/2, c=1$: lỗi hằng $\|e\|=2{,}83 \to$ SI $2{,}38$, DSA
   $0{,}062$; lỗi ramp $1{,}69 \to 1{,}30$ vs $0{,}042$; lỗi xen kẽ dấu
   $2{,}83 \to 0{,}404$ vs $0{,}176$ — mode xen kẽ là mode DSA kém nhất
   tương đối, đúng chỗ SI tự nó đã damping tốt.
5. **Fourier: cực đại DSA đồ chơi $0{,}322\,c$ tại $\lambda\approx2{,}37$,
   tỉ lệ tuyến tính theo $c$ exact** (vị trí cực đại không đổi theo $c$).
   Số vòng tới $10^{-10}$: SI $34/219/2292/23015/$không hội tụ tại
   $c=0{,}5/0{,}9/0{,}99/0{,}999/1$; DSA đồ chơi $13/19/21/21/21$ — chi
   phí gần như không nhạy với $c$ kể cả tán xạ thuần.
6. **Hệ số khuếch tán $a$ không phải núm vặn tự do trong đồ chơi này**:
   cực đại Fourier giảm khi $a$ giảm ($0{,}492$ tại $a=4/3$ xuống
   $0{,}190$ tại $a=1/12$) nhưng $a\to0$ làm $G\to I$, tức "hiệu chỉnh"
   trừ gần như toàn bộ lỗi — suy biến, không vật lý. $a=1/3$ cố định bởi
   hệ số khuếch tán $1/(3\sigma_t)$, không chỉnh để đẹp số.
7. **$\sigma_s$ biến thiên: cận trên của tỉ số tán xạ vẫn chặn được**:
   census toàn bộ $3^4=81$ gán $c_i\in\{0,1/2,1\}$ ($n=4, r=1/2$):
   $\rho \le \max c_i$ luôn đúng qua cận tổng hàng exact, trường hợp xấu
   nhất $\rho/\max c_i = 0{,}695$ — rò rỉ biên cho thêm biên độ dưới cận.
8. **Rò rỉ tăng theo chiều ở cùng cạnh lưới**: tổng hàng trung bình exact
   cạnh 4, $r=1/2$: 1-D $11/16=0{,}688$, 2-D $121/256=0{,}473$, 3-D
   $1331/4096=0{,}325$ — đúng lũy thừa của giá trị 1-D (kernel tích),
   mặt/thể tích lớn hơn thì rò nhiều hơn.
9. **Đuôi hiệu chỉnh bậc chẵn decay đúng kiểu $1/N$**: đuôi
   $\sum_{2m>N}1/(2m)^2$ bằng $0{,}0453/0{,}0237/0{,}0121/0{,}00612$ tại
   $N=10/20/40/80$ (gấp đôi $N$ thì đuôi giảm khoảng một nửa), luôn dưới
   cận exact $1/N$ của đuôi harmonic đầy đủ.
10. **Năng lượng mở rộng exterior tối ưu nhỏ hơn mở rộng 0 đúng hệ số
    $(1-\rho)$**: hai đầu $2$ và $1$: năng lượng tối ưu
    $15/4, 5/2, 5/4, 1/2$ tại $\rho=1/4,1/2,3/4,9/10$ so với $5$ của mở
    rộng 0; chuỗi hình học exterior hội tụ về đúng giá trị tối ưu đó
    (kiểm chứng exact từng phần). Exterior "mềm" (hấp thụ yếu,
    $\rho\to1$) gần như miễn phí về năng lượng biên.
11. **Thang coercivity**: $\lambda_{\min}$ của
    $-\frac{1}{3\sigma_t}L+\sigma_a I$ trên miền cố định tỉ lệ
    $1/\sigma_t$ exact ($\lambda_{\min}\sigma_t = 0{,}01281$ không đổi
    khi $\sigma_t=1..16$, $\sigma_a=0$); so với chuẩn có trọng số
    $\sigma_t$ thì hằng số coercivity tỉ lệ $\sigma_t^{-2}$ — cùng bậc
    abstract nêu, nhưng ở đây là hệ quả của cách chọn chuẩn trong đồ
    chơi, không phải chứng minh lại kết quả gốc.

## Chạy

```bash
python3 -m unittest discover -s tests        # 21 test
PYTHONPATH=. python3 benchmarks/bench.py     # 12 bảng
```

Thư viện chuẩn thuần, không phụ thuộc ngoài.

## English summary

Exact toy model (rational arithmetic; floats only where labelled) of
source iteration + diffusion synthetic acceleration for isotropic
radiative transfer, inspired by the abstract of arXiv:2612.40690
(Schlottbom, 24 Dec 2026) without reproducing its operators, proofs or
constants. A truncated geometric scattering kernel makes boundary
leakage exact: bounded domains always beat the infinite/periodic rate
($\rho(cK)=c$ there) and approach it as the domain grows; optically
thin cells leak so much that $\rho(K)$ collapses. The toy DSA operator
$(I-G)cK$, $G=(I+\frac13L)^{-1}$, beats SI in all 64 censused cases
(worst ratio 0.237), kills smooth error modes, and its Fourier factor
peaks at $0.322c$ ($\lambda\approx2.37$), so iteration counts stay
~21 even at pure scattering while SI diverges. Variable scattering
ratios respect the exact row-sum bound $\rho\le\max c_i$ in all 81
assignments; leakage grows with dimension as an exact power; the
even-degree correction tail decays like $1/N$; optimal exterior
extension energy is $(1-\rho)$ times the zero-extension energy; and
the coercivity scale is $\sigma_t^{-2}$ relative to the
$\sigma_t$-weighted norm. 21 tests, 12 benchmark tables, stdlib only.

## Việc tiếp theo (v0.2)

- Đọc toàn văn đối chiếu dạng even-parity và hằng số $0{,}2247$ gốc.
- Kernel 2-D/3-D thật (không chỉ kernel tích) + miền lồi không phải hộp.
- $\sigma_t$ biến thiên: cận theo tỉ số $\sigma_t^+/\sigma_t^-$ trong
  đồ chơi ma trận.
- Hiệu chỉnh spherical harmonics bậc cao thật thay đuôi harmonic đồ chơi.
- DSA nhất quán (consistent DSA) với rời rạc hoá không gian cụ thể.
