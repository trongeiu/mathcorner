# Giải phương trình truyền nhiệt một chiều bằng phương pháp tách biến — Điều kiện đầu trong $L^2$

Bài viết trình bày từ cách giải tách biến cổ điển đến việc kiểm tra sự hội tụ và tính duy nhất của nghiệm. Điểm đặc biệt là dữ liệu đầu $u_0(x)=x$ không có vết bằng không ở đầu mút phải, nhưng vẫn thuộc $L^2(0,\pi)$.

## 1. Bài toán

Xét thanh có chiều dài $\pi$, với hệ số khuếch tán nhiệt bằng $4$ và hai đầu được giữ ở nhiệt độ không khi $t>0$:

```math
\begin{cases}
u_t=4u_{xx},&0<x<\pi,\quad t>0,\\
u(0,t)=u(\pi,t)=0,&t>0,\\
u(x,0)=x,&0<x<\pi.
\end{cases}
```

Điều kiện đầu được hiểu theo nghĩa mạnh trong $L^2(0,\pi)$:

```math
\lim_{t\to0^+}\|u(\cdot,t)-u_0\|_{L^2(0,\pi)}=0.
```

Ta kiểm tra

```math
\int_0^\pi |u_0(x)|^2\,dx=\int_0^\pi x^2\,dx=\frac{\pi^3}{3}<\infty.
```

Vậy $u_0\in L^2(0,\pi)$. Hơn nữa, $u_0'=1\in L^2(0,\pi)$ nên $u_0\in H^1(0,\pi)$. Tuy nhiên, vết của $u_0$ tại $x=\pi$ bằng $\pi$, do đó $u_0\notin H_0^1(0,\pi)$.

![Điều kiện đầu và hai đầu thanh](01-dieu-kien-dau.svg)

*Hình 1. Điểm màu xanh tại đầu mút phải biểu diễn vết ban đầu; điểm đỏ biểu diễn điều kiện biên khi thời gian dương.*

## 2. Bước 1 — Tách biến

Trước hết, tìm nghiệm không tầm thường có dạng $u(x,t)=X(x)T(t)$. Khi đó

```math
u_t=X(x)T'(t),\qquad u_{xx}=X''(x)T(t).
```

Thay vào PDE:

```math
X(x)T'(t)=4X''(x)T(t).
```

Tại những điểm mà $X(x)T(t)\ne0$, chia hai vế cho $4X(x)T(t)$:

```math
\frac{T'(t)}{4T(t)}=\frac{X''(x)}{X(x)}=-\lambda.
```

Hai biến độc lập nên hai vế bằng cùng một hằng số. Chính xác hơn, chọn $t_*$ sao cho $T(t_*)\ne0$ để suy ra phương trình cho $X$ trên toàn khoảng; sau đó chọn $x_*$ sao cho $X(x_*)\ne0$ để suy ra phương trình cho $T$. Ta thu được

```math
\begin{cases}
X''+\lambda X=0,\\
T'+4\lambda T=0.
\end{cases}
```

Vì $T$ không đồng nhất bằng không, từ điều kiện biên suy ra $X(0)=X(\pi)=0$.

## 3. Bước 2 — Giải bài toán trị riêng

```math
\begin{cases}
X''+\lambda X=0,\\
X(0)=X(\pi)=0.
\end{cases}
```

### Trường hợp 1: $\lambda=0$

Ta có $X''=0$, nên $X(x)=C_1+C_2x$. Điều kiện biên cho $C_1=0$ và $C_2\pi=0$. Chỉ có nghiệm tầm thường.

### Trường hợp 2: $\lambda<0$

Đặt $\lambda=-\mu^2$, $\mu>0$. Khi đó

```math
X(x)=C_1e^{\mu x}+C_2e^{-\mu x}.
```

Từ $X(0)=0$, suy ra $C_2=-C_1$. Từ $X(\pi)=0$,

```math
C_1(e^{\mu\pi}-e^{-\mu\pi})=0.
```

Vì biểu thức trong ngoặc khác không, $C_1=C_2=0$. Không có nghiệm không tầm thường.

### Trường hợp 3: $\lambda>0$

Đặt $\lambda=\mu^2$, $\mu>0$. Khi đó

```math
X(x)=C_1\cos(\mu x)+C_2\sin(\mu x).
```

Điều kiện $X(0)=0$ cho $C_1=0$. Điều kiện $X(\pi)=0$ cho $C_2\sin(\mu\pi)=0$. Để $C_2\ne0$, cần $\mu\pi=n\pi$ với $n=1,2,\ldots$. Vì vậy

```math
\boxed{\lambda_n=n^2,\qquad X_n(x)=\sin(nx),\quad n=1,2,\ldots}
```

![Các hàm riêng](02-ham-rieng.svg)

*Hình 2. Các hàm riêng dao động với tần số khác nhau, nhưng tất cả đều thỏa mãn điều kiện biên.*

## 4. Bước 3 — Giải phương trình thời gian

Ứng với mỗi trị riêng $n^2$,

```math
T_n'+4n^2T_n=0
\quad\Longrightarrow\quad
T_n(t)=B_ne^{-4n^2t}.
```

Do đó $u_n(x,t)=B_ne^{-4n^2t}\sin(nx)$ là một nghiệm tách biến. Nhờ tính tuyến tính của PDE, tổng hữu hạn của các nghiệm này cũng là nghiệm. Để biểu diễn dữ liệu đầu tổng quát, ta xây dựng chuỗi

```math
u(x,t)=\sum_{n=1}^{\infty}B_ne^{-4n^2t}\sin(nx).
```

Sự hội tụ và phép đạo hàm chuỗi sẽ được chứng minh ở mục 7.

![Suy giảm theo thời gian](04-phan-ra-thoi-gian.svg)

*Hình 3. Các mode tần số cao tắt nhanh hơn do số mũ chứa $n^2$.*

## 5. Bước 4 — Tìm các hệ số Fourier

Hệ $\{\sin(nx)\}_{n\ge1}$ là một hệ trực giao đầy đủ trong $L^2(0,\pi)$; hệ trực chuẩn tương ứng là

```math
w_n(x)=\sqrt{\frac2\pi}\sin(nx).
```

Tính trực giao được thể hiện bởi

```math
\int_0^\pi\sin(nx)\sin(mx)\,dx=
\begin{cases}
0,&n\ne m,\\
\pi/2,&n=m.
\end{cases}
```

![Trực giao](03-tich-truc-giao.svg)

*Hình 4. Ví dụ tích phân của $\sin x\sin 2x$ bằng không: hai phần có dấu trái ngược triệt tiêu.*

Tại $t=0$, ta cần khai triển $x$ theo hệ sine, với đẳng thức hiểu trong $L^2$:

```math
x=\sum_{n=1}^{\infty}B_n\sin(nx).
```

Lấy tích vô hướng với $\sin(mx)$ và dùng tính trực giao:

```math
\int_0^\pi x\sin(mx)\,dx=\frac\pi2 B_m.
```

Việc lấy tích vô hướng qua giới hạn là hợp lệ bởi hội tụ mạnh trong $L^2$ và bất đẳng thức Cauchy–Schwarz. Vì thế,

```math
B_n=\frac2\pi\int_0^\pi x\sin(nx)\,dx.
```

Tích phân từng phần cho

```math
\begin{aligned}
\int_0^\pi x\sin(nx)\,dx
&=\left[-\frac{x\cos(nx)}{n}\right]_0^\pi
+\frac1n\int_0^\pi\cos(nx)\,dx\\
&=-\frac{\pi\cos(n\pi)}n
+\left[\frac{\sin(nx)}{n^2}\right]_0^\pi\\
&=-\frac{\pi(-1)^n}{n}.
\end{aligned}
```

Suy ra

```math
\boxed{B_n=\frac{2(-1)^{n+1}}{n}.}
```

![Hệ số Fourier](05-he-so-fourier.svg)

*Hình 5. Các hệ số lần lượt là $2,-1,2/3,-1/2,\ldots$.*

![Xấp xỉ Fourier của điều kiện đầu](06-fourier.svg)

*Hình 6. Tăng số mode làm tổng Fourier xấp xỉ hàm $x$ trong $L^2$. Gần đầu mút phải xuất hiện dao động Gibbs.*

## 6. Bước 5 — Công thức nghiệm

```math
\boxed{
u(x,t)=2\sum_{n=1}^{\infty}
\frac{(-1)^{n+1}}{n}e^{-4n^2t}\sin(nx).
}
```

Các số hạng đầu:

```math
\begin{aligned}
u(x,t)={}&2e^{-4t}\sin x
-e^{-16t}\sin(2x)
+\frac23e^{-36t}\sin(3x)\\
&-\frac12e^{-64t}\sin(4x)
+\frac25e^{-100t}\sin(5x)-\cdots.
\end{aligned}
```

![Nghiệm tại các thời điểm](07-nghiem.svg)

*Hình 7. Nhiệt độ tại các thời điểm dương. Nghiệm không nhất thiết giảm theo từng điểm tại mọi thời điểm, nhưng năng lượng giảm và nghiệm tiến về 0.*

![Bản đồ nhiệt](12-ban-do-nhiet.svg)

*Hình 8. Bản đồ nhiệt theo vị trí và thời gian; màu ấm biểu diễn nhiệt độ lớn, màu lạnh biểu diễn nhiệt độ nhỏ.*

## 7. Kiểm tra phương trình và điều kiện biên

### 7.1. Tiêu chuẩn Weierstrass

Cần phân biệt: tìm được công thức chuỗi chưa đủ để khẳng định có thể đạo hàm chuỗi vô hạn tùy ý.

Lấy $\tau>0$ bất kỳ. Với $t\ge\tau$ và $x\in[0,\pi]$, mỗi số hạng của chuỗi nghiệm bị chặn bởi

```math
\frac2n e^{-4n^2\tau}.
```

Tương tự, các số hạng của chuỗi tương ứng với $u_x,u_{xx},u_t$ lần lượt bị chặn bởi

```math
2e^{-4n^2\tau},\qquad 2ne^{-4n^2\tau},\qquad 8ne^{-4n^2\tau}.
```

Để kiểm tra cả bốn chuỗi cùng lúc, đặt $q=e^{-4\tau}\in(0,1)$. Vì $n^2\ge n$, cả bốn chặn đều không vượt quá $M_n=8nq^n$. Theo tiêu chuẩn D’Alembert,

```math
\lim_{n\to\infty}\frac{M_{n+1}}{M_n}
=\lim_{n\to\infty}\frac{n+1}{n}q=q<1.
```

Vậy $\sum M_n$ hội tụ. Theo tiêu chuẩn Weierstrass, các chuỗi tương ứng hội tụ đều. Do đó có thể lấy đạo hàm từng số hạng khi $t>0$.

Với đạo hàm cấp cao hơn, mỗi lần lấy đạo hàm theo $x$ chỉ thêm một thừa số $n$ vào chặn, còn mỗi lần lấy đạo hàm theo $t$ thêm $4n^2$. Chuỗi $\sum n^k q^n$ vẫn hội tụ với mọi số nguyên $k\ge0$ theo cùng tiêu chuẩn. Vì thế nghiệm trơn vô hạn khi $t>0$. Tại $\tau=0$, ta có $q=1$ nên lập luận này không còn áp dụng được.

### 7.2. Kiểm tra PDE

```math
\begin{aligned}
u_t(x,t)&=-8\sum_{n=1}^{\infty}(-1)^{n+1}ne^{-4n^2t}\sin(nx),\\
u_x(x,t)&=2\sum_{n=1}^{\infty}(-1)^{n+1}e^{-4n^2t}\cos(nx),\\
u_{xx}(x,t)&=-2\sum_{n=1}^{\infty}(-1)^{n+1}ne^{-4n^2t}\sin(nx).
\end{aligned}
```

Vậy $u_t=4u_{xx}$ trên $(0,\pi)\times(0,\infty)$.

### 7.3. Điều kiện biên

Do $\sin(0)=\sin(n\pi)=0$, mỗi số hạng của chuỗi đều triệt tiêu tại hai đầu mút. Như vậy $u(0,t)=u(\pi,t)=0$ với mọi $t>0$.

## 8. Điều kiện đầu trong $L^2(0,\pi)$

Đây là bước quan trọng nhất. Vì hệ sine đầy đủ trong $L^2$, khai triển ban đầu hội tụ mạnh về $u_0=x$. Đặt

```math
u(x,t)-u_0(x)=2\sum_{n=1}^{\infty}
\frac{(-1)^{n+1}}n(e^{-4n^2t}-1)\sin(nx).
```

Áp dụng đẳng thức Parseval cho hệ trực chuẩn $w_n$ (hay dùng hệ trực giao với hệ số chuẩn hóa $\pi/2$), ta thu được

```math
\begin{aligned}
\|u(\cdot,t)-u_0\|_{L^2}^2
&=\frac{\pi}{2}\sum_{n=1}^{\infty}
\frac4{n^2}(e^{-4n^2t}-1)^2\\
&=2\pi\sum_{n=1}^{\infty}\frac{(1-e^{-4n^2t})^2}{n^2}.
\end{aligned}
```

Với mỗi $n$ cố định,

```math
\frac{(1-e^{-4n^2t})^2}{n^2}\longrightarrow0
\quad\text{khi }t\to0^+.
```

Mặt khác,

```math
0\le \frac{(1-e^{-4n^2t})^2}{n^2}\le\frac1{n^2},
\qquad
\sum_{n=1}^{\infty}\frac1{n^2}<\infty.
```

Theo định lý hội tụ trội đối với chuỗi số,

```math
\boxed{\lim_{t\to0^+}\|u(\cdot,t)-u_0\|_{L^2(0,\pi)}=0.}
```

![Hội tụ mạnh trong L2](09-hoi-tu-l2.svg)

*Hình 9. Sai số giữa nghiệm và điều kiện đầu theo chuẩn $L^2$ tiến về 0 khi $t\to0^+$.*

**Cách hiểu trực quan:** Chuẩn $L^2$ đo sai số bình phương tích phân trên cả khoảng, chứ không đo sai số lớn nhất tại từng điểm. Do đó, sự không tương thích tại một đầu mút không ngăn cản hội tụ mạnh trong $L^2$.

![Lớp biên](08-lop-bien.svg)

*Hình 10. Lớp biên gần $x=\pi$ thu hẹp khi $t$ tiến về 0, trong khi giá trị tại đầu mút vẫn bằng 0.*

Nghiệm không hội tụ đều trên $[0,\pi]$, vì với mọi $t>0$,

```math
|u(\pi,t)-u_0(\pi)|=\pi.
```

Không có nghiệm liên tục trên miền đóng chứa góc $(\pi,0)$ đồng thời thỏa mãn cả hai dữ liệu theo nghĩa điểm. Tuy nhiên, với mỗi $x\in(0,\pi)$, nghiệm cũng tiến đến $x$: định lý hội tụ Fourier cho chuỗi sine của hàm mở rộng lẻ của $x$ cho giá trị $x$ tại điểm trong; kiểm tra Dirichlet cho phần đuôi chuỗi (với $e^{-4n^2t}/n$ giảm theo $n$ và không vượt quá $1/n$) cho hội tụ đều theo $t\ge0$ tại mỗi $x$ cố định.

## 9. Không gian nghiệm và năng lượng

Đặt $u(\cdot,0)=u_0$ trong $L^2$. Từ công thức Fourier và hội tụ trội, ta có $u\in C([0,T];L^2(0,\pi))$ với mọi $T>0$.

Từ tính trực giao của các hàm cosine,

```math
\|u_x(t)\|_{L^2}^2=2\pi\sum_{n=1}^{\infty}e^{-8n^2t}.
```

Dùng định lý Tonelli để đổi thứ tự tích phân và tổng (các số hạng không âm),

```math
\begin{aligned}
\int_0^T\|u_x(t)\|_{L^2}^2\,dt
&=\frac{\pi}{4}\sum_{n=1}^{\infty}\frac{1-e^{-8n^2T}}{n^2}\\
&<\infty.
\end{aligned}
```

Do đó $u\in L^2(0,T;H_0^1(0,\pi))$. Từ phương trình, với mọi $\varphi\in H_0^1(0,\pi)$,

```math
\langle u_t,\varphi\rangle=-4\int_0^\pi u_x\varphi_x\,dx.
```

Sử dụng chuẩn gradient trên $H_0^1$, suy ra $\|u_t\|_{H^{-1}}\le4\|u_x\|_{L^2}$. Vậy $u_t\in L^2(0,T;H^{-1}(0,\pi))$.

**Năng lượng.** Đặt $E(t)=\frac12\|u(t)\|_{L^2}^2$. Nhân PDE với $u$ rồi tích phân từng phần, với $t>0$,

```math
E'(t)+4\|u_x(t)\|_{L^2}^2=0.
```

Dùng bất đẳng thức Poincaré trên $(0,\pi)$ với trị riêng thứ nhất $\lambda_1=1$:

```math
\|u_x\|_{L^2}^2\ge\|u\|_{L^2}^2=2E(t).
```

Suy ra $E'(t)+8E(t)\le0$. Bởi Gronwall và tính liên tục tại $t=0$ trong $L^2$,

```math
\boxed{E(t)\le E(0)e^{-8t}=\frac{\pi^3}{6}e^{-8t}.}
```

![Suy giảm năng lượng](11-nang-luong.svg)

*Hình 11. Năng lượng thật và cận trên suy giảm mũ.*

### Từ đẳng thức năng lượng đến các ước lượng tiên nghiệm

Vì sao ta bắt đầu tích phân tại $s>0$? Công thức ở trên cho thấy $\|u_x(s)\|_{L^2}^2$ tăng đến vô cùng khi $s\downarrow0$, mặc dù $u_0(x)=x$ có đạo hàm bằng $1$. Hội tụ trong $L^2$ không bảo đảm các đạo hàm cũng hội tụ trong $L^2$.

Tích phân đẳng thức năng lượng trên $[s,t]$ rồi nhân với $2$, ta được

```math
\|u(t)\|_{L^2}^2+8\int_s^t\|u_x(r)\|_{L^2}^2\,dr
=\|u(s)\|_{L^2}^2.
```

Khi $s\downarrow0$, tích phân bên trái tăng do hàm dưới dấu tích phân không âm. Áp dụng định lý hội tụ đơn điệu cho vế trái và kết quả mục 8 cho vế phải, ta thu được

```math
\boxed{\|u(t)\|_{L^2}^2+8\int_0^t\|u_x(r)\|_{L^2}^2\,dr
=\|u_0\|_{L^2}^2=\frac{\pi^3}{3}.}
```

Vì cả hai số hạng đều không âm, với mọi $T>0$ ta có

```math
\sup_{0\le t\le T}\|u(t)\|_{L^2}^2\le\frac{\pi^3}{3},
\qquad
\int_0^T\|u_x(t)\|_{L^2}^2\,dt\le\frac{\pi^3}{24}.
```

Để thấy rõ vai trò của không gian đối ngẫu, ta cố định $t>0$ và xem $u_t(t)$ như một phiếm hàm tác động lên hàm thử $\varphi$. Theo Cauchy–Schwarz,

```math
\begin{aligned}
\|u_t(t)\|_{H^{-1}}
&=\sup_{\varphi\in H_0^1,\ \|\varphi_x\|_{L^2}=1}
\left| -4\int_0^\pi u_x(x,t)\varphi_x(x)\,dx\right|\\
&\le 4\|u_x(t)\|_{L^2}.
\end{aligned}
```

Bình phương rồi tích phân theo thời gian cho ta

```math
\int_0^T\|u_t(t)\|_{H^{-1}}^2\,dt
\le16\int_0^T\|u_x(t)\|_{L^2}^2\,dt
\le\frac{2\pi^3}{3}.
```

Như vậy, dù gradient có thể rất lớn gần thời điểm ban đầu, tích phân bình phương chuẩn của nó theo thời gian vẫn hữu hạn.

## 10. Tính duy nhất

Giả sử $u_1,u_2$ là hai nghiệm đủ chính quy với thời gian dương và liên tục vào $L^2$ tại $t=0$. Đặt $w=u_1-u_2$. Khi đó

```math
\begin{cases}
w_t=4w_{xx},\\
w(0,t)=w(\pi,t)=0,\\
w(\cdot,0)=0\quad\text{trong }L^2.
\end{cases}
```

Nhân phương trình với $w$, lấy tích phân theo $x$, rồi tích phân từng phần:

```math
\frac12\frac{d}{dt}\|w(t)\|_{L^2}^2
+4\|w_x(t)\|_{L^2}^2=0.
```

Tích phân từ $s>0$ đến $t>s$:

```math
\|w(t)\|_{L^2}^2+8\int_s^t\|w_x(r)\|_{L^2}^2\,dr
=\|w(s)\|_{L^2}^2.
```

Cho $s\to0^+$, từ $w(s)\to0$ trong $L^2$ và tính không âm của các số hạng, ta suy ra $\|w(t)\|_{L^2}^2=0$. Vậy $u_1=u_2$. Trong lớp nghiệm năng lượng nêu ở mục 9, kết luận tương tự theo công thức đạo hàm chuẩn của bộ ba Gelfand $H_0^1\subset L^2\subset H^{-1}$.

## 11. Liên hệ với Faedo–Galerkin

Với cùng hệ trực chuẩn $w_n=\sqrt{2/\pi}\sin(nx)$, đặt

```math
V_N=\operatorname{span}\{w_1,\ldots,w_N\},
\qquad
u_N(x,t)=\sum_{n=1}^N c_n(t)w_n(x).
```

Phương trình Galerkin cho $c_n'+4n^2c_n=0$ cùng $c_n(0)=(u_0,w_n)$. Giải ODE thu được

```math
u_N(x,t)=2\sum_{n=1}^N\frac{(-1)^{n+1}}n e^{-4n^2t}\sin(nx).
```

Đây chính là tổng riêng thứ $N$ của chuỗi nghiệm tách biến. Parseval cho biểu thức sai số chính xác:

```math
\|u(t)-u_N(t)\|_{L^2}^2
=2\pi\sum_{n=N+1}^{\infty}\frac{e^{-8n^2t}}{n^2}
\le\frac{2\pi}{N}e^{-8(N+1)^2t}.
```

![Sai số cắt chuỗi](10-sai-so-cat.svg)

*Hình 12. Sai số do cắt chuỗi giảm khi tăng $N$; với $t>0$ sự giảm còn nhanh hơn.*

Vì $u_0\notin H_0^1$, không thể dùng chặn gradient của phép chiếu ban đầu độc lập với $N$:

```math
\|(P_Nu_0)'\|_{L^2}^2=2\pi N\longrightarrow\infty.
```

Tuy vậy, ước lượng năng lượng cơ bản vẫn độc lập với $N$. Đây là lý do cần lựa chọn không gian nghiệm và cấp ước lượng phù hợp với dữ liệu đầu $L^2$.

| Phương pháp tách biến | Phương pháp Faedo–Galerkin |
| --- | --- |
| Tìm nghiệm riêng từ bài toán trị riêng | Chiếu PDE lên không gian hữu hạn chiều |
| Xây dựng chuỗi vô hạn | Giải hệ ODE hữu hạn chiều |
| Kiểm tra hội tụ và PDE bằng công thức chuỗi | Dùng ước lượng tiên nghiệm và các định lý compact để qua giới hạn |
| Hiệu quả cho PDE tuyến tính có cấu trúc tách biến | Còn hữu ích cho nhiều PDE phi tuyến |

## 12. Kết luận

Điều kiện đầu chỉ cần thuộc $L^2$ để xây dựng nghiệm năng lượng của bài toán này. Nghiệm là cổ điển với $t>0$, nghiệm thu hồi dữ liệu đầu mạnh trong $L^2$, và tồn tại duy nhất trong lớp nghiệm năng lượng.

Các hình vẽ là đồ thị tính số từ chuỗi Fourier hoặc các công thức sai số; các đường nghiệm dương được xấp xỉ bằng tổng hữu hạn, không phải phép vẽ nghiệm vô hạn chính xác.

**Bài viết liên quan:** [Bản tiếng Anh: Separation of Variables](../heat-equation-separation-of-variables.md) · [Phương pháp Faedo–Galerkin](../heat-equation-1d-faedo-galerkin-vi.md)

## Thảo luận

[Mời mọi người bình luận, đặt câu hỏi hoặc đề xuất cách chứng minh khác tại GitHub Issues #11](https://github.com/trongeiu/mathcorner/issues/11).
