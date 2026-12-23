# Giải phương trình truyền nhiệt một chiều bằng phương pháp Faedo–Galerkin — Từ cơ sở Hilbert đến nghiệm toàn cục

Bài viết này dành cho người học phương trình đạo hàm riêng (PDE) muốn hiểu **toàn bộ quá trình chứng minh sự tồn tại và duy nhất nghiệm bằng phương pháp Faedo–Galerkin**, thay vì chỉ tìm công thức nghiệm. Chúng ta chọn một ví dụ có thể giải tường minh để thấy rõ ý nghĩa của từng bước và cách áp dụng sau này cho phương trình Kirchhoff, viscoelastic và các bài toán phi tuyến.

## 1. Bài toán và không gian nghiệm

Xét thanh kim loại dài $\pi$, hệ số khuếch tán bằng $4$, hai đầu giữ ở nhiệt độ 0. Điều kiện đầu có dạng parabol:


```math
\begin{cases}
u_t=4u_{xx}, & x\in(0,\pi),\quad t>0,\\
u(0,t)=u(\pi,t)=0, & t>0,\\
u(x,0)=u_0(x)=x(\pi-x), & x\in[0,\pi].
\end{cases}
```


![Đồ thị parabol dữ liệu đầu và thanh nhiệt](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/heat-galerkin-1d/01-thanh-nhiet.svg)

*Hình 1. Điều kiện đầu có giá trị lớn nhất ở giữa thanh và bằng 0 ở hai đầu.*


Đặt $\Omega=(0,\pi)$, $H=L^2(\Omega)$ và $V=H_0^1(\Omega)$. Ký hiệu tích vô hướng và chuẩn trong $H$ lần lượt là


```math
(f,g)=\int_0^\pi f(x)g(x)\,dx,\qquad
\|f\|^2=\int_0^\pi |f(x)|^2\,dx.
```


Không gian $H^1(\Omega)$ gồm các hàm thuộc $L^2$ có đạo hàm yếu cấp một cũng thuộc $L^2$. Không gian $H_0^1(\Omega)$ còn yêu cầu vết bằng 0 ở hai đầu. Trên $V$, ta dùng chuẩn tương đương $\|v\|_V=\|v_x\|$ (theo Poincaré).

Vì $u_0(0)=u_0(\pi)=0$ và $u_{0x}=\pi-2x\in L^2(\Omega)$ nên $u_0\in H_0^1(\Omega)$.

**Mục tiêu.** Với mọi $T>0$, xây dựng duy nhất một nghiệm $u$ thỏa mãn


```math
u\in L^\infty(0,T;V)\cap H^1(0,T;H),\qquad
u\in C([0,T];H),
```


với điều kiện đầu theo chuẩn $L^2$, điều kiện biên theo nghĩa vết, và phương trình theo nghĩa yếu. Sau đó ta sẽ xác định công thức chính xác và tính chính quy khi $t>0$.

## 2. Xây dựng cơ sở Hilbert từ bài toán trị riêng

Vì bài toán có toán tử Laplace và điều kiện Dirichlet thuần nhất, ta xét bài toán trị riêng


```math
\begin{cases}
-w''=\lambda w,\\
w(0)=w(\pi)=0.
\end{cases}
```


Với nghiệm không tầm thường, nhân phương trình với $w$ và tích phân từng phần ta có $\|w'\|^2=\lambda\|w\|^2$. Do $w$ triệt tiêu ở hai đầu và không đồng nhất bằng 0, $\lambda>0$.

Giải ODE $w''+\lambda w=0$:


```math
w(x)=A\cos(\sqrt{\lambda}\,x)+B\sin(\sqrt{\lambda}\,x).
```


Từ $w(0)=0$ suy ra $A=0$. Vì $B\ne0$, điều kiện $w(\pi)=0$ cho $\sqrt{\lambda}\pi=j\pi$, tức


```math
\boxed{\lambda_j=j^2,\qquad w_j(x)=\sqrt{\frac2\pi}\sin(jx),\quad j=1,2,\ldots.}
```


![Bốn đồ thị hàm riêng chuẩn hóa](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/heat-galerkin-1d/02-ham-rieng.svg)

*Hình 2. Các hàm riêng dao động với tần số khác nhau; trị riêng lần lượt là 1, 4, 9, 16.*


### 2.1. Tính trực chuẩn

Từ công thức $2\sin(ix)\sin(jx)=\cos((i-j)x)-\cos((i+j)x)$, ta tính được


```math
\int_0^\pi\sin(ix)\sin(jx)\,dx=
\begin{cases}
0,&i\ne j,\\
\pi/2,&i=j.
\end{cases}
```


Nhân hệ số chuẩn hóa $\sqrt{2/\pi}$ cho mỗi hàm, ta có $(w_i,w_j)=\delta_{ij}$, trong đó $\delta_{ij}$ là ký hiệu Kronecker.


![Hai miền dương và âm của tích sin(x) sin(2x)](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/heat-galerkin-1d/03-truc-giao.svg)

*Hình 3. Trực giao là tích vô hướng bằng 0; không có nghĩa là tích hai hàm bằng 0 tại mọi điểm.*


### 2.2. Tính đầy đủ và trù mật

Theo định lý đầy đủ của hệ Fourier sin, $\{w_j\}_{j\ge1}$ là cơ sở trực chuẩn đầy đủ của $H$. Chẳng hạn, có thể chứng minh tính đầy đủ từ cơ sở Fourier trên $(-\pi,\pi)$ bằng cách mở rộng lẻ một hàm thuộc $L^2(0,\pi)$.

Ta còn có


```math
(w_j',w_i')=-(w_j'',w_i)=j^2\delta_{ij}.
```


Vì vậy $\{w_j/j\}$ là một hệ trực chuẩn trong $V$ với tích vô hướng $(v_x,z_x)$. Hệ này cũng đầy đủ trong $V$: nếu $v\in V$ và $(v_x,w_j')=0$ với mọi $j$, tích phân từng phần cho $j^2(v,w_j)=0$. Do tính đầy đủ trong $H$, suy ra $v=0$. Phần bù trực giao trong $V$ chỉ chứa 0, chứng tỏ các tổ hợp tuyến tính hữu hạn của $w_j$ trù mật trong $V$.

Điểm quan trọng là **tính trực giao không tự động kéo theo tính đầy đủ**.

## 3. Xây dựng không gian hữu hạn chiều

Đặt


```math
V_m=\operatorname{span}\{w_1,w_2,\ldots,w_m\},\qquad
u_m(x,t)=\sum_{j=1}^m c_{mj}(t)w_j(x).
```


![Các không gian hữu hạn chiều lồng nhau](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/heat-galerkin-1d/04-khong-gian.svg)

*Hình 4. Số chiều m tăng làm tăng lớp hàm có thể dùng để xấp xỉ. Hình chỉ mô tả quan hệ bao hàm, không phải hình học thật của không gian vô hạn chiều.*


Các $w_j$ đã biết. Chỉ còn $m$ hàm hệ số $c_{mj}(t)$ chưa biết. Như vậy ta thay việc tìm một hàm của hai biến bằng việc giải một hệ ODE theo thời gian.

Do $w_j(0)=w_j(\pi)=0$, mọi $u_m$ tự động thỏa mãn điều kiện biên.

## 4. Dạng yếu của PDE

Viết $u_t-4u_{xx}=0$. Nhân với hàm thử $v\in V$ rồi tích phân theo biến không gian:


```math
\int_0^\pi u_t v\,dx-4\int_0^\pi u_{xx}v\,dx=0.
```


Tích phân từng phần cho


```math
\int_0^\pi u_{xx}v\,dx=
[u_xv]_0^\pi-\int_0^\pi u_xv_x\,dx
=-\int_0^\pi u_xv_x\,dx,
```


vì $v$ có vết bằng 0 ở hai đầu. Ta thu được dạng yếu:


```math
\boxed{(u_t,v)+4(u_x,v_x)=0,\qquad \forall v\in V.}
```


Dạng yếu chỉ chứa đạo hàm không gian cấp một. Ta có thể dùng nó làm định nghĩa nghiệm ngay cả khi chưa biết $u_{xx}$ tồn tại theo nghĩa cổ điển.

## 5. Phép chiếu trực giao của điều kiện đầu

Nói chung $u_0$ không thuộc $V_m$, nên không thể yêu cầu $u_m(0)=u_0$ với mọi $m$. Thay vào đó đặt


```math
u_m(0)=P_mu_0=\sum_{j=1}^m (u_0,w_j)w_j,\qquad
c_{mj}(0)=(u_0,w_j).
```



![Hình chiếu lên không gian V_m và phần dư trực giao](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/heat-galerkin-1d/05-phep-chieu.svg)

*Hình 5. Trong hình học Hilbert, Pₘu₀ là xấp xỉ tốt nhất của u₀ trong Vₘ theo chuẩn L².*


Thật vậy, $(u_0-P_mu_0,v)=0$ với mọi $v\in V_m$. Do Pythagore, với mọi $v\in V_m$,


```math
\|u_0-v\|^2=\|u_0-P_mu_0\|^2+\|P_mu_0-v\|^2.
```


Vậy $P_mu_0$ là phần tử duy nhất cực tiểu hóa sai số trong $V_m$. Tính đầy đủ của cơ sở cho $P_mu_0\to u_0$ mạnh trong $H$.

Áp dụng tính đầy đủ trong $V$ đã chứng minh, ta còn có $P_mu_0\to u_0$ mạnh trong $V$: hệ số chiếu đối với $w_j/j$ trong $V$ là $(u_{0x},w_j'/j)=j(u_0,w_j)$. Do đó phép chiếu trong $V$ và phép chiếu phổ $P_m$ trong $H$ ở đây trùng nhau.

### Tính tường minh hệ số đầu


```math
\begin{aligned}
a_j&:=(u_0,w_j)
=\sqrt{\frac2\pi}\int_0^\pi x(\pi-x)\sin(jx)\,dx,\\
I_j&:=\int_0^\pi x(\pi-x)\sin(jx)\,dx\\
&=\left[-\frac{x(\pi-x)\cos(jx)}{j}\right]_0^\pi
+\frac1j\int_0^\pi(\pi-2x)\cos(jx)\,dx\\
&=\frac{2}{j^2}\int_0^\pi\sin(jx)\,dx
=\frac{2(1-(-1)^j)}{j^3}.
\end{aligned}
```


Suy ra


```math
a_j=
\begin{cases}
0,&j\text{ chẵn},\\
\displaystyle\frac4{j^3}\sqrt{\frac2\pi},&j\text{ lẻ}.
\end{cases}
```


Hệ số của hàm sin chưa chuẩn hóa là $a_j\sqrt{2/\pi}=8/(\pi j^3)$ với $j$ lẻ, và bằng 0 với $j$ chẵn.


![Biểu đồ hệ số Fourier sin của điều kiện đầu](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/heat-galerkin-1d/06-he-so.svg)

*Hình 6. Do tính đối xứng quanh π/2, các mode chẵn có hệ số bằng 0; các mode lẻ suy giảm theo lũy thừa bậc ba.*


## 6. Thiết lập và giải hệ ODE Galerkin

Thay vì yêu cầu dạng yếu đúng với mọi $v\in V$, ta yêu cầu $u_m(t)\in V_m$ thỏa mãn


```math
\begin{cases}
(u_{mt},w_i)+4(u_{mx},w_i')=0,&i=1,\ldots,m,\\
u_m(0)=P_m u_0.
\end{cases}
```


Điều kiện tương đương với thử mọi $v\in V_m$ nhờ tính tuyến tính. Thay khai triển $u_m$ vào:


```math
\sum_{j=1}^m c_{mj}'(t)(w_j,w_i)
+4\sum_{j=1}^m c_{mj}(t)(w_j',w_i')=0.
```


Từ tính trực chuẩn và quan hệ trị riêng,


```math
\boxed{c_{mi}'(t)+4i^2c_{mi}(t)=0,\qquad
c_{mi}(0)=a_i,\quad i=1,\ldots,m.}
```


Đặt $C_m=(c_{m1},\ldots,c_{mm})^T$. Ma trận khối lượng $M=( (w_j,w_i))_{i,j}$ là ma trận đơn vị, còn ma trận độ cứng $K=((w_j',w_i'))_{i,j}=\operatorname{diag}(1^2,2^2,\ldots,m^2)$. Hệ ODE có dạng


```math
M C_m'+4K C_m=0,\qquad C_m'=B_m C_m,
\qquad B_m=-4K.
```


![Ma trận đơn vị và ma trận độ cứng đường chéo](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/heat-galerkin-1d/07-ma-tran.svg)

*Hình 7. Với cơ sở phổ, các hệ số không tương tác nhau trong bài toán tuyến tính này.*


Nghiệm của hệ tuyến tính được xác định trên mọi $t\ge0$ bởi $C_m(t)=e^{tB_m}C_m(0)$. Cụ thể, giải phương trình $c_{mi}'+4i^2c_{mi}=0$ bằng nhân tử tích phân $e^{4i^2t}$, ta được $c_{mi}(t)=a_i e^{-4i^2t}$.

Do đó,


```math
\boxed{u_m(x,t)=\frac8\pi
\sum_{\substack{1\le j\le m\\ j\ \mathrm{lẻ}}}
\frac{e^{-4j^2t}}{j^3}\sin(jx).}
```


Chẳng hạn,


```math
\begin{aligned}
u_1(x,t)&=\frac8\pi e^{-4t}\sin x,\\
u_3(x,t)&=\frac8\pi\left(e^{-4t}\sin x+\frac{e^{-36t}}{27}\sin 3x\right),\\
u_5(x,t)&=u_3(x,t)+\frac8{125\pi}e^{-100t}\sin5x.
\end{aligned}
```


![Đồ thị điều kiện đầu và hai xấp xỉ Galerkin cùng đồ thị phần dư](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/heat-galerkin-1d/08-xap-xi.svg)

*Hình 8. m = 5 xấp xỉ dữ liệu đầu chính xác hơn m = 1. Các trục sai số bên phải được phóng đại.*


![Bản đồ nhiệt theo x và t](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/heat-galerkin-1d/09-ban-do-nhiet.svg)

*Hình 9. Bản đồ được tính bằng tổng hữu hạn 21 mode lẻ làm tham chiếu; nhiệt độ giảm và profile dần trở nên giống mode sin đầu tiên.*


**Một nhận xét sâu hơn:** trong bài toán đặc biệt này, $u_m$ còn thỏa mãn PDE theo nghĩa cổ điển vì mỗi mode thỏa mãn PDE. Tuy nhiên dữ liệu đầu của nó là $P_mu_0$, không phải chính $u_0$. Phương pháp Galerkin tổng quát không bảo đảm PDE đúng tại mọi điểm với $u_m$; nó chỉ bảo đảm phần dư trực giao với $V_m$.

Tới đây ta có nghiệm hữu hạn chiều. Điều quan trọng tiếp theo là xây dựng các chặn độc lập với $m$ và chứng minh sự tồn tại của nghiệm giới hạn **không dựa vào công thức tường minh**. Đây chính là phần hữu ích nhất cho PDE phi tuyến.

## 7. Ước lượng tiên nghiệm thứ nhất: thử với uₘ

Nhân phương trình thứ $i$ trong hệ Galerkin với $c_{mi}(t)$ và lấy tổng theo $i=1,\ldots,m$. Vì


```math
\sum_{i=1}^m c_{mi}(t)w_i=u_m,\qquad
\sum_{i=1}^m c_{mi}(t)w_i'=u_{mx},
```


nên


```math
(u_{mt},u_m)+4\|u_{mx}\|^2=0.
```


Điều này tương đương với việc chọn hàm thử $v=u_m(t)\in V_m$. Do


```math
(u_{mt},u_m)=\int_\Omega u_{mt}u_m\,dx
=\frac12\frac{d}{dt}\|u_m(t)\|^2,
```


ta có


```math
\frac12\frac{d}{dt}\|u_m(t)\|^2+4\|u_{mx}(t)\|^2=0.
```


Tích phân từ $0$ đến $t$ rồi nhân với 2:


```math
\boxed{\|u_m(t)\|^2+
8\int_0^t\|u_{mx}(s)\|^2\,ds=\|P_mu_0\|^2.}
```


Theo bất đẳng thức Bessel,


```math
\|P_mu_0\|^2=\sum_{j=1}^m|a_j|^2
\le \|u_0\|^2=\int_0^\pi x^2(\pi-x)^2\,dx=\frac{\pi^5}{30}.
```


Đọc thêm: [Bất đẳng thức Bessel từ định lý Pythagore đến Galerkin](https://github.com/trongeiu/mathcorner/issues/8).

Vậy với mọi $0\le t\le T$, ta có


```math
\boxed{\|u_m(t)\|^2+8\int_0^t\|u_{mx}(s)\|^2\,ds
\le\frac{\pi^5}{30}.}
```


![Nhiều đường năng lượng chuẩn hóa cùng nằm dưới một cận chung](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/heat-galerkin-1d/10-uoc-luong-deu.svg)

*Hình 10. Các đường được tính từ chính nghiệm Galerkin; chúng gần trùng nhau vì dữ liệu đầu tập trung chủ yếu ở mode thứ nhất.*


Lấy supremum theo thời gian và dùng chuẩn tương đương trong $V$, suy ra


```math
\begin{aligned}
\sup_{t\in[0,T]}\|u_m(t)\|^2&\le\frac{\pi^5}{30},\\
\int_0^T\|u_m(s)\|_V^2\,ds&\le\frac{\pi^5}{240}.
\end{aligned}
```


Nói theo ngôn ngữ không gian hàm, $\{u_m\}$ bị chặn đều trong $L^\infty(0,T;H)\cap L^2(0,T;V)$.

### Vì sao C phải độc lập với m?

Mặc dù đang làm việc trong không gian hữu hạn chiều $V_m$, mục đích sau cùng là cho $m\to\infty$. Nếu chỉ chứng minh $\|u_m\|\le m$, dãy có thể không bị chặn. Nếu chứng minh $\|u_m\|\le C$ với $C$ chung cho mọi $m$, ta mới có cơ sở áp dụng các định lý compact yếu. **Bị chặn từng phần tử khác với bị chặn đều cả dãy.**

## 8. Ước lượng tiên nghiệm thứ hai: thử với uₘₜ

Ta có $u_{mt}(t)=\sum_{i=1}^m c_{mi}'(t)w_i\in V_m$, nên được phép chọn $v=u_{mt}$ trong hệ Galerkin. Tương đương, nhân phương trình thứ $i$ với $c_{mi}'(t)$ và cộng lại:


```math
\begin{aligned}
\|u_{mt}\|^2+4(u_{mx},u_{mtx})&=0,\\
\|u_{mt}\|^2+2\frac{d}{dt}\|u_{mx}\|^2&=0.
\end{aligned}
```


Tích phân theo thời gian:


```math
\int_0^t\|u_{mt}(s)\|^2\,ds+2\|u_{mx}(t)\|^2
=2\|(P_mu_0)_x\|^2.
```


Sử dụng tính trực chuẩn trong $V$ (hoặc Bessel đối với hệ cosin chuẩn hóa), ta có


```math
\|(P_mu_0)_x\|^2=\sum_{j=1}^m j^2|a_j|^2
\le\|u_{0x}\|^2=\int_0^\pi(\pi-2x)^2\,dx=\frac{\pi^3}{3}.
```


Vậy


```math
\boxed{\int_0^t\|u_{mt}(s)\|^2\,ds+2\|u_{mx}(t)\|^2
\le\frac{2\pi^3}{3}.}
```


![Phần chuẩn gradient giảm và tích phân bình phương đạo hàm thời gian tăng](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/heat-galerkin-1d/11-nang-luong-2.svg)

*Hình 11. Đẳng thức thứ hai chia cho 2 và chuẩn hóa bởi chuẩn gradient bình phương của u₀, với m = 9. Tổng hai phần bằng một hằng số không vượt quá 1.*


Từ đây thu được


```math
\begin{aligned}
\sup_{t\in[0,T]}\|u_m(t)\|_V^2&\le\frac{\pi^3}{3},\\
\int_0^T\|u_{mt}(s)\|^2\,ds&\le\frac{2\pi^3}{3}.
\end{aligned}
```


Nghĩa là $\{u_m\}$ bị chặn trong $L^\infty(0,T;V)$, còn $\{u_{mt}\}$ bị chặn trong $L^2(0,T;H)$.

### Vì sao chọn u₀ thuộc H₀¹ thay vì H¹?

Chính điều kiện vết bằng 0 giúp giữ chặn gradient của phép chiếu phổ khi $m$ tăng. Ví dụ, $u_0(x)=x$ thuộc $H^1(0,\pi)$ nhưng không thuộc $H_0^1(0,\pi)$ do $u_0(\pi)=\pi$. Khi ấy, $a_j=\sqrt{2\pi}(-1)^{j+1}/j$, nên


```math
\|(P_m u_0)_x\|^2=\sum_{j=1}^m j^2|a_j|^2=2\pi m.
```


Vế phải tăng không giới hạn. Không thể áp dụng ước lượng thứ hai theo đúng cách trên. Tuy nhiên, với $u_0\in L^2$, ước lượng thứ nhất vẫn hợp lệ; kết hợp một ước lượng $u_{mt}$ trong $L^2(0,T;H^{-1})$ ta vẫn chứng minh được tồn tại nghiệm yếu. Không nên hiểu $H_0^1$ là điều kiện cần cho mọi loại nghiệm truyền nhiệt. Xem [ví dụ u₀(x)=x](https://github.com/trongeiu/mathcorner/issues/2).

## 9. Trích dãy con: Banach–Alaoglu, hội tụ yếu và compact mạnh

Tổng hợp lại:

| Dãy | Không gian bị chặn đều |
| --- | --- |
| $u_m$ | $L^\infty(0,T;L^2)$ |
| $u_m$ | $L^2(0,T;H_0^1)$ |
| $u_m$ | $L^\infty(0,T;H_0^1)$ |
| $u_{mt}$ | $L^2(0,T;L^2)$ |

### 9.1. Hội tụ yếu sao

Vì $V$ là Hilbert khả ly và phản xạ, ta có thể xem $L^\infty(0,T;V)$ là đối ngẫu của không gian khả ly $L^1(0,T;V^*)$, với $V^*=H^{-1}(\Omega)$. Định lý Banach–Alaoglu và tính khả ly cho phép trích dãy con, vẫn ký hiệu là $u_m$, sao cho


```math
u_m\overset{*}{\rightharpoonup}u
\qquad\text{trong }L^\infty(0,T;V).
```


Nghĩa là các tích phân theo thời gian của cặp đối ngẫu hội tụ khi thử với mọi hàm cố định $\psi\in L^1(0,T;V^*)$. Không phải mọi $u_m(t)$ đều tự động hội tụ mạnh tại một thời điểm riêng lẻ!

Xem [Định lý Banach–Alaoglu trong Faedo–Galerkin](https://github.com/trongeiu/mathcorner/issues/9).

### 9.2. Hội tụ yếu của đạo hàm

Không gian $L^2(0,T;H)$ là Hilbert, do đó phản xạ. Từ chặn đều của $u_{mt}$, trích tiếp một dãy con sao cho


```math
u_{mt}\rightharpoonup z\quad\text{trong }L^2(0,T;H).
```


Ngoài ra, hội tụ yếu sao ở trên kéo theo $u_m\rightharpoonup u$ trong $L^2(0,T;V)$ vì $T$ hữu hạn. Do ánh xạ lấy đạo hàm không gian liên tục tuyến tính từ $V$ vào $H$,


```math
u_{mx}\rightharpoonup u_x\quad\text{trong }L^2(0,T;H).
```


### 9.3. Hội tụ mạnh: hai cách nhìn

Theo định lý Rellich, $V\hookrightarrow\hookrightarrow H$ (nhúng compact); ngoài ra $H\hookrightarrow V^*$ liên tục. Áp dụng Aubin–Lions cho dãy bị chặn trong $L^2(0,T;V)$ có đạo hàm theo thời gian bị chặn trong $L^2(0,T;V^*)$, ta trích được dãy con $u_m\to u$ mạnh trong $L^2(0,T;H)$.

Trong ví dụ đang xét, ta còn có kết quả **mạnh hơn**, bằng một lập luận rất trực quan từ Arzelà–Ascoli. Với $0\le s\le t\le T$,


```math
\begin{aligned}
\|u_m(t)-u_m(s)\|
&=\left\|\int_s^t u_{m\tau}(\tau)\,d\tau\right\|\\
&\le\int_s^t\|u_{m\tau}(\tau)\|\,d\tau\\
&\le |t-s|^{1/2}\left(\int_s^t\|u_{m\tau}(\tau)\|^2\,d\tau\right)^{1/2}\\
&\le \sqrt{\frac{2\pi^3}{3}}\,|t-s|^{1/2}.
\end{aligned}
```


Đây là tính liên tục đồng đều theo thời gian của cả dãy. Với mỗi $t$ cố định, dãy $\{u_m(t)\}$ bị chặn trong $V$, nên tương đối compact trong $H$. Theo Arzelà–Ascoli cho hàm nhận giá trị trong không gian mêtric, tồn tại một dãy con hội tụ mạnh:


```math
\boxed{u_m\longrightarrow u
\qquad\text{trong }C([0,T];H).}
```


![Sơ đồ kết hợp chặn trong không gian và đạo hàm thời gian](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/heat-galerkin-1d/12-compact.svg)

*Hình 12. Compact theo biến không gian và liên tục đồng đều theo biến thời gian là hai thành phần dẫn đến hội tụ mạnh.*


Hội tụ mạnh đảm bảo $\sup_{0\le t\le T}\|u_m(t)-u(t)\|\to0$. Nó cũng kéo theo hội tụ mạnh trong $L^2(0,T;H)$, nên không bắt buộc dùng cả Arzelà–Ascoli và Aubin–Lions. Trình bày cả hai để hiểu các lựa chọn khi làm PDE.

Trong phương trình phi tuyến, hội tụ mạnh hoặc hầu khắp nơi cùng với các chặn khả tích phù hợp thường rất cần để xác định giới hạn của $|u_m|^{p-2}u_m$, $u_m\ln|u_m|$ hoặc $M(\|u_{mx}\|^2)$; hội tụ mạnh $L^2$ một mình không bảo đảm qua giới hạn được mọi số hạng phi tuyến, đặc biệt là số hạng phụ thuộc gradient.

## 10. Xác định z = uₜ bằng đạo hàm yếu

Ở bước 9, ta chỉ biết đạo hàm của nghiệm xấp xỉ hội tụ yếu về $z$. Cần chứng minh $z$ thật sự là đạo hàm thời gian của $u$.

Cố định $v\in H$ và $\eta\in C_c^\infty(0,T)$. Tích phân từng phần theo thời gian cho


```math
\int_0^T (u_{mt},v)\eta(t)\,dt
=-\int_0^T (u_m,v)\eta'(t)\,dt.
```


Không có số hạng biên vì $\eta$ có giá compact trong $(0,T)$. Cho $m\to\infty$, từ hội tụ yếu của $u_{mt}$ và hội tụ mạnh (hoặc yếu) của $u_m$, ta thu được


```math
\int_0^T(z,v)\eta(t)\,dt
=-\int_0^T(u,v)\eta'(t)\,dt.
```


Theo định nghĩa đạo hàm yếu theo thời gian, $z=u_t\in L^2(0,T;H)$. Do đó $u\in H^1(0,T;H)$ và


```math
u_{mt}\rightharpoonup u_t
\qquad\text{trong }L^2(0,T;H).
```


**Tại sao cần hàm thử thời gian?** Hội tụ yếu trong không gian phụ thuộc thời gian được kiểm tra qua các tích phân trên $(0,T)$, không phải bằng cách lấy giới hạn tại từng thời điểm. Hàm thử trơn giúp chuyển đạo hàm bằng tích phân từng phần và xác định đúng đạo hàm yếu.

## 11. Chuyển qua giới hạn trong phương trình Galerkin

Cố định chỉ số $i$; khi $m\ge i$ ta có


```math
(u_{mt},w_i)+4(u_{mx},w_i')=0.
```


Nhân với $\eta\in C_c^\infty(0,T)$ và tích phân:


```math
\int_0^T(u_{mt},w_i)\eta(t)\,dt+
4\int_0^T(u_{mx},w_i')\eta(t)\,dt=0.
```


Vì $w_i\eta$ và $w_i'\eta$ là những hàm thử cố định thuộc $L^2(0,T;H)$, hai số hạng hội tụ lần lượt về các số hạng chứa $u_t$ và $u_x$. Ta có


```math
\int_0^T[(u_t,w_i)+4(u_x,w_i')]\eta(t)\,dt=0.
```


Do tính tùy ý của $\eta$,


```math
(u_t,w_i)+4(u_x,w_i')=0
\quad\text{với hầu hết }t\in(0,T).
```


Vì các chỉ số $i$ đếm được, ta có thể lấy một tập thời gian có độ đo đầy đủ mà đẳng thức trên đúng với mọi $i$. Bằng tính tuyến tính, đẳng thức đúng với mọi tổ hợp tuyến tính hữu hạn của các $w_i$ trên tập đó. Với mỗi thời điểm thuộc tập này, ánh xạ $v\mapsto (u_t,v)+4(u_x,v_x)$ liên tục trên $V$ nhờ Cauchy–Schwarz và Poincaré. Từ tính trù mật trong $V$, suy ra


```math
\boxed{(u_t,v)+4(u_x,v_x)=0,\qquad
\forall v\in H_0^1(\Omega),\quad\text{hầu hết }t\in(0,T).}
```


Đây là dạng yếu của PDE ban đầu. Chú ý rằng cần tính trù mật trong $H_0^1$, không chỉ trong $L^2$, vì dạng yếu chứa đạo hàm $v_x$.

## 12. Khôi phục điều kiện đầu và biên

Do $u_m\to u$ trong $C([0,T];H)$, đặc biệt


```math
\|u_m(0)-u(0)\|\le\sup_{0\le t\le T}\|u_m(t)-u(t)\|\longrightarrow0.
```


Mặt khác, $u_m(0)=P_mu_0\to u_0$ mạnh trong $H$ nhờ tính đầy đủ. Tính duy nhất của giới hạn cho


```math
\boxed{u(0)=u_0\quad\text{trong }L^2(\Omega).}
```


Nhờ $u\in L^\infty(0,T;V)$, với hầu hết $t$ ta có $u(t)\in H_0^1(\Omega)$, tức $u(0,t)=u(\pi,t)=0$ theo nghĩa vết.

**Vai trò của hội tụ mạnh theo thời gian:** giúp ta thu được giá trị tại $t=0$. Chỉ từ hội tụ yếu sao trong $L^\infty$, không thể thay trực tiếp $t=0$. Một cách khác là sử dụng hàm thử thời gian triệt tiêu tại $T$ nhưng không nhất thiết triệt tiêu tại 0 để khôi phục dữ liệu đầu qua số hạng biên.

Vậy nghiệm yếu đã được xây dựng trên khoảng thời gian tùy ý $[0,T]$.

## 13. Tính duy nhất và nghiệm toàn cục

Giả sử $u_1,u_2$ là hai nghiệm trong lớp đã xây dựng. Đặt $w=u_1-u_2$. Khi ấy


```math
(w_t,v)+4(w_x,v_x)=0,\qquad w(0)=0.
```


Chọn $v=w(t)\in V$ với hầu hết $t$. Vì $w\in H^1(0,T;H)$, quy tắc đạo hàm chuẩn bình phương đúng hầu khắp. Ta được


```math
\frac12\frac{d}{dt}\|w(t)\|^2+4\|w_x(t)\|^2=0.
```


Tích phân theo thời gian:


```math
\|w(t)\|^2+8\int_0^t\|w_x(s)\|^2\,ds=\|w(0)\|^2=0.
```


Cả hai số hạng đều không âm, suy ra $\|w(t)\|=0$ với mọi $t\in[0,T]$. Vậy $u_1=u_2$ trong lớp nghiệm đang xét. Không cần chứng minh thêm $w_t=0$ để suy ra tính duy nhất.

Vì $T>0$ tùy ý và nghiệm trên các khoảng thời gian khác nhau trùng nhau trên phần giao theo tính duy nhất, nghiệm tồn tại duy nhất trên mọi khoảng thời gian hữu hạn, tức tồn tại toàn cục.

## 14. Công thức nghiệm chính xác

Từ nghiệm Galerkin ở mục 6, ta có chuỗi


```math
\boxed{u(x,t)=\frac8\pi\sum_{k=0}^\infty
\frac{e^{-4(2k+1)^2t}}{(2k+1)^3}\sin((2k+1)x).}
```


Thật vậy, toàn bộ dãy $u_m$ hội tụ đều trên $[0,\pi]\times[0,T]$ về hàm được xác định bởi chuỗi này, vì mỗi số hạng có độ lớn không vượt quá $8/(\pi j^3)$ và chuỗi cận hội tụ. Theo tiêu chuẩn Weierstrass, giới hạn đều cũng là giới hạn trong $C([0,T];H)$, nên trùng với nghiệm yếu đã xây dựng.

Tại $t=0$, chuỗi hội tụ đều, đồng thời hội tụ trong $H$ đến $u_0$; vì cả hai hàm liên tục nên bằng nhau tại mọi $x\in[0,\pi]$.

Với mỗi $\tau>0$, chuỗi các đạo hàm $u_t$ và $u_{xx}$ hội tụ tuyệt đối và đều trên $[0,\pi]\times[\tau,T]$ do cận lần lượt tỷ lệ với $e^{-4j^2\tau}/j$ và $e^{-4j^2\tau}/j$. Chuỗi đạo hàm bậc một theo không gian cũng hội tụ đều. Ta được phép lấy đạo hàm từng số hạng, và hai vế $u_t$ và $4u_{xx}$ bằng nhau. Do đó nghiệm thỏa mãn PDE theo nghĩa cổ điển khi $t>0$. Không khẳng định $u_t,u_{xx}$ liên tục tại cả hai góc $t=0$ (dữ liệu đầu có $u_0''=-2$ ở hai đầu trong khi biên bằng 0 theo thời gian).




Kết quả đúng với phương pháp tách biến đã trình bày tại [bài giải cùng điều kiện đầu](https://github.com/trongeiu/mathcorner/issues/7).

## 15. Sai số Galerkin và vai trò của thời gian

Theo đẳng thức Parseval,


```math
\begin{aligned}
u-u_m&=\sum_{j=m+1}^\infty a_j e^{-4j^2t}w_j,\\
\|u(t)-u_m(t)\|^2&=\sum_{j=m+1}^\infty |a_j|^2e^{-8j^2t}\\
&=\frac{32}{\pi}\sum_{\substack{j>m\\j\ \mathrm{lẻ}}}\frac{e^{-8j^2t}}{j^6}.
\end{aligned}
```


Vì $j\ge m+1$,


```math
\begin{aligned}
\|u(t)-u_m(t)\|^2
&\le e^{-8(m+1)^2t}\sum_{j>m}|a_j|^2\\
&\le\frac{e^{-8(m+1)^2t}}{(m+1)^2}\sum_{j>m}j^2|a_j|^2\\
&\le\frac{\pi^3}{3(m+1)^2}e^{-8(m+1)^2t}.
\end{aligned}
```


Vậy


```math
\boxed{\|u(t)-u_m(t)\|\le
\frac{\pi^{3/2}}{\sqrt3(m+1)}e^{-4(m+1)^2t}.}
```



![Sai số L2 theo số chiều m trên thang log](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/heat-galerkin-1d/13-sai-so.svg)

*Hình 13. Sai số được tính gần đúng từ công thức đuôi Parseval (400 số hạng sau m). Tăng m làm sai số không tăng; m chẵn không thêm mode mới vì hệ số chẵn bằng 0.*


Trong bài toán này, sai số tuyệt đối tại mỗi $t$ giảm khi tăng $m$ và không tăng khi thời gian tăng. Các mode tần số cao suy giảm nhanh hơn các mode thấp. Đây là tính chất đặc biệt hữu ích của phương trình truyền nhiệt tuyến tính, không nên khái quát vô điều kiện cho mọi PDE hoặc cho sai số tương đối.

## 16. Suy giảm mũ của năng lượng

Đặt


```math
E(t)=\frac12\|u(t)\|^2.
```


Thử dạng yếu với $u(t)$ và dùng quy tắc đạo hàm chuẩn bình phương:


```math
E'(t)+4\|u_x(t)\|^2=0.
```


Theo bất đẳng thức Poincaré trên $(0,\pi)$ với trị riêng đầu tiên $\lambda_1=1$,


```math
\|u_x\|^2\ge\lambda_1\|u\|^2=\|u\|^2.
```


Do đó $E'(t)\le-8E(t)$, hay $E'(t)+8E(t)\le0$. Nhân với $e^{8t}$:


```math
\frac{d}{dt}\bigl[e^{8t}E(t)\bigr]\le0.
```


Tích phân từ $0$ đến $t$ (cũng là dạng cơ bản của bất đẳng thức Gronwall) cho


```math
\boxed{E(t)\le E(0)e^{-8t}=\frac{\pi^5}{60}e^{-8t}.}
```


![Đường năng lượng chuẩn hóa và cận mũ](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/heat-galerkin-1d/14-decay.svg)

*Hình 14. Năng lượng thực (tính bằng tổng 121 mode) không vượt quá cận e⁻⁸ᵗ; hai đường rất gần nhau vì thành phần sin x chiếm ưu thế.*


Vì vậy $\|u(t)\|\le\|u_0\|e^{-4t}$. Không nhầm tốc độ suy giảm của năng lượng bình phương với tốc độ suy giảm của chuẩn nghiệm.

## 17. Tách biến và Galerkin: giống và khác nhau

| Tách biến | Faedo–Galerkin |
| --- | --- |
| Tìm nghiệm dạng $X(x)T(t)$, rồi dùng phương pháp chồng chất tuyến tính | Tìm nghiệm hữu hạn chiều $u_m=\sum_{j=1}^m c_{mj}w_j$ |
| Giải bài toán trị riêng và ODE thời gian | Xây dựng hệ ODE từ dạng yếu |
| Tìm trực tiếp chuỗi nghiệm, kiểm tra hội tụ và điều kiện đầu | Ước lượng tiên nghiệm, trích dãy con, xác định đạo hàm yếu, qua giới hạn, kiểm tra dữ liệu |
| Đặc biệt hiệu quả với PDE tuyến tính có cấu trúc tách được | Hiệu quả cả trong chứng minh tồn tại cho nhiều PDE phi tuyến |

**Khung chứng minh cần ghi nhớ khi nghiên cứu PDE:**

1. Chọn cơ sở phù hợp với toán tử và điều kiện biên.
2. Xây dựng không gian hữu hạn chiều $V_m$ và phép chiếu dữ liệu đầu.
3. Giải hệ Galerkin (hoặc dùng định lý tồn tại ODE nếu hệ phi tuyến).
4. Xây dựng các ước lượng tiên nghiệm độc lập với $m$; dùng chúng để kéo dài nghiệm nếu cần.
5. Áp dụng compact yếu, yếu sao và mạnh thích hợp.
6. Xác định giới hạn đạo hàm và từng số hạng của phương trình.
7. Khôi phục điều kiện đầu và điều kiện biên.
8. Chứng minh tồn tại, duy nhất và nghiên cứu tính chất nghiệm.

Trong bài toán phi tuyến, bước 3 thường không có nghiệm tường minh. Ta không cần biết công thức của các hệ số; điều quan trọng là khống chế được chúng, thu được dãy hội tụ và xác định phương trình giới hạn.

## Thảo luận

- Vì sao khi qua giới hạn ta phải cố định chỉ số $i$ trước khi cho $m\to\infty$?
- Nếu chỉ giả thiết $u_0\in L^2(\Omega)$, phải thay đổi ước lượng đạo hàm thời gian ra sao?
- Với một phương trình truyền nhiệt phi tuyến, ở bước nào ta bắt đầu cần hội tụ mạnh hoặc hội tụ của gradient?

Mời mọi người góp ý, đặt câu hỏi hoặc chia sẻ cách giải khác trong phần bình luận.

Đọc thêm: [Tách biến với cùng dữ liệu đầu](https://github.com/trongeiu/mathcorner/issues/7) · [Bessel](https://github.com/trongeiu/mathcorner/issues/8) · [Banach–Alaoglu](https://github.com/trongeiu/mathcorner/issues/9).
