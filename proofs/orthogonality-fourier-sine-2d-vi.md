# Tại sao hệ tích các hàm sin trong hai chiều vẫn trực giao?

Khi nghiên cứu phương trình truyền nhiệt và phương pháp Faedo–Galerkin trong một chiều, chúng ta thường sử dụng hệ hàm riêng $\{\sin(mx)\}_{m\geq 1}$ trên $(0,\pi)$. Khi mở rộng sang hai chiều, một câu hỏi tự nhiên xuất hiện: nếu nhân hai hàm sin với nhau, liệu hệ hàm mới có còn trực giao hay không?

Xét miền hình vuông $\Omega=(0,\pi)\times(0,\pi)$ và hệ hàm

```math
w_{mn}(x,y)=\sin(mx)\sin(ny),\qquad m,n=1,2,\ldots.
```

Ta sẽ chứng minh rằng hệ này trực giao, trực chuẩn sau khi chuẩn hóa, và đầy đủ trong $L^2(\Omega)$.

## 1. Tích vô hướng trong một và hai chiều

Trong $L^2(0,\pi)$ (xét các hàm thực), tích vô hướng là

```math
(f,g)=\int_0^\pi f(x)g(x)\,dx.
```

Trong $L^2(\Omega)$, định nghĩa tương ứng là

```math
(f,g)=\int_\Omega f(x,y)g(x,y)\,dx\,dy
=\int_0^\pi\int_0^\pi f(x,y)g(x,y)\,dx\,dy.
```

Hai hàm khác không được gọi là trực giao nếu tích vô hướng của chúng bằng $0$.

## 2. Chứng minh tính trực giao

Xét hai hàm $w_{mn}(x,y)=\sin(mx)\sin(ny)$ và $w_{pq}(x,y)=\sin(px)\sin(qy)$. Theo định lý Fubini,

```math
\begin{aligned}
(w_{mn},w_{pq})
&=\int_0^\pi\int_0^\pi
\sin(mx)\sin(ny)\sin(px)\sin(qy)\,dx\,dy\\
&=\left(\int_0^\pi\sin(mx)\sin(px)\,dx\right)
\left(\int_0^\pi\sin(ny)\sin(qy)\,dy\right).
\end{aligned}
```

Từ tính trực giao của hệ Fourier sin một chiều, ta có

```math
\int_0^\pi\sin(mx)\sin(px)\,dx
=\frac{\pi}{2}\delta_{mp},
```

trong đó $\delta_{mp}=1$ nếu $m=p$ và bằng $0$ nếu $m\ne p$. Tương tự,

```math
\int_0^\pi\sin(ny)\sin(qy)\,dy
=\frac{\pi}{2}\delta_{nq}.
```

Do đó,

```math
\boxed{(w_{mn},w_{pq})=\frac{\pi^2}{4}\delta_{mp}\delta_{nq}.}
```

Hay viết tường minh,

```math
(w_{mn},w_{pq})=
\begin{cases}
0,& (m,n)\ne(p,q),\\[4pt]
\frac{\pi^2}{4},&(m,n)=(p,q).
\end{cases}
```

Như vậy, chỉ cần một trong hai chỉ số khác nhau thì tích vô hướng đã bằng không. Không nhất thiết cả hai chỉ số đều khác nhau.

## 3. Ví dụ và hình minh họa

Xét $w_{12}=\sin x\sin(2y)$ và $w_{13}=\sin x\sin(3y)$. Hai hàm có cùng thành phần theo biến $x$, nhưng

```math
\begin{aligned}
(w_{12},w_{13})
&=\int_0^\pi\sin^2x\,dx
\int_0^\pi\sin(2y)\sin(3y)\,dy\\
&=\frac{\pi}{2}\cdot 0=0.
\end{aligned}
```

![Bản đồ màu của bốn hàm riêng Fourier sin hai chiều](images/fourier-sine-2d.svg)

*Hình 1. Bản đồ màu của bốn hàm riêng trên miền hình vuông. Màu đỏ biểu thị giá trị dương, màu xanh biểu thị giá trị âm. Hình được tính từ chính các hàm sin, với cùng thang giá trị từ -1 đến 1. Chẳng hạn, khi nhân hai hàm ở hàng trên, tích có dấu trái ngược ở hai nửa theo phương x và các phần tích phân triệt tiêu nhau. Trực giao không có nghĩa là tích của hai hàm bằng 0 tại mọi điểm.*

## 4. Chuẩn hóa hệ hàm

Lấy $(p,q)=(m,n)$ trong công thức trên, ta thu được

```math
\|w_{mn}\|_{L^2(\Omega)}^2=\frac{\pi^2}{4},
\qquad
\|w_{mn}\|_{L^2(\Omega)}=\frac{\pi}{2}.
```

Vì vậy, đặt

```math
\boxed{\varphi_{mn}(x,y)=\frac{2}{\pi}\sin(mx)\sin(ny).}
```

Khi đó,

```math
(\varphi_{mn},\varphi_{pq})=\delta_{mp}\delta_{nq}.
```

Hệ $\{\varphi_{mn}\}_{m,n\geq1}$ là một hệ trực chuẩn trong $L^2(\Omega)$.

## 5. Vì sao hệ này còn đầy đủ?

Tính trực giao không tự động suy ra tính đầy đủ. Để chứng minh tính đầy đủ, giả sử $f\in L^2(\Omega)$ thỏa mãn

```math
(f,\varphi_{mn})=0,\qquad \forall m,n\ge1.
```

Đối với mỗi $n$, đặt

```math
g_n(x)=\int_0^\pi f(x,y)\sin(ny)\,dy.
```

Theo bất đẳng thức Cauchy–Schwarz và định lý Fubini, $g_n\in L^2(0,\pi)$. Giả thiết trực giao cho ta

```math
\int_0^\pi g_n(x)\sin(mx)\,dx=0,\qquad \forall m\ge1.
```

Do hệ Fourier sin một chiều đầy đủ, suy ra $g_n(x)=0$ đối với hầu hết $x$. Vì tập chỉ số $n$ đếm được, ta có thể chọn cùng một tập có độ đo đầy đủ sao cho với mọi $x$ trong tập đó, $f(x,\cdot)\in L^2(0,\pi)$ và

```math
\int_0^\pi f(x,y)\sin(ny)\,dy=0,\qquad \forall n\ge1.
```

Áp dụng tính đầy đủ của hệ sin một lần nữa theo biến $y$, suy ra $f(x,y)=0$ hầu khắp trong $\Omega$.

Vậy phần bù trực giao của không gian sinh bởi hệ $\{\varphi_{mn}\}$ chỉ chứa hàm không. Do đó,

```math
\boxed{\overline{\operatorname{span}\{\varphi_{mn}:m,n\ge1\}}^{L^2(\Omega)}
=L^2(\Omega).}
```

Đây chính là một cơ sở trực chuẩn đầy đủ của không gian Hilbert $L^2(\Omega)$.

## 6. Liên hệ với phương trình truyền nhiệt và Faedo–Galerkin

Xét phương trình truyền nhiệt hai chiều

```math
u_t=4\Delta u=4(u_{xx}+u_{yy}),
\qquad u|_{\partial\Omega}=0.
```

Các hàm $\varphi_{mn}$ thỏa mãn bài toán trị riêng

```math
-\Delta\varphi_{mn}=(m^2+n^2)\varphi_{mn},\qquad
\varphi_{mn}|_{\partial\Omega}=0.
```

Do đó, trong phương pháp Faedo–Galerkin, ta có thể chọn không gian hữu hạn chiều

```math
V_N=\operatorname{span}\{\varphi_{mn}:1\le m,n\le N\}
```

và nghiệm xấp xỉ

```math
u_N(x,y,t)=
\sum_{m=1}^{N}\sum_{n=1}^{N}c_{mn}(t)\varphi_{mn}(x,y).
```

Tính trực chuẩn và quan hệ trị riêng giúp hệ Galerkin trở thành các phương trình độc lập

```math
c_{mn}'(t)+4(m^2+n^2)c_{mn}(t)=0.
```

Đây là lý do cả phương pháp tách biến và Faedo–Galerkin đều sử dụng cùng một hệ hàm riêng trong bài toán truyền nhiệt tuyến tính trên miền hình vuông.

## 7. Mở rộng sang nhiều chiều

Trên miền $\Omega_d=(0,\pi)^d$, với $d$ là số nguyên dương hữu hạn, ta có cơ sở trực chuẩn

```math
\boxed{
\varphi_{\boldsymbol n}(x_1,\ldots,x_d)=
\left(\frac{2}{\pi}\right)^{d/2}
\prod_{i=1}^d\sin(n_i x_i),
\qquad n_i\ge1.
}
```

Trị riêng tương ứng của toán tử $-\Delta$ là

```math
\lambda_{\boldsymbol n}=\sum_{i=1}^d n_i^2.
```

Cách xây dựng này liên quan đến tích tensor của các không gian Hilbert. Tuy nhiên, trên một miền có hình dạng tổng quát, các hàm riêng của toán tử Laplace không nhất thiết có dạng tích các hàm sin.

## Thảo luận

Bạn có thể để lại câu hỏi, góp ý hoặc cách chứng minh khác ở phần bình luận. Mọi ý kiến đều được hoan nghênh!

[**Tham gia thảo luận và bình luận tại đây**](https://github.com/trongeiu/mathcorner/issues/3).
