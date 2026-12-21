# Giải phương trình truyền nhiệt hai chiều bằng phương pháp tách biến

Sau khi giải phương trình truyền nhiệt một chiều bằng phương pháp tách biến, chúng ta mở rộng bài toán sang hai biến không gian. Mục tiêu là tìm nghiệm trên miền hình vuông bằng hệ Fourier sin hai chiều, đồng thời hiểu mối liên hệ với nghiệm một chiều.

## 1. Phát biểu bài toán

Xét tấm kim loại trên miền $\Omega=(0,\pi)\times(0,\pi)$, với nhiệt độ ban đầu $u_0(x,y)=xy$. Bốn cạnh được giữ ở nhiệt độ bằng không khi $t>0$.

```math
\boxed{
\begin{cases}
u_t=4(u_{xx}+u_{yy}), & (x,y)\in\Omega,\ t>0,\\
u(0,y,t)=u(\pi,y,t)=0, & 0<y<\pi,\ t>0,\\
u(x,0,t)=u(x,\pi,t)=0, & 0<x<\pi,\ t>0,\\
u(x,y,0)=xy, &(x,y)\in\Omega.
\end{cases}}
```

Ở đây, $u_0\in L^2(\Omega)$, nhưng $u_0\notin H_0^1(\Omega)$ vì vết của hàm trên cạnh $x=\pi$ và cạnh $y=\pi$ không bằng không. Ta sẽ kiểm tra điều kiện ban đầu theo nghĩa $L^2$ và tại các điểm bên trong miền.

## 2. Tách biến

Tìm nghiệm không tầm thường dưới dạng $u(x,y,t)=X(x)Y(y)T(t)$. Khi đó

```math
u_t=XYT',\qquad u_{xx}=X''YT,\qquad u_{yy}=XY''T.
```

Thay vào phương trình, ta được $XYT'=4(X''YT+XY''T)$. Chia hai vế cho $4XYT$ tại những điểm tích này khác không,

```math
\frac{T'}{4T}=\frac{X''}{X}+\frac{Y''}{Y}.
```

Vế trái chỉ phụ thuộc vào thời gian, vế phải chỉ phụ thuộc vào các biến không gian, nên cả hai bằng một hằng số $-\lambda$. Tiếp tục tách hai biến $x$ và $y$ bằng cách đặt

```math
\frac{X''}{X}=-\alpha,\qquad
\frac{Y''}{Y}=-\beta,\qquad
\lambda=\alpha+\beta.
```

Ta thu được ba phương trình vi phân thường

```math
\boxed{\begin{cases}
X''+\alpha X=0,\\
Y''+\beta Y=0,\\
T'+4(\alpha+\beta)T=0.
\end{cases}}
```

## 3. Giải các bài toán trị riêng theo biến không gian

Điều kiện biên dẫn đến

```math
\begin{cases}
X''+\alpha X=0,\\
X(0)=X(\pi)=0,
\end{cases}
\qquad
\begin{cases}
Y''+\beta Y=0,\\
Y(0)=Y(\pi)=0.
\end{cases}
```

Nếu $\alpha=0$, nghiệm $X=A+Bx$ cùng hai điều kiện biên cho $A=B=0$. Nếu $\alpha<0$, đặt $\alpha=-a^2$, $a>0$. Từ $X=Ae^{ax}+Be^{-ax}$ và hai điều kiện biên, ta có $B=-A$ và $A(e^{a\pi}-e^{-a\pi})=0$, nên chỉ có nghiệm tầm thường.

Với $\alpha>0$, nghiệm tổng quát là

```math
X(x)=A\cos(\sqrt{\alpha}x)+B\sin(\sqrt{\alpha}x).
```

Từ $X(0)=0$, suy ra $A=0$. Từ $X(\pi)=0$, suy ra $B\sin(\sqrt{\alpha}\pi)=0$. Để nghiệm khác không, cần $\sqrt{\alpha}=m$, với $m=1,2,\ldots$. Giải tương tự theo biến $y$, ta thu được

```math
\boxed{
\alpha_m=m^2,\quad X_m(x)=\sin(mx),\qquad
\beta_n=n^2,\quad Y_n(y)=\sin(ny).
}
```

Do đó, các trị riêng và hàm riêng tương ứng của toán tử Laplace âm trên $\Omega$ là

```math
\lambda_{mn}=m^2+n^2,\qquad
w_{mn}(x,y)=\sin(mx)\sin(ny).
```

Cụ thể, $-\Delta w_{mn}=(m^2+n^2)w_{mn}$ và $w_{mn}=0$ trên biên.

## 4. Giải phương trình theo thời gian

Ứng với mỗi cặp chỉ số $(m,n)$, phương trình thời gian trở thành

```math
T_{mn}'+4(m^2+n^2)T_{mn}=0.
```

Giải phương trình này bằng tách biến (và kể cả nghiệm không), ta được

```math
T_{mn}(t)=C_{mn}e^{-4(m^2+n^2)t}.
```

Mỗi nghiệm riêng có dạng

```math
u_{mn}(x,y,t)=C_{mn}e^{-4(m^2+n^2)t}\sin(mx)\sin(ny).
```

Do phương trình tuyến tính thuần nhất, ta xây dựng chuỗi nghiệm bằng nguyên lý chồng chất:

```math
\boxed{
u(x,y,t)=\sum_{m=1}^{\infty}\sum_{n=1}^{\infty}
C_{mn}e^{-4(m^2+n^2)t}\sin(mx)\sin(ny).
}
```

Tính hợp lệ của chuỗi vô hạn sẽ được kiểm tra ở phần 7.

## 5. Xác định hệ số Fourier hai chiều

Từ điều kiện đầu, cần khai triển $xy$ theo hệ Fourier sin hai chiều trong $L^2(\Omega)$:

```math
xy=\sum_{m=1}^{\infty}\sum_{n=1}^{\infty}
C_{mn}\sin(mx)\sin(ny).
```

Theo tính trực giao,

```math
\int_\Omega w_{mn}w_{pq}\,dx\,dy
=\frac{\pi^2}{4}\delta_{mp}\delta_{nq}.
```

Hệ này đầy đủ trong $L^2(\Omega)$. Xem [bài chứng minh tính trực giao và tính đầy đủ](https://github.com/trongeiu/mathcorner/issues/3).

Lấy tích vô hướng với $w_{pq}$, ta thu được

```math
\int_\Omega xy\sin(px)\sin(qy)\,dx\,dy
=\frac{\pi^2}{4}C_{pq}.
```

Do đó, sau khi đổi lại chỉ số,

```math
C_{mn}=\frac4{\pi^2}\int_0^\pi\int_0^\pi
xy\sin(mx)\sin(ny)\,dx\,dy.
```

Sử dụng định lý Fubini,

```math
C_{mn}=\frac4{\pi^2}
\left(\int_0^\pi x\sin(mx)\,dx\right)
\left(\int_0^\pi y\sin(ny)\,dy\right).
```

Tích phân từng phần cho ta

```math
\begin{aligned}
\int_0^\pi x\sin(mx)\,dx
&=\left[-\frac{x\cos(mx)}m\right]_0^\pi
+\frac1m\int_0^\pi\cos(mx)\,dx\\
&=\frac{\pi(-1)^{m+1}}m.
\end{aligned}
```

Tương tự,

```math
\int_0^\pi y\sin(ny)\,dy=\frac{\pi(-1)^{n+1}}n.
```

Vậy

```math
\begin{aligned}
C_{mn}
&=\frac4{\pi^2}\frac{\pi(-1)^{m+1}}m
\frac{\pi(-1)^{n+1}}n\\
&=\boxed{\frac{4(-1)^{m+n}}{mn}}.
\end{aligned}
```

## 6. Nghiệm chính xác

Thay hệ số vào chuỗi nghiệm, ta thu được

```math
\boxed{
u(x,y,t)=4\sum_{m=1}^{\infty}\sum_{n=1}^{\infty}
\frac{(-1)^{m+n}}{mn}
e^{-4(m^2+n^2)t}\sin(mx)\sin(ny).
}
```

Các số hạng đầu (nhóm theo trị riêng) là

```math
\begin{aligned}
u(x,y,t)={}&4e^{-8t}\sin x\sin y\\
&-2e^{-20t}\big[\sin x\sin(2y)+\sin(2x)\sin y\big]\\
&+e^{-32t}\sin(2x)\sin(2y)\\
&+\frac43e^{-40t}\big[\sin(3x)\sin y+\sin x\sin(3y)\big]
+\cdots.
\end{aligned}
```

![Phân bố nhiệt độ hai chiều tại bốn thời điểm](images/heat-equation-2d.svg)

*Hình 1. Nhiệt độ ban đầu và nghiệm tại $t=0.025$, $0.1$, $0.3$. Hình đầu lấy trực tiếp từ $xy$; ba hình còn lại được tính từ chuỗi Fourier, dùng 100 số hạng theo mỗi chiều. Tất cả dùng chung thang màu từ $0$ tới $\pi^2$.*

## 7. Kiểm tra nghiệm và điều kiện đầu

**Phương trình và điều kiện biên.** Với mỗi $\tau>0$, các chuỗi của $u$, $u_t$, $u_{xx}$ và $u_{yy}$ hội tụ tuyệt đối và đều trên $[0,\pi]^2\times[\tau,\infty)$, do các hệ số sau khi lấy đạo hàm chỉ tăng theo lũy thừa của chỉ số trong khi nhân tử mũ suy giảm như $e^{-4(m^2+n^2)\tau}$. Bởi vậy có thể lấy đạo hàm từng số hạng, từ đó kiểm tra $u_t=4\Delta u$. Mỗi số hạng đều triệt tiêu trên bốn cạnh.

**Điều kiện đầu theo nghĩa $L^2$.** Từ đẳng thức Parseval,

```math
\begin{aligned}
\|u(\cdot,\cdot,t)-u_0\|_{L^2(\Omega)}^2
=4\pi^2\sum_{m=1}^{\infty}\sum_{n=1}^{\infty}
\frac{(1-e^{-4(m^2+n^2)t})^2}{m^2n^2}.
\end{aligned}
```

Mỗi số hạng tiến về không khi $t\to0^+$ và bị chặn bởi $1/(m^2n^2)$, một chuỗi kép hội tụ. Theo định lý hội tụ bị chặn cho chuỗi, suy ra

```math
\boxed{\lim_{t\to0^+}\|u(\cdot,\cdot,t)-u_0\|_{L^2(\Omega)}=0.}
```

Điều kiện đầu không tương thích với điều kiện biên tại $x=\pi$ hoặc $y=\pi$ (trừ các điểm mà $xy=0$), nên nghiệm không liên tục tới toàn bộ biên tại $t=0$.

**Tính duy nhất.** Trong lớp nghiệm năng lượng $u\in L^2(0,T;H_0^1(\Omega))$, $u_t\in L^2(0,T;H^{-1}(\Omega))$, nghiệm có đại diện liên tục theo thời gian trong $L^2(\Omega)$. Chuỗi nghiệm trên thuộc lớp này nhờ tính trực giao và ước lượng năng lượng của các tổng hữu hạn. Nếu $u_1,u_2$ cùng là nghiệm, áp dụng đồng nhất thức năng lượng cho $w=u_1-u_2$ với $w(0)=0$ cho ta

```math
\|w(t)\|_{L^2}^2+8\int_0^t\|\nabla w(s)\|_{L^2}^2\,ds=0.
```

Vì vậy $w=0$, tức nghiệm là duy nhất.

## 8. Mối liên hệ với bài toán một chiều

Đặt $v(s,t)$ là nghiệm của bài toán truyền nhiệt một chiều với điều kiện đầu $v(s,0)=s$ và điều kiện biên Dirichlet thuần nhất:

```math
v(s,t)=2\sum_{j=1}^{\infty}
\frac{(-1)^{j+1}}j e^{-4j^2t}\sin(js).
```

Do chuỗi hội tụ tuyệt đối khi $t>0$, ta có thể nhân hai chuỗi và nhận ra rằng

```math
\boxed{u(x,y,t)=v(x,t)v(y,t).}
```

Thật vậy,

```math
\begin{aligned}
u_t&=v_t(x,t)v(y,t)+v(x,t)v_t(y,t)\\
&=4v_{xx}(x,t)v(y,t)+4v(x,t)v_{yy}(y,t)\\
&=4(u_{xx}+u_{yy}).
\end{aligned}
```

Ở mỗi điểm bên trong miền, nghiệm một chiều hội tụ về điều kiện đầu khi $t\to0^+$, nên $u(x,y,t)\to xy$. Đọc thêm [lời giải một chiều](https://github.com/trongeiu/mathcorner/issues/2).

Kết quả tích hai nghiệm này có được nhờ miền là hình vuông, toán tử Laplace tách được và dữ liệu đầu $xy$ có dạng tích. Nếu điều kiện đầu không có dạng tích, thông thường cần toàn bộ khai triển Fourier kép.

## Thảo luận

Mời mọi người để lại câu hỏi, góp ý hoặc cách giải khác ở phần bình luận.

[**Tham gia thảo luận và bình luận tại đây**](https://github.com/trongeiu/mathcorner/issues/4).
