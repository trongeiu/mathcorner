# Phương trình truyền nhiệt với $u_0(x)=2\sin(3x)+5\sin(4x)$

Thành phần nào quyết định hình dạng của nghiệm khi thời gian đủ lớn? Ban đầu, biên độ của $\sin(4x)$ lớn gấp $2{,}5$ lần biên độ của $\sin(3x)$. Ta sẽ dùng phương pháp tách biến để tìm thời điểm hai biên độ đổi thứ tự.

## 1. Bài toán

$$
\begin{cases}
u_t=4u_{xx}, & 0<x<\pi,\quad t>0,\\
u(0,t)=u(\pi,t)=0, & t>0,\\
u(x,0)=2\sin(3x)+5\sin(4x), & 0\le x\le\pi.
\end{cases}
$$

![Đồ thị nhiệt độ ban đầu trên đoạn từ 0 đến π](1.svg)

Ta có $u_0(0)=u_0(\pi)=0$. Vì $u_0$ trơn và triệt tiêu ở hai đầu nên $u_0\in H^2(0,\pi)\cap H_0^1(0,\pi)$. Trong [bài trước với dữ liệu đầu là hàm đồng nhất](../heat-linear-l2/README.md), giá trị tại đầu phải là $\pi$, khác với giá trị biên được áp đặt khi $t>0$.

## 2. Tách biến và tìm các hàm riêng

Đặt $u(x,t)=X(x)T(t)$ với cả hai thừa số đều không đồng nhất bằng không. Từ $XT'=4X''T$, tại những điểm có $XT\ne0$ ta được

$$
\frac{T'(t)}{4T(t)}=\frac{X''(x)}{X(x)}=-\lambda.
$$

Hai vế phụ thuộc vào hai biến độc lập nên cùng bằng một hằng số. Kết hợp với điều kiện biên, ta thu được

$$
\begin{cases}
X''+\lambda X=0,\\
X(0)=X(\pi)=0,
\end{cases}
\qquad T'+4\lambda T=0.
$$

- **Nếu $\lambda=0$**, nghiệm $X=Ax+B$ thỏa $B=A\pi+B=0$, nên $X\equiv0$.
- **Nếu $\lambda=-\mu^2<0$**, với $\mu>0$, ta có $X=A\cosh(\mu x)+B\sinh(\mu x)$. Điều kiện tại $0$ cho $A=0$. Vì $\sinh(\mu\pi)>0$, điều kiện tại $\pi$ cho $B=0$.
- **Nếu $\lambda=\mu^2>0$**, với $\mu>0$, ta có $X=A\cos(\mu x)+B\sin(\mu x)$. Điều kiện tại $0$ cho $A=0$. Để $B\ne0$, ta cần $\sin(\mu\pi)=0$, tức là $\mu=n$ với $n=1,2,\ldots$

Vậy $\lambda_n=n^2$ và ta chọn $X_n(x)=\sin(nx)$.

![Hàm riêng thứ ba và thứ tư](2.svg)

Hãy đếm số khoảng giữa hai điểm triệt tiêu liên tiếp của mỗi hàm trên hình. Hàm thứ ba có ba nửa sóng, còn hàm thứ tư có bốn nửa sóng.

## 3. Giải phương trình theo thời gian

Với mỗi $n$, ta có

$$
T_n'+4n^2T_n=0,\qquad
\frac{d}{dt}\left(e^{4n^2t}T_n(t)\right)=0.
$$

Do đó $T_n(t)=b_ne^{-4n^2t}$. Theo nguyên lý chồng chất, ta tìm nghiệm dưới dạng

$$
u(x,t)=\sum_{n=1}^{\infty}b_ne^{-4n^2t}\sin(nx).
$$

Tại $t=0$, ta cần khai triển $u_0$ theo hệ sine. Có thể đọc ngay hai hệ số từ đề bài. Ta vẫn tính tích phân để thấy vai trò của tính trực giao.

## 4. Tính các hệ số Fourier

Đặt $I_{mn}=\int_0^\pi\sin(mx)\sin(nx)\,dx$. Từ công thức tích thành tổng,

$$
I_{mn}=\frac12\int_0^\pi
[\cos((m-n)x)-\cos((m+n)x)]\,dx
=\begin{cases}
0,&m\ne n,\\
\pi/2,&m=n.
\end{cases}
$$

![Các miền dương và âm của tích hai hàm riêng](3.svg)

Với $m=3$ và $n=4$, phép đổi biến $x\mapsto\pi-x$ giữ nguyên $\sin(3x)$ và đổi dấu $\sin(4x)$. Vì thế mỗi miền dương có một miền âm đối xứng với diện tích bằng nhau.

$$
\begin{aligned}
b_n&=\frac{2}{\pi}\int_0^\pi u_0(x)\sin(nx)\,dx\\
&=\frac4\pi I_{3n}+\frac{10}\pi I_{4n}.
\end{aligned}
$$

Suy ra $b_3=(4/\pi)(\pi/2)=2$, $b_4=(10/\pi)(\pi/2)=5$ và mọi hệ số còn lại đều bằng không.

![Chỉ hai cột tại n bằng 3 và 4 có chiều cao khác 0](4.svg)

## 5. Nghiệm chính xác và phép kiểm tra

$$
\boxed{u(x,t)=2e^{-36t}\sin(3x)+5e^{-64t}\sin(4x).}
$$

Tổng chỉ có hai số hạng nên ta có thể lấy đạo hàm trực tiếp, kể cả tại thời điểm đầu theo phía phải.

$$
\begin{aligned}
u_t&=-72e^{-36t}\sin(3x)-320e^{-64t}\sin(4x),\\
u_x&=6e^{-36t}\cos(3x)+20e^{-64t}\cos(4x),\\
u_{xx}&=-18e^{-36t}\sin(3x)-80e^{-64t}\sin(4x).
\end{aligned}
$$

Do đó $u_t=4u_{xx}$. Cả hai hàm sine đều triệt tiêu tại $0$ và $\pi$. Khi $t=0$, hai thừa số mũ đều bằng $1$, nên ta thu lại đúng $u_0$.

**Tính duy nhất.** Nếu $w$ là hiệu hai nghiệm cổ điển trơn đến biên, thì $w$ có dữ liệu đầu và biên bằng không. Nhân phương trình của $w$ với $w$ rồi tích phân từng phần, ta được

$$
\frac12\frac{d}{dt}\|w(t)\|_{L^2}^2=-4\|w_x(t)\|_{L^2}^2\le0.
$$

Vì chuẩn ban đầu bằng không nên $w\equiv0$.

## 6. Khi nào thành phần thứ ba chiếm ưu thế?

Tỉ số giữa hai biên độ là $\frac{5}{2}e^{-28t}$. Tỉ số này bằng $1$ tại

$$
t_*=\frac{\ln(5/2)}{28}\approx0{,}03272.
$$

![Giao điểm của hai đường biên độ](5.svg)

Sau $t_*$, biên độ của thành phần thứ ba lớn hơn. Đây là so sánh biên độ của hai hàm sine trên cả đoạn. Tại một điểm cụ thể, chẳng hạn $x=\pi/3$, thành phần thứ ba luôn bằng không.

![Nghiệm tại bốn thời điểm từ 0 đến 0,06](6.svg)

Nhờ tính trực giao, số hạng chéo trong bình phương chuẩn biến mất. Ta có

$$
\|u(t)\|_{L^2}^2=\frac{\pi}{2}(4e^{-72t}+25e^{-128t})
\le e^{-72t}\|u_0\|_{L^2}^2.
$$

Lấy căn hai vế cho ta $\|u(t)\|_{L^2}\le e^{-36t}\|u_0\|_{L^2}$. Tốc độ $36$ xuất phát từ chỉ số nhỏ nhất có hệ số khác không, ở đây là $n=3$.

## 7. Liên hệ với phương pháp Faedo–Galerkin

Chọn $V_m=\operatorname{span}\{\sin x,\ldots,\sin(mx)\}$ và lấy dữ liệu đầu bằng hình chiếu trực giao của $u_0$ lên $V_m$. Thử phương trình Galerkin với từng $\sin(jx)$, tính trực giao cho ta $c_j'+4j^2c_j=0$ với $c_j(0)=b_j$. Vì thế nghiệm Galerkin chính là tổng Fourier cắt tại $m$.

![Phần chênh lệch giữa nghiệm chính xác và nghiệm Galerkin ba chiều](7.svg)

Khi $m=3$, phần bị bỏ sót là $5e^{-64t}\sin(4x)$. Do $\|\sin(4x)\|_{L^2}=\sqrt{\pi/2}$, ta thu được

$$
\|u(t)-u_m(t)\|_{L^2}=
\begin{cases}
\|u(t)\|_{L^2},&m=1,2,\\
5\sqrt{\pi/2}\,e^{-64t},&m=3,\\
0,&m\ge4.
\end{cases}
$$

![Sai số Galerkin bằng không từ m bằng 4](8.svg)

**Có cần đến bốn chiều không?** Với cách lấy lần lượt các hàm riêng từ $n=1$, ta cần đến $m=4$. Nếu biết trước dữ liệu đầu chỉ chứa hai thành phần, ta có thể chọn ngay $\operatorname{span}\{\sin(3x),\sin(4x)\}$. Không gian hai chiều này đủ vì đạo hàm bậc hai theo $x$ biến mỗi hàm cơ sở thành một bội của chính nó.
