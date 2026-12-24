# Hàm, phiếm hàm và toán tử: Từ giải tích cơ bản đến phương trình đạo hàm riêng

Khi tìm hiểu phương pháp Faedo–Galerkin, ta thường gặp các khái niệm như phiếm hàm năng lượng, toán tử Laplace, không gian đối ngẫu và $H^{-1}(\Omega)$. Tại sao đạo hàm theo thời gian $u_t$ của nghiệm truyền nhiệt lại có thể là một phiếm hàm? Bài viết này bắt đầu từ những ví dụ rất quen thuộc để trả lời câu hỏi ấy.

## 1. Hàm số (function)

Xét $f:\mathbb R\to\mathbb R$ được cho bởi $f(x)=x^2$. Khi chọn $x=3$, ta nhận được $f(3)=9$.

![Hàm số đưa 3 thành 9](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/function-functional-operator/01-ham-so.svg)

*Hình 1. Ví dụ về hàm số có đầu vào và đầu ra là số thực.*


Về mặt tổng quát, một hàm là ánh xạ gán cho mỗi phần tử của tập xác định đúng một phần tử của tập đích. Đầu vào và đầu ra không nhất thiết là số.

## 2. Phiếm hàm (functional)

Bây giờ, xét không gian $X=L^2(0,\pi)$ (các hàm thực). Mỗi phần tử của $X$ là một lớp hàm bình phương khả tích. Ta định nghĩa

```math
F:X\longrightarrow\mathbb R,\qquad F(u)=\int_0^\pi u(x)\,dx.
```

Khi chọn $u(x)=\sin x$, ta có

```math
F(u)=\int_0^\pi\sin x\,dx=[-\cos x]_0^\pi=2.
```

![Tích phân hàm sin thành số 2](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/function-functional-operator/02-phiem-ham.svg)

*Hình 2. Thay vì đưa một giá trị x vào, ta đưa toàn bộ hàm u vào để nhận một số.*


Thử thêm ba hàm khác nhau:

```math
\begin{aligned}
F(\sin x)&=2,\\
F(\sin 2x)&=0,\\
F(\sin 3x)&=\frac23.
\end{aligned}
```

![Ba đồ thị sin và giá trị tích phân](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/function-functional-operator/03-dien-tich.svg)

*Hình 3. Tích phân là diện tích có dấu; vì thế hai miền trái dấu của sin(2x) triệt tiêu nhau.*


**Phiếm hàm** là ánh xạ nhận một phần tử của không gian vectơ làm đầu vào và trả về một vô hướng. Đầu vào có thể là hàm số, vectơ hữu hạn chiều, hay phần tử của một không gian trừu tượng.

## 3. Phiếm hàm tuyến tính và phi tuyến

Một phiếm hàm $F$ là tuyến tính nếu với mọi $u,v\in X$ và $\alpha,\beta\in\mathbb R$,

```math
F(\alpha u+\beta v)=\alpha F(u)+\beta F(v).
```

Ví dụ $F(u)=\int_0^\pi u\,dx$ tuyến tính nhờ tính tuyến tính của tích phân.

Ngược lại, $G(u)=\int_0^\pi |u|^2 dx$ không tuyến tính. Thật vậy,

```math
G(2u)=4G(u),\qquad F(2u)=2F(u).
```

![So sánh tích phân và bình phương chuẩn](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/function-functional-operator/04-tuyen-tinh.svg)

*Hình 4. Hai quy tắc có cách phản ứng khác nhau khi nhân đôi đầu vào.*


Những phiếm hàm năng lượng quen thuộc trong PDE thường phi tuyến, chẳng hạn

```math
J(u)=\frac12\|\nabla u\|_{L^2}^2-\frac1p\|u\|_{L^p}^p,\qquad I(u)=\|\nabla u\|_{L^2}^2-\|u\|_{L^p}^p.
```

Ta xét chúng trên không gian mà các số hạng đều hữu hạn. Trong phương pháp giếng thế năng, giá trị của $J$ và $I$ cho ta thông tin về nghiệm mà không cần biết mọi giá trị điểm của nghiệm.

## 4. Toán tử (operator)

Xét toán tử đạo hàm $D:H^1(0,\pi)\to L^2(0,\pi)$, $Du=u_x$. Với $u(x)=\sin x$, ta có $Du(x)=\cos x$.

![Đạo hàm biến đồ thị sin thành cos](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/function-functional-operator/05-toan-tu.svg)

*Hình 5. Toán tử đạo hàm biến một hàm thành một hàm khác.*


| Khái niệm | Ví dụ | Đầu vào | Đầu ra |
| --- | --- | --- | --- |
| Hàm số (ví dụ sơ cấp) | $f(x)=x^2$ | Số | Số |
| Phiếm hàm | $F(u)=\int_\Omega u\,dx$ | Hàm | Số |
| Toán tử (ví dụ PDE) | $Du=u_x$ | Hàm | Hàm |

Đây là cách phân biệt trực quan, không phải ba lớp ánh xạ loại trừ nhau. Chẳng hạn, một phiếm hàm tuyến tính cũng là toán tử tuyến tính nhận giá trị vô hướng.

## 5. Không gian đối ngẫu (dual space)

Với $X$ là một không gian định chuẩn thực, không gian đối ngẫu liên tục được định nghĩa bởi

```math
X^*=\{F:X\to\mathbb R:\ F\text{ tuyến tính và liên tục}\}.
```

Ví dụ, nếu $X=\mathbb R^2$ thì mọi phần tử của $X^*$ đều có dạng $F(x,y)=ax+by$, với $a,b$ là các số thực cố định.

![Không gian vectơ và tập các phiếm hàm tuyến tính](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/function-functional-operator/06-doi-ngau.svg)

*Hình 6. X chứa vectơ; X* chứa các quy tắc tuyến tính liên tục tác động lên vectơ.*


Một phiếm hàm tuyến tính $F$ liên tục khi và chỉ khi tồn tại $C\ge0$ sao cho

```math
|F(v)|\le C\|v\|_X,\qquad \forall v\in X.
```

Chuẩn của $F$ được định nghĩa bởi

```math
\|F\|_{X^*}=\sup_{v\in X,\ v\ne0}\frac{|F(v)|}{\|v\|_X}.
```

Ví dụ $F(v)=\int_0^\pi v(x)\,dx$ thuộc $(L^2(0,\pi))^*$ vì Cauchy–Schwarz cho

```math
|F(v)|\le\sqrt{\pi}\|v\|_{L^2}.
```

Chú ý: không gian đối ngẫu không chứa mọi phiếm hàm, mà chỉ chứa các phiếm hàm tuyến tính liên tục.

## 6. Từ $H_0^1$ đến $H^{-1}$

Đặt $\Omega=(0,\pi)$ và $V=H_0^1(\Omega)$. Theo quy ước thông dụng,

```math
\boxed{H^{-1}(\Omega):=(H_0^1(\Omega))^*=V^*.}
```

Trên $V$ ta dùng chuẩn tương đương $\|v\|_V=\|v_x\|_{L^2}$ nhờ bất đẳng thức Poincaré. Chỉ số 0 trong $H_0^1$ diễn tả điều kiện vết bằng 0. Đối ngẫu của $H^1$ nói chung không phải cùng không gian đối ngẫu này.

Mỗi $f\in L^2(\Omega)$ xác định một phiếm hàm $F_f$ trên $V$:

```math
\langle F_f,v\rangle=\int_\Omega f v\,dx,\qquad v\in V.
```

Theo Cauchy–Schwarz và Poincaré,

```math
|\langle F_f,v\rangle|\le\|f\|_{L^2}\|v\|_{L^2}\le C_P\|f\|_{L^2}\|v\|_V.
```

Do $V$ trù mật trong $L^2$, ánh xạ $f\mapsto F_f$ là đơn ánh. Do đó ta đồng nhất $f$ với $F_f$ để thu được các phép nhúng liên tục và trù mật

```math
H_0^1(\Omega)\hookrightarrow L^2(\Omega)\hookrightarrow H^{-1}(\Omega).
```

![Bộ ba không gian Sobolev và đối ngẫu](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/function-functional-operator/07-gelfand.svg)

*Hình 7. H⁻¹ chứa các phần tử có độ chính quy thấp hơn L²; mũi tên là phép nhúng, không phải phép đạo hàm.*


### Một ví dụ thực sự không thuộc L²

Chọn $u(x)=\min\{x,\pi-x\}$ trên $(0,\pi)$. Khi đó $u\in H_0^1$ và đạo hàm yếu $u_x=1$ trên $(0,\pi/2)$, $u_x=-1$ trên $(\pi/2,\pi)$.

Với $v\in H_0^1(0,\pi)$,

```math
\begin{aligned}
\langle u_{xx},v\rangle
&=-\int_0^\pi u_x v_x\,dx\\
&=-\int_0^{\pi/2}v_x\,dx+\int_{\pi/2}^\pi v_x\,dx\\
&=-2v(\pi/2).
\end{aligned}
```

Trong một chiều, đánh giá điểm là phiếm hàm liên tục trên $H_0^1$ vì $|v(\pi/2)|\le\sqrt{\pi/2}\|v_x\|_{L^2}$. Vậy $u_{xx}=-2\delta_{\pi/2}\in H^{-1}$, với $\delta_{\pi/2}$ là phân phối Dirac.
![Hàm mái và phân phối Dirac ở điểm gãy](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/function-functional-operator/08-delta.svg)

*Hình 8. Đạo hàm cấp hai tập trung tại điểm gãy; không thể mô tả nó bằng một hàm L².*


Thật vậy, nếu Dirac được biểu diễn bởi một hàm $f\in L^2$, hãy lấy các hàm thử trơn có giá trị 1 tại $\pi/2$ và giá compact thu hẹp dần về điểm này. Chuẩn $L^2$ của các hàm thử tiến về 0. Khi ấy $\int f v\,dx$ tiến về 0 theo Cauchy–Schwarz, nhưng $\delta_{\pi/2}(v)=1$, mâu thuẫn.

## 7. Áp dụng vào phương trình truyền nhiệt

Xét $u_t=4u_{xx}$ với điều kiện biên Dirichlet thuần nhất. Khi chỉ biết $u\in H_0^1$, ta chưa thể khẳng định $u_{xx}\in L^2$. Tuy nhiên, đạo hàm phân phối cấp hai được xác định bằng

```math
\langle u_{xx},v\rangle=-\int_\Omega u_xv_x\,dx,\qquad v\in V.
```

Do đó dạng yếu của phương trình là

```math
\boxed{\langle u_t,v\rangle=-4\int_\Omega u_xv_x\,dx,\qquad \forall v\in V.}
```

Cauchy–Schwarz cho

```math
|\langle u_t,v\rangle|\le4\|u_x\|_{L^2}\|v_x\|_{L^2},\qquad \|u_t\|_{V^*}\le4\|u_x\|_{L^2}.
```

![Dạng yếu và ước lượng chuẩn đối ngẫu của đạo hàm thời gian](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/function-functional-operator/09-heat.svg)

*Hình 9. Chỉ cần kiểm soát đạo hàm không gian cấp một để chặn đạo hàm thời gian trong H⁻¹.*


Như vậy, $u_t\in H^{-1}$ nghĩa là đạo hàm thời gian được xem như một phiếm hàm tuyến tính liên tục trên $H_0^1$, không phải là “đối ngẫu của riêng hàm u”.

## 8. Tại sao Faedo–Galerkin dùng hội tụ yếu trong $H^{-1}$?

Với cơ sở Fourier sin trực chuẩn, đặt $u_m=\sum_{j=1}^m c_j(t)w_j$, $w_j=\sqrt{2/\pi}\sin(jx)$, và $P_m$ là phép chiếu phổ. Ước lượng năng lượng cho

```math
\|u_m(t)\|_{L^2}^2+8\int_0^t\|u_{mx}(s)\|_{L^2}^2\,ds\le\|u_0\|_{L^2}^2.
```

Với mọi $v\in V$, vì $u_{mt}\in V_m$ và $P_m$ không làm tăng chuẩn $V$,

```math
\begin{aligned}
|\langle u_{mt},v\rangle|
&=|(u_{mt},P_m v)|\\
&=4|(u_{mx},(P_m v)_x)|\\
&\le4\|u_{mx}\|_{L^2}\|v\|_V.
\end{aligned}
```

Suy ra

```math
\int_0^T\|u_{mt}\|_{H^{-1}}^2\,dt
\le16\int_0^T\|u_{mx}\|_{L^2}^2\,dt\le2\|u_0\|_{L^2}^2.
```

Không gian $L^2(0,T;H^{-1})$ là Hilbert, do đó phản xạ. Từ chặn đều ta trích được dãy con hội tụ yếu về $\eta$. Nếu $u_m\rightharpoonup u$ trong $L^2(0,T;V)$, với $\phi\in C_c^\infty(0,T)$ và $v\in V$,

```math
\int_0^T\langle\eta,v\rangle\phi\,dt
=-\int_0^T (u,v)_{L^2}\phi'\,dt.
```

Đây là định nghĩa đạo hàm yếu theo thời gian, nên $\eta=u_t$. Do đó, dọc theo dãy con đã trích,

```math
u_{mt}\rightharpoonup u_t\quad\text{trong }L^2(0,T;H^{-1}(\Omega)).
```

![Từ ước lượng năng lượng đến hội tụ yếu đạo hàm thời gian](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/function-functional-operator/10-galerkin.svg)

*Hình 10. Chặn đều cộng với tính phản xạ cho dãy con hội tụ yếu; tích phân từng phần theo thời gian nhận diện giới hạn.*


Với điều kiện đầu $u_0\in L^2$, ta thường xây dựng nghiệm thuộc

```math
u\in L^\infty(0,T;L^2)\cap L^2(0,T;H_0^1),\qquad
u_t\in L^2(0,T;H^{-1}).
```

Nếu có thêm độ chính quy phù hợp, $u_t$ có thể thuộc $L^2(0,T;L^2)$. Vì thế $H^{-1}$ là không gian mà ước lượng hiện tại bảo đảm, không phải luôn là không gian tốt nhất.

## 9. Bài tập tự kiểm tra

1. Tính $F(u)$ với $u(x)=3\sin(3x)$ và $F(u)=\int_0^\pi u\,dx$.
2. Chứng minh $G(u)=\int_0^\pi u^2 dx$ không tuyến tính.
3. Với $F(v)=\int_0^\pi v_x\cos x\,dx$, chứng minh $F\in H^{-1}(0,\pi)$.
4. Tính $Du$ và $D^2u$ với $u(x)=\sin(2x)$, rồi nêu không gian chứa chúng.

**Gợi ý đáp án:** (1) $2$; (2) dùng $G(2u)=4G(u)$ với $u\ne0$; (3) Cauchy–Schwarz cho $|F(v)|\le\sqrt{\pi/2}\|v_x\|_{L^2}$; (4) $Du=2\cos(2x)$, $D^2u=-4\sin(2x)$; cả hai thuộc $L^2$.

## Đọc tiếp

- [Phương trình truyền nhiệt bằng tách biến với dữ liệu đầu L²](https://github.com/trongeiu/mathcorner/issues/11).
- [Phương pháp Faedo–Galerkin từ cơ sở Hilbert đến nghiệm toàn cục](https://github.com/trongeiu/mathcorner/issues/10).
- [Định lý Banach–Alaoglu trong phương pháp Galerkin](https://github.com/trongeiu/mathcorner/issues/9).

## Thảo luận

Mời mọi người trao đổi: theo bạn, tại sao việc xem đạo hàm như một phiếm hàm lại giúp mở rộng lớp nghiệm của PDE? Bạn có thể tìm thêm một ví dụ thuộc $H^{-1}$ nhưng không thuộc $L^2$ không?
