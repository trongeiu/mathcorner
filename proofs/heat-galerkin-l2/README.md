# Faedo–Galerkin cho phương trình truyền nhiệt với $u_0(x)=x$

**Vì sao đạo hàm của $x$ bằng 1 mà đạo hàm của các xấp xỉ Galerkin lại có chuẩn tăng đến vô cùng?** Ta sẽ tính chính xác cả hai chuẩn, rồi dùng chúng để tìm hiểu sự khác nhau giữa dữ liệu trong $L^2$ và $H_0^1$.

[Giải cùng bài bằng tách biến](../heat-linear-l2/) · [Bài Galerkin với dữ liệu parabol](../heat-equation-1d-faedo-galerkin-vi.md) · [Thảo luận](https://github.com/trongeiu/mathcorner/issues/11)

## 1. Hai điều kiện đầu trên cùng một thanh nhiệt

```math
\begin{cases}
u_t=4u_{xx},&0<x<\pi,\quad 0<t<T,\\
u(0,t)=u(\pi,t)=0,&0<t<T,\\
u(x,0)=u_0(x)=x,&0<x<\pi.
\end{cases}
```

![Hai hàm đều trơn. Chỉ đường parabol có giá trị bằng 0 ở cả hai đầu.](compare-1.svg)

*Hình 1. Hai hàm đều trơn. Chỉ đường parabol có giá trị bằng 0 ở cả hai đầu.*

Ta có $\int_0^\pi x^2\,dx=\pi^3/3$ và $\int_0^\pi |1|^2\,dx=\pi$. Vậy $x\in H^1(0,\pi)$, nhưng vết tại đầu phải bằng $\pi$, nên $x\notin H_0^1(0,\pi)$. Đổi riêng giá trị tại điểm $\pi$ không thay đổi vết Sobolev.

![Tại đầu phải, điều kiện biên bắt đầu có hiệu lực ngay khi thời gian dương.](../heat-linear-l2/01-dieu-kien-dau.svg)

*Hình 2. Tại đầu phải, điều kiện biên bắt đầu có hiệu lực ngay khi thời gian dương.*

Đặt $H=L^2(0,\pi)$, $V=H_0^1(0,\pi)$ và $V'=H^{-1}(0,\pi)$. Ký hiệu $(\cdot,\cdot)$ và $\|\cdot\|$ là tích vô hướng và chuẩn trong $H$. Trên $V$ ta dùng chuẩn $\|v_x\|$, tương đương chuẩn Sobolev nhờ Poincaré.

## 2. Công thức yếu và ý nghĩa của đối ngẫu

Nhân phương trình với $v\in V$ rồi tích phân từng phần theo không gian. Với nghiệm trơn ta có

```math
4\int_0^\pi u_{xx}v\,dx
=4[u_xv]_0^\pi-4\int_0^\pi u_xv_x\,dx=-4(u_x,v_x).
```

Vết của **hàm thử** làm mất số hạng biên. Với $u(t)\in V$, biểu thức bên phải vẫn có nghĩa và phụ thuộc tuyến tính, liên tục vào $v$. Do đó ta tìm

```math
u\in L^2(0,T;V),\qquad u_t\in L^2(0,T;V'),\qquad u(0)=u_0\text{ trong }H
```

sao cho với hầu hết $t$,

```math
\boxed{\langle u_t(t),v\rangle_{V',V}+4(u_x(t),v_x)=0\qquad \forall v\in V.}
```

Ở đây $u_t(t)$ tác động lên $v$ và trả về một số. Ký hiệu $H^{-1}$ không đặt điều kiện biên lên phiếm hàm ấy.

## 3. Từ vô hạn chiều đến hệ gồm m phương trình

Giải $-w_j''=j^2w_j$ với hai đầu bằng 0 rồi chuẩn hóa, ta được

```math
w_j(x)=\sqrt{2/\pi}\sin(jx),\qquad
V_m=\operatorname{span}\{w_1,\ldots,w_m\}.
```

![Mỗi hàm riêng đều thỏa mãn hai điều kiện biên.](../heat-linear-l2/02-ham-rieng.svg)

*Hình 3. Mỗi hàm riêng đều thỏa mãn hai điều kiện biên.*

Hệ này đầy đủ, trực chuẩn trong $H$. Tích phân từng phần cho $(w_j',w_i')=j^2(w_j,w_i)=j^2\delta_{ij}$. Hệ cũng đầy đủ trong $V$ vì nếu $(v_x,w_j')=0$ với mọi $j$, thì $j^2(v,w_j)=0$ với mọi $j$, suy ra $v=0$.

![Khi hai chỉ số khác nhau, các phần diện tích có dấu triệt tiêu nhau.](../heat-linear-l2/03-tich-truc-giao.svg)

*Hình 4. Khi hai chỉ số khác nhau, các phần diện tích có dấu triệt tiêu nhau.*

Đặt $P_mv=\sum_{j=1}^m(v,w_j)w_j$. Vì $(v_x,w_j')=j^2(v,w_j)$, phép chiếu này cũng trực giao theo tích vô hướng của $V$ khi $v\in V$. Do đó $\|(P_mv)_x\|\le\|v_x\|$.

Tìm $u_m=\sum_{j=1}^m c_j(t)w_j$ sao cho

```math
(\partial_t u_m,v)+4(u_{mx},v_x)=0\quad(v\in V_m),\qquad u_m(0)=P_mu_0.
```

Chọn lần lượt $v=w_i$. Ma trận khối lượng $M_{ij}=(w_j,w_i)$ là ma trận đơn vị, còn ma trận độ cứng $K_{ij}=(w_j',w_i')$ là $\operatorname{diag}(1,4,\ldots,m^2)$. Vì vậy hệ $M c'+4Kc=0$ tách thành

```math
c_j'+4j^2c_j=0,\qquad
c_j(0)=\sqrt{\frac2\pi}\left[-\frac{x\cos(jx)}j+\frac{\sin(jx)}{j^2}\right]_0^\pi
=\frac{\sqrt{2\pi}(-1)^{j+1}}j.
```

![Hệ số của sin chưa chuẩn hóa là ](../heat-linear-l2/05-he-so-fourier.svg)

*Hình 5. Hệ số của sin chưa chuẩn hóa là $b_j=\sqrt{2/\pi}\,c_j(0)$.*

Mỗi phương trình có nghiệm duy nhất $c_j(t)=c_j(0)e^{-4j^2t}$ trên mọi khoảng thời gian hữu hạn. Suy ra

```math
\boxed{u_m(x,t)=2\sum_{j=1}^m\frac{(-1)^{j+1}}j e^{-4j^2t}\sin(jx).}
```

![Tại thời điểm ban đầu, mọi tổng riêng đều bằng 0 ở đầu phải. Tính đầy đủ chỉ bảo đảm ở đây rằng ](../heat-linear-l2/06-fourier.svg)

*Hình 6. Tại thời điểm ban đầu, mọi tổng riêng đều bằng 0 ở đầu phải. Tính đầy đủ chỉ bảo đảm ở đây rằng $P_mu_0\to u_0$ trong $H$.*

![Chỉ số càng lớn, thành phần tương ứng càng tắt nhanh khi thời gian tăng.](../heat-linear-l2/04-phan-ra-thoi-gian.svg)

*Hình 7. Chỉ số càng lớn, thành phần tương ứng càng tắt nhanh khi thời gian tăng.*

## 4. Thử bằng chính nghiệm xấp xỉ

Vì $u_m(t)\in V_m$, ta chọn $v=u_m(t)$ và dùng $(\partial_t u_m,u_m)=\frac12\frac d{dt}\|u_m\|^2$. Tích phân theo thời gian rồi áp dụng bất đẳng thức Bessel cho ta

```math
\boxed{\|u_m(t)\|^2+8\int_0^t\|u_{mx}(s)\|^2\,ds
=\sum_{j=1}^m |c_j(0)|^2\le\|u_0\|^2=\frac{\pi^3}{3}.}
```

![Cả hai dãy hình chiếu đều bị chặn trong ](compare-2.svg)

*Hình 8. Cả hai dãy hình chiếu đều bị chặn trong $H$. Hai giới hạn khác nhau vì hai dữ liệu có chuẩn khác nhau.*

Bỏ lần lượt từng số hạng không âm, ta thu được

```math
\sup_{0\le t\le T}\|u_m(t)\|^2\le\pi^3/3,\qquad
\int_0^T\|u_{mx}\|^2\,dt\le\pi^3/24.
```

Chặn thứ nhất kiểm soát từng thời điểm. Chặn thứ hai chỉ kiểm soát tích phân theo thời gian. Cả hai hằng số đều độc lập với $m$.

## 5. Thử bằng đạo hàm theo thời gian

Vì $\partial_tu_m=\sum c_j'w_j\in V_m$, chọn được $v=\partial_tu_m$. Khi ấy

```math
\|\partial_tu_m\|^2+2\frac d{dt}\|u_{mx}\|^2=0,
```

nên

```math
\boxed{\|u_{mx}(t)\|^2+\frac12\int_0^t\|\partial_su_m(s)\|^2\,ds
=\|(P_mu_0)_x\|^2.}
```

Với $u_0=x$, đạo hàm làm mất thừa số $1/j$ trong hệ số Fourier. Trực giao của hệ cos cho

```math
(P_mx)_x=2\sum_{j=1}^m(-1)^{j+1}\cos(jx),\qquad
\|(P_mx)_x\|^2=4\sum_{j=1}^m\frac\pi2=2\pi m.
```

![Mỗi hàm cơ sở mới đóng góp đúng ](compare-3.svg)

*Hình 9. Mỗi hàm cơ sở mới đóng góp đúng $2\pi$ cho đường màu cam. Đường xanh bị chặn bởi $\pi^3/3$.*

Vì sao không thể thay vế phải bằng $\|1\|^2=\pi$? Đánh giá ổn định trong mục 3 đòi hỏi $v\in V$. Với $v=x$, tích phân từng phần xuất hiện thêm số hạng $[xw_j']_0^\pi=\pi w_j'(\pi)$.

Với $g=x(\pi-x)\in V$, ta có $\|(P_mg)_x\|^2\le\|g_x\|^2=\pi^3/3$. Chính điều này cho chặn đều của $u_m$ trong $L^\infty(0,T;V)$ và $\partial_tu_m$ trong $L^2(0,T;H)$ cho dữ liệu parabol.

![Tích phân theo thời gian đến ](compare-5.svg)

*Hình 10. Tích phân theo thời gian đến $T=1$ tăng theo số hàm cơ sở đối với dữ liệu tuyến tính, còn với dữ liệu parabol nó tiến tới một giới hạn hữu hạn.*

## 6. Vì sao chuyển sang chuẩn đối ngẫu?

Với $v\in V$ tùy ý, ta chưa thể đưa $v$ trực tiếp vào hệ hữu hạn chiều. Nhưng $\partial_tu_m\in V_m$ nên nó trực giao trong $H$ với $v-P_mv$. Do đó

```math
\begin{aligned}
|(\partial_tu_m,v)|
&=|(\partial_tu_m,P_mv)|\\
&=4|(u_{mx},(P_mv)_x)|\\
&\le4\|u_{mx}\|\|v_x\|.
\end{aligned}
```

Lấy supremum trên các $v$ có $\|v_x\|=1$, bình phương rồi tích phân, ta được

```math
\int_0^T\|\partial_tu_m\|_{V'}^2\,dt
\le16\int_0^T\|u_{mx}\|^2\,dt\le\frac{2\pi^3}{3}.
```

Chặn này chỉ dùng ước lượng thứ nhất.

## 7. Trích dãy con và qua giới hạn

Theo Banach–Alaoglu và tính compact yếu trong các không gian Hilbert, sau khi trích dãy con chung, ta có

```math
\begin{aligned}
u_m&\overset{*}{\rightharpoonup}u &&\text{trong }L^\infty(0,T;H),\\
u_m&\rightharpoonup u &&\text{trong }L^2(0,T;V),\\
\partial_tu_m&\rightharpoonup\chi &&\text{trong }L^2(0,T;V').
\end{aligned}
```

Các giới hạn của $u_m$ trùng nhau vì chúng cho cùng kết quả khi thử với các hàm trơn có giá compact. Với $v\in V$ và $\eta\in C_c^\infty(0,T)$, tích phân từng phần rồi qua giới hạn cho

```math
\int_0^T\langle\chi,v\rangle\eta\,dt
=-\int_0^T(u,v)\eta'\,dt.
```

Đây là định nghĩa $\chi=u_t$. Hơn nữa, vì $V$ nhúng compact vào $H$ và $H$ nhúng liên tục vào $V'$, bổ đề Aubin–Lions cho hội tụ mạnh trong $L^2(0,T;H)$ dọc theo một dãy con. Riêng ở đây, tính tuyến tính cho phép qua giới hạn chỉ với hội tụ yếu.

Cố định $i$ và lấy $m\ge i$. Thử với $w_i$, nhân với $\eta$ rồi tích phân. Hai hội tụ yếu cho

```math
\int_0^T\big[\langle u_t,w_i\rangle+4(u_x,w_i')\big]\eta\,dt=0.
```

Vì $\eta$ tùy ý, biểu thức trong ngoặc bằng 0 hầu khắp nơi. Hệ đếm được nên có thể loại một tập thời gian độ đo 0 chung cho mọi $i$. Dùng tính tuyến tính, liên tục và trù mật của hợp các $V_m$ trong $V$, ta thu được công thức yếu cho mọi $v\in V$.

## 8. Nhận lại điều kiện đầu và chứng minh duy nhất

Theo Lions–Magenes, $u\in L^2(0,T;V)$ và $u_t\in L^2(0,T;V')$ cho một đại diện $u\in C([0,T];H)$. Để xác định $u(0)$, lần này chọn $\eta\in C^1([0,T])$ với $\eta(0)=1,\ \eta(T)=0$. Tích phân từng phần trong hệ Galerkin rồi cho $m\to\infty$,

```math
-\int_0^T(u,w_i)\eta'\,dt+4\int_0^T(u_x,w_i')\eta\,dt=(u_0,w_i).
```

Thực hiện cùng phép tính với nghiệm giới hạn, vế phải là $(u(0),w_i)$. Tính đầy đủ trong $H$ cho $u(0)=u_0$.

![Sai số trong chuẩn ](../heat-linear-l2/09-hoi-tu-l2.svg)

*Hình 11. Sai số trong chuẩn $H$ tiến về 0 dù có sự không tương thích ở góc phải.*

Nếu $w$ là hiệu hai nghiệm cùng dữ liệu, dùng $\langle w_t,w\rangle=\frac12\frac d{dt}\|w\|^2$ trong bộ ba $V\subset H\subset V'$. Thử bằng $w$ rồi tích phân,

```math
\|w(t)\|^2+8\int_0^t\|w_x(s)\|^2\,ds=\|w(0)\|^2=0.
```

Suy ra $w=0$. Vì $T$ tùy ý và các nghiệm trùng nhau trên phần giao, ta có nghiệm toàn cục duy nhất.

## 9. Công thức nghiệm và sai số của toàn bộ dãy

Qua giới hạn trong từng hệ số $(u_m,w_j)$ với $m\ge j$, ta xác định được

```math
\boxed{u(x,t)=2\sum_{j=1}^\infty\frac{(-1)^{j+1}}j e^{-4j^2t}\sin(jx).}
```

![Nghiệm Galerkin ở giới hạn trùng với chuỗi thu được bằng tách biến.](../heat-linear-l2/07-nghiem.svg)

*Hình 12. Nghiệm Galerkin ở giới hạn trùng với chuỗi thu được bằng tách biến.*

![Bản đồ nhiệt cho thấy ảnh hưởng của hai đầu thanh theo thời gian.](../heat-linear-l2/12-ban-do-nhiet.svg)

*Hình 13. Bản đồ nhiệt cho thấy ảnh hưởng của hai đầu thanh theo thời gian.*

Parseval và so sánh đuôi chuỗi với tích phân cho

```math
\|u(t)-u_m(t)\|^2=2\pi\sum_{j>m}\frac{e^{-8j^2t}}{j^2}
\le\frac{2\pi}{m}e^{-8(m+1)^2t}.
```

Vậy cả dãy hội tụ mạnh trong $C([0,T];H)$. Đây là kết quả trực tiếp từ công thức sai số.

![Khi thời gian dương, các tần số bị bỏ đi suy giảm rất nhanh.](../heat-linear-l2/10-sai-so-cat.svg)

*Hình 14. Khi thời gian dương, các tần số bị bỏ đi suy giảm rất nhanh.*

## 10. Kiểm tra xem nghiệm thực sự mất tính chính quy ở đâu

Một cận trên tăng đến vô cùng chưa chứng minh được đại lượng cần xét phân kỳ. Ta tính trực tiếp trên nghiệm. Với $t\ge\tau>0$, thừa số mũ thắng mọi lũy thừa của $j$, nên được phép đạo hàm từng số hạng. Trực giao cho

```math
\|u_x(t)\|^2=2\pi\sum_{j\ge1}e^{-8j^2t},\qquad
\|u_t(t)\|^2=32\pi\sum_{j\ge1}j^2e^{-8j^2t}.
```

![Đọc từ phải sang trái để thấy sự thay đổi khi tiến về thời điểm ban đầu. Trục thời gian dùng thang logarit.](compare-4.svg)

*Hình 15. Đọc từ phải sang trái để thấy sự thay đổi khi tiến về thời điểm ban đầu. Trục thời gian dùng thang logarit.*

Khi $t\downarrow0$, theo hội tụ đơn điệu, tổng đầu tăng tới $2\pi\sum_{j\ge1}1=+\infty$. Do đó $u\notin L^\infty(0,T;V)$. Tuy nhiên, theo Tonelli,

```math
\int_0^T\|u_x\|^2dt
=\frac\pi4\sum_{j\ge1}\frac{1-e^{-8j^2T}}{j^2}\le\frac{\pi^3}{24}.
```

![Gần đầu phải, nhiệt độ giảm xuống 0 trong một khoảng ngày càng hẹp khi thời gian tiến về 0.](../heat-linear-l2/08-lop-bien.svg)

*Hình 16. Gần đầu phải, nhiệt độ giảm xuống 0 trong một khoảng ngày càng hẹp khi thời gian tiến về 0.*

Với đạo hàm thời gian, cùng phép tính cho

```math
\int_0^T\|u_t\|^2dt=4\pi\sum_{j\ge1}(1-e^{-8j^2T})=+\infty.
```

Mỗi số hạng trong tổng tiến đến 1. Vì vậy $u_t\notin L^2(0,T;H)$ dù $u_t\in L^2(0,T;V')$. Với mọi $\tau>0$, cả hai chuẩn mạnh đều được kiểm soát trên $[\tau,T]$.

## 11. Tiêu chuẩn chính xác cho dữ liệu tổng quát

Đặt $a_j=(u_0,w_j)$. Do $w_j/j$ là cơ sở trực chuẩn trong $V$, điều kiện $u_0\in V$ tương đương với $\sum j^2|a_j|^2<\infty$. Thật vậy, chiều thuận do Parseval trong $V$. Chiều ngược do các tổng riêng là dãy Cauchy trong $V$ và có giới hạn trong $H$ là $u_0$.

```math
\int_0^T\|u_t\|^2dt
=2\sum_{j\ge1}j^2|a_j|^2(1-e^{-8j^2T}).
```

Vì $1-e^{-8T}\le1-e^{-8j^2T}\le1$, tích phân này hữu hạn **khi và chỉ khi** $u_0\in H_0^1$. Khi ấy hội tụ trội với trọng số $j^2|a_j|^2$ cho tính liên tục theo thời gian trong $V$. Từ $u_{xx}=u_t/4$ ta còn có tính chính quy $H^2$ theo không gian, khả tích bình phương theo thời gian.

| Tính chất được bảo đảm | Giả thiết $u_0\in H$ | Giả thiết $u_0\in V$ |
|---|---|---|
| Liên tục đến thời điểm đầu | $C([0,T];H)$ | $C([0,T];V)$ |
| Bình phương chuẩn khả tích | $L^2(0,T;V)$ | $L^2(0,T;H^2\cap V)$ |
| Đạo hàm theo thời gian | $L^2(0,T;V')$ | $L^2(0,T;H)$ |
| Khi $t>0$ | Trơn vô hạn | Trơn vô hạn |

**Cách đọc bảng.** Vì $V\subset H$, một dữ liệu thuộc $H$ vẫn có thể thuộc $V$. Ví dụ $x$ cho thấy điều gì có thể mất đi khi thiếu giả thiết về vết, còn $x(\pi-x)$ cho thấy điều gì được bảo đảm khi có giả thiết ấy.

### Ghi chú về hình vẽ

Năm đồ thị hai màu dùng hệ số sin $2(-1)^{j+1}/j$ cho hàm tuyến tính và $4(1-(-1)^j)/(\pi j^3)$ cho parabol. Các đồ thị theo $m$ nối các giá trị nguyên từ 1 đến 25. Đồ thị so sánh gradient theo thời gian dùng 300 số hạng với $10^{-4}\le t\le1$. Các hình còn lại lấy từ [bài tách biến cùng dữ liệu](../heat-linear-l2/).

[Đặt câu hỏi hoặc góp ý về hai cách giải tại GitHub Issues #11](https://github.com/trongeiu/mathcorner/issues/11).
