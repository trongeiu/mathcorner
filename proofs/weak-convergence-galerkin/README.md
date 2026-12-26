# Vì sao dãy hàm bị chặn có thể trích dãy con hội tụ yếu trong phương pháp Faedo–Galerkin?

Khi học giải tích, ta quen với dãy số $a_1,a_2,\ldots$ và định lý Bolzano–Weierstrass. Nhưng trong phương pháp Faedo–Galerkin, đối tượng của ta là dãy **hàm** $u_1,u_2,\ldots$. Làm thế nào những hàm này có thể hội tụ về một hàm khác? Và tại sao hàm giới hạn lại trở thành nghiệm của PDE?

Bài viết đi từ trực giác hình học đến chứng minh trong không gian Hilbert, rồi áp dụng vào bài toán truyền nhiệt một chiều.

## 1. Dãy con không có nghĩa là giá trị nhỏ hơn

Xét $a_n=1+(-1)^n/n$. Ta có hai dãy con

$$
a_{2k}=1+\frac{1}{2k}\longrightarrow1,\qquad
a_{2k-1}=1-\frac{1}{2k-1}\longrightarrow1.
$$

![Hai dãy con chẵn và lẻ cùng hội tụ về 1](01-day-con.svg)

*Hình 1. Dãy con chẵn nằm trên giới hạn, dãy con lẻ nằm dưới giới hạn.*

Dãy con của $(a_n)$ có dạng $(a_{n_k})$, với $n_1<n_2<\cdots$. Chữ “con” chỉ việc chọn lại các chỉ số theo thứ tự, không phải quan hệ lớn nhỏ giữa các giá trị.

Trong Galerkin cũng vậy, $(u_{m_k})$ là một dãy con của $(u_m)$. Ta không khẳng định $u_{m_k}(x,t)\le u(x,t)$.

## 2. Một hàm cũng có thể được xem như một vectơ

Xét không gian Hilbert $H=L^2(0,\pi)$ với tích vô hướng và chuẩn

$$
(f,g)_H=\int_0^\pi f(x)g(x)\,dx,\qquad
\|f\|_H=\left(\int_0^\pi |f(x)|^2\,dx\right)^{1/2}.
$$

Mỗi phần tử của $H$ là một lớp các hàm bằng nhau hầu khắp nơi. Ta thường gọi ngắn gọn là một hàm. Tương tự vectơ trong $\mathbb R^3$, ta có thể cộng, nhân với vô hướng, tính độ dài, góc và hình chiếu giữa các phần tử của $H$.

Ví dụ, đặt

$$
u_m(x)=x+\frac{\sin x}{m},\qquad u(x)=x.
$$

![Các đồ thị của dãy hàm tiến tới đường thẳng](02-day-ham.svg)

*Hình 2. Mỗi đường cong là một phần tử của dãy. Không phải mỗi giá trị tại một điểm là một phần tử của dãy.*

Khi $m$ tăng, đồ thị $u_m$ tiến gần đồ thị $u$. Để nói chính xác “tiến gần”, ta cần chỉ định một chuẩn hoặc một kiểu hội tụ.

## 3. Hội tụ mạnh và tính bị chặn

Ta nói $u_m\to u$ mạnh trong $H$ nếu $\|u_m-u\|_H\to0$.

Với ví dụ trên,

$$
\begin{aligned}
\|u_m-u\|_{L^2}^2
&=\int_0^\pi\frac{\sin^2 x}{m^2}\,dx
=\frac{\pi}{2m^2},\\
\|u_m-u\|_{L^2}
&=\frac1m\sqrt{\frac\pi2}\longrightarrow0.
\end{aligned}
$$

![Đo sai khác giữa hai hàm](03-chuan.svg)

*Hình 3. Chuẩn L² đo sai khác của cả hàm, không chỉ tại một điểm.*

Tương tự, dãy $(u_m)$ bị chặn trong $H$ nếu tồn tại $C>0$ sao cho $\|u_m\|_H\le C$ với mọi $m$. Đây là đánh giá về **chuẩn**, không nhất thiết là đánh giá điểm $|u_m(x)|\le C$.

| Dãy số | Dãy hàm trong $H$ |
|---|---|
| $a_n\in\mathbb R$ | $u_m\in H$ |
| $\lvert a_n\rvert\le C$ | $\|u_m\|_H\le C$ |
| $\lvert a_n-a\rvert\to0$ | $\|u_m-u\|_H\to0$ |

## 4. Tại sao bị chặn chưa đủ để hội tụ mạnh?

Trong $\mathbb R^d$, mọi dãy bị chặn có dãy con hội tụ theo chuẩn Euclid. Nhưng trong không gian Hilbert vô hạn chiều, điều này không còn đúng.

Xét $w_m(x)=\sin(mx)$ trong $L^2(0,\pi)$. Do tính trực giao,

$$
(w_m,w_n)_H=\begin{cases}
0,&m\ne n,\\
\pi/2,&m=n.
\end{cases}
$$

Ta có $\|w_m\|_H=\sqrt{\pi/2}$ với mọi $m$, nên dãy bị chặn. Mặt khác, với $m\ne n$,

$$
\|w_m-w_n\|_H^2
=\|w_m\|_H^2+\|w_n\|_H^2-2(w_m,w_n)_H
=\pi.
$$

Do đó không có dãy con nào là dãy Cauchy theo chuẩn, nên không có dãy con hội tụ mạnh.

![Dãy sin dao động ở tần số ngày càng cao](04-dao-dong.svg)

*Hình 4. Các hàm dao động nhanh hơn nhưng độ dài L² không giảm.*

## 5. Hội tụ yếu là gì? Hãy nhìn qua tọa độ Fourier

Trong một không gian Hilbert $H$, ta nói $w_m\rightharpoonup w$ nếu

$$
(w_m,v)_H\longrightarrow(w,v)_H
\quad\text{với mọi }v\in H.
$$

Ở đây $v$ là một phần tử kiểm tra cố định. Hội tụ yếu đòi hỏi mọi phép đo bằng tích vô hướng như vậy đều hội tụ; nó không đòi hỏi khoảng cách theo chuẩn giữa $w_m$ và $w$ tiến về 0.

Đặt $e_m=\sqrt{2/\pi}\sin(mx)$. Hệ $(e_m)$ là cơ sở trực chuẩn của $L^2(0,\pi)$.

Nếu $v\in L^2(0,\pi)$, bất đẳng thức Bessel cho

$$
\sum_{m=1}^\infty |(v,e_m)_H|^2\le \|v\|_H^2.
$$

Vì chuỗi số không âm này hội tụ nên $(v,e_m)_H\to0$. Do đó $e_m\rightharpoonup0$, và tương tự $\sin(mx)\rightharpoonup0$ trong $L^2(0,\pi)$.

![Năng lượng di chuyển sang các tọa độ trực chuẩn mới](05-toa-do.svg)

*Hình 5. Mỗi tọa độ cố định cuối cùng bằng 0, nhưng chuẩn của mỗi vectơ eₘ vẫn bằng 1.*

Điều này không có nghĩa là $\sin(mx)$ tiến tới 0 tại từng điểm. Chẳng hạn tại $x=\pi/2$, các giá trị lần lượt là $1,0,-1,0,\ldots$ và không hội tụ.

> Hội tụ mạnh kéo theo hội tụ yếu; chiều ngược lại nói chung không đúng.

## 6. Vì sao dãy bị chặn trong Hilbert có dãy con hội tụ yếu?

**Định lý compact yếu theo dãy.** Cho $H$ là không gian Hilbert và $(u_m)$ là dãy bị chặn trong $H$. Khi đó tồn tại $u\in H$ và dãy con $(u_{m_k})$ sao cho $u_{m_k}\rightharpoonup u$ trong $H$.

Ta chứng minh trực tiếp trong trường hợp Hilbert khả ly (có cơ sở trực chuẩn đếm được). Đây là trường hợp của các không gian đang dùng trong bài toán truyền nhiệt.

Giả sử $\|u_m\|_H\le C$ và $(e_j)_{j\ge1}$ là cơ sở trực chuẩn.

**Bước 1.** Đặt $a_{m,j}=(u_m,e_j)_H$. Với mỗi $j$ cố định,

$$
|a_{m,j}|\le\|u_m\|_H\|e_j\|_H\le C.
$$

Như vậy, tuy $u_m$ là hàm, từng tọa độ $a_{m,j}$ lại là **số thực**. Ta có thể áp dụng Bolzano–Weierstrass cho dãy số này.

**Bước 2.** Trích một dãy con sao cho tọa độ thứ nhất hội tụ. Từ dãy con đó, tiếp tục trích để tọa độ thứ hai hội tụ. Lặp lại và chọn dãy đường chéo $(u_{m_k})$ sao cho với mọi $j$ cố định,

$$
(u_{m_k},e_j)_H\longrightarrow a_j.
$$

![Cách trích dãy con lồng nhau và dãy đường chéo](06-compact-yeu.svg)

*Hình 6. Sau bước thứ j, các tọa độ từ 1 đến j đã hội tụ; dãy đường chéo kế thừa mọi tính chất này.*

**Bước 3.** Chứng minh các tọa độ giới hạn tạo thành một phần tử của $H$. Theo Bessel, với mỗi $N$,

$$
\sum_{j=1}^N |a_j|^2
=\lim_{k\to\infty}\sum_{j=1}^N |(u_{m_k},e_j)_H|^2\le C^2.
$$

Cho $N\to\infty$, ta được $\sum_{j=1}^\infty|a_j|^2\le C^2$. Vì $H$ đầy đủ, chuỗi $\sum_{j=1}^\infty a_j e_j$ hội tụ theo chuẩn về một phần tử $u\in H$ và $\|u\|_H\le C$.

**Bước 4.** Với $v\in H$ bất kỳ, đặt $v_N=\sum_{j=1}^N(v,e_j)_H e_j$. Tính đầy đủ của hệ cơ sở cho $\|v-v_N\|_H\to0$. Ta có

$$
|(u_{m_k}-u,v)_H|
\le |(u_{m_k}-u,v_N)_H|+2C\|v-v_N\|_H.
$$

Chọn $N$ đủ lớn để số hạng thứ hai nhỏ tùy ý, rồi chọn $k$ đủ lớn để số hạng thứ nhất nhỏ tùy ý (vì $v_N$ chỉ có hữu hạn tọa độ). Suy ra $(u_{m_k},v)_H\to(u,v)_H$.

Vậy $u_{m_k}\rightharpoonup u$ trong $H$.

Nếu $H$ không khả ly, có thể áp dụng lập luận trên trong không gian con đóng sinh bởi dãy $(u_m)$, rồi dùng phép chiếu trực giao. Tổng quát hơn, trong không gian Banach phản xạ, định lý Eberlein–Šmulian bảo đảm mọi dãy bị chặn có dãy con hội tụ yếu. Banach–Alaoglu nói về compact yếu sao của quả cầu đơn vị trong không gian đối ngẫu; không nên đồng nhất một cách máy móc compact yếu sao với compact theo dãy nếu thiếu giả thiết.

## 7. Áp dụng vào phương pháp Faedo–Galerkin

Xét bài toán quen thuộc

$$
\begin{cases}
u_t=4u_{xx},&0<x<\pi,\quad 0<t<T,\\
u(0,t)=u(\pi,t)=0,&0<t<T,\\
u(x,0)=x,&0<x<\pi.
\end{cases}
$$

Đặt $V=H_0^1(0,\pi)$, $H=L^2(0,\pi)$ và $V'=H^{-1}(0,\pi)$. Ta dùng chuẩn $\|v\|_V=\|v_x\|_H$. Vì $u_0(x)=x$ thuộc $H$ nhưng không thuộc $V$, ta xấp xỉ dữ liệu đầu bằng phép chiếu trực giao $P_m u_0$ lên $V_m=\operatorname{span}\{\sin x,\ldots,\sin(mx)\}$.

Tìm

$$
u_m(x,t)=\sum_{j=1}^m c_{mj}(t)\sin(jx)
$$

thỏa mãn

$$
(u_{mt},v)_H+4(u_{mx},v_x)_H=0
\quad\text{với mọi }v\in V_m,\qquad u_m(0)=P_m u_0.
$$

Chọn $v=u_m(t)$ và tích phân theo thời gian, ta được

$$
\|u_m(t)\|_H^2+8\int_0^t\|u_{mx}(s)\|_H^2\,ds
=\|P_m u_0\|_H^2\le\|u_0\|_H^2=\frac{\pi^3}{3}.
$$

Cận này không phụ thuộc $m$. Vì vậy

$$
\|u_m\|_{L^2(0,T;V)}^2
\le\frac{\pi^3}{24}.
$$

Không gian $L^2(0,T;V)$ là Hilbert, nên theo định lý ở Mục 6, tồn tại một dãy con sao cho

$$
u_{m_k}\rightharpoonup u
\quad\text{trong }L^2(0,T;V).
$$

Lưu ý: $m_k$ tiến tới vô cùng, tức là số hàm cơ sở tiếp tục tăng. Dãy con không phải là một phần của giá trị $u(x,t)$.

![Quá trình từ nghiệm xấp xỉ đến nghiệm yếu](07-galerkin.svg)

*Hình 7. Trích được hàm giới hạn và chứng minh hàm đó là nghiệm là hai bước khác nhau.*

## 8. Hàm giới hạn có phải là nghiệm ngay không?

Chưa. Ta cần nhận diện giới hạn trong phương trình. Đối với bài toán này, vì $u_{mt}\in V_m$ và phép chiếu phổ $P_m$ không làm tăng chuẩn $V$, với $v\in V$,

$$
|\langle u_{mt},v\rangle|
=4|(u_{mx},(P_m v)_x)_H|
\le4\|u_{mx}\|_H\|v\|_V.
$$

Suy ra $(u_{mt})$ bị chặn trong $L^2(0,T;V')$. Sau khi trích tiếp một dãy con, $u_{m_k,t}\rightharpoonup\eta$ trong không gian đó. Tích phân từng phần theo thời gian với hàm thử có giá compact trong $(0,T)$ cho thấy $\eta=u_t$ theo nghĩa phân phối.

Để nhận diện cả điều kiện đầu, lấy $v$ là một tổ hợp hữu hạn các hàm sin và $\phi\in C^\infty([0,T])$ với $\phi(T)=0$. Với $m$ đủ lớn, $v\in V_m$, nên

$$
-\int_0^T(u_m,v)_H\phi'\,dt
+4\int_0^T(u_{mx},v_x)_H\phi\,dt
=(P_m u_0,v)_H\phi(0).
$$

Qua giới hạn theo dãy con, sử dụng hội tụ yếu trong $L^2(0,T;V)$ và $P_m u_0\to u_0$ mạnh trong $H$, ta được

$$
-\int_0^T(u,v)_H\phi'\,dt
+4\int_0^T(u_x,v_x)_H\phi\,dt
=(u_0,v)_H\phi(0).
$$

Do tính trù mật của các tổ hợp sin trong $V$, đẳng thức đúng với mọi $v\in V$. Định lý về bộ ba Gelfand cho đại diện $u\in C([0,T];H)$ từ $u\in L^2(0,T;V)$ và $u_t\in L^2(0,T;V')$. Đẳng thức tích phân trên xác nhận $u(0)=u_0$ trong $H$. Điều kiện biên theo nghĩa vết bằng 0 đến từ $u(t)\in V$ hầu khắp $t$.

Do đó $u$ là nghiệm yếu với

$$
\langle u_t,v\rangle+4(u_x,v_x)_H=0
\quad\text{với mọi }v\in V
$$

hầu khắp thời gian.

Nếu cần hội tụ mạnh để xử lý một số hạng phi tuyến, trên miền hữu hạn này ta có $V\hookrightarrow H$ compact và $H\hookrightarrow V'$ liên tục. Bổ đề Aubin–Lions cùng các ước lượng trên cho một dãy con hội tụ mạnh trong $L^2(0,T;H)$. Đối với bài toán tuyến tính hiện tại, lập luận qua giới hạn ở trên không cần đến hội tụ mạnh này.

## 9. Kiểm tra lại bằng nghiệm Fourier cụ thể

Vì hệ sin trực giao, hệ số Galerkin thỏa mãn $c_{mj}'+4j^2c_{mj}=0$, với

$$
c_{mj}(0)=\frac{2}{\pi}\int_0^\pi x\sin(jx)\,dx
=\frac{2(-1)^{j+1}}{j}.
$$

Vì thế

$$
u_m(x,t)=\sum_{j=1}^m\frac{2(-1)^{j+1}}{j}e^{-4j^2t}\sin(jx).
$$

Và nghiệm là

$$
u(x,t)=\sum_{j=1}^\infty\frac{2(-1)^{j+1}}{j}e^{-4j^2t}\sin(jx).
$$

![Các xấp xỉ Galerkin tại thời điểm dương](08-truyen-nhiet.svg)

*Hình 8. Các tổng riêng với m tăng dần xấp xỉ nghiệm ở t = 0,005. Cả hai đầu bằng 0 theo điều kiện biên.*

Trong ví dụ đặc biệt này, tính trực giao còn cho thấy toàn bộ dãy hội tụ mạnh:

$$
\sup_{0\le t\le T}\|u_m(t)-u(t)\|_H^2
\le 2\pi\sum_{j=m+1}^\infty\frac1{j^2}\longrightarrow0.
$$

Ta có thể chứng minh điều này nhờ biết công thức Fourier. Tuy nhiên, với phương trình phi tuyến phức tạp, thường không có công thức nghiệm chính xác. Đó là lúc phương pháp ước lượng năng lượng, compact yếu và qua giới hạn trở nên đặc biệt hữu ích.

## 10. Ghi nhớ và tự kiểm tra

- Dãy con là chọn các chỉ số, không phải chọn các giá trị nhỏ hơn.
- Một dãy hàm là một dãy vectơ trong không gian hàm.
- Chặn đều trong Hilbert bảo đảm có dãy con hội tụ **yếu**, nhưng không bảo đảm hội tụ mạnh.
- Hàm giới hạn chỉ được gọi là nghiệm sau khi chứng minh thỏa mãn phương trình yếu và các điều kiện cần thiết.

**Bài tập:**

1. Chứng minh $f_m(x)=\sin x/m$ hội tụ mạnh về $0$ trong $H_0^1(0,\pi)$.
2. Chứng minh $\sin(mx)/m$ hội tụ mạnh về $0$ trong $L^2$, nhưng không hội tụ mạnh về $0$ trong $H_0^1$.
3. Dãy $(-1)^m\sin x$ có hội tụ yếu không? Tìm hai dãy con hội tụ mạnh.

**Gợi ý:** (1) dùng chuẩn đạo hàm; (2) chuẩn đạo hàm luôn bằng $\sqrt{\pi/2}$; (3) thử với $v=\sin x$. Hai dãy con chẵn, lẻ có giới hạn lần lượt là $\sin x$ và $-\sin x$.

## Đọc tiếp và thảo luận

- [Định lý Banach–Alaoglu trong phương pháp Galerkin](https://github.com/trongeiu/mathcorner/issues/9)
- [Bất đẳng thức Bessel](https://github.com/trongeiu/mathcorner/issues/8)
- [Bài toán truyền nhiệt bằng Faedo–Galerkin](https://github.com/trongeiu/mathcorner/issues/10)
- [Hàm, phiếm hàm và toán tử](https://github.com/trongeiu/mathcorner/issues/12)

**Câu hỏi thảo luận:** Theo bạn, tại sao sự hội tụ của từng tọa độ Fourier kết hợp với tính bị chặn đều đủ để suy ra hội tụ yếu, nhưng chưa đủ để suy ra hội tụ mạnh? Hãy thử giải thích bằng hình học hoặc một ví dụ khác.
