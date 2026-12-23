# Tiêu chuẩn Weierstrass qua hình ảnh và mô hình tương tác

Ở [bài về phương trình truyền nhiệt](https://github.com/trongeiu/mathcorner/issues/5), ta đã chặn từng số hạng của chuỗi nghiệm bởi $4/n^2$. Vì sao một đánh giá cho từng số hạng lại giúp kiểm soát sai số của cả tổng trên mọi vị trí của thanh?

## Quan sát dải màu cam

![Tổng riêng màu xanh tiến sát đường tím khi m tăng từ 1 lên 3 rồi 10. Dải cam thu hẹp trên toàn đoạn.](https://raw.githubusercontent.com/trongeiu/mathcorner/main/proofs/weierstrass/Weierstrass.png)

**[Tải mô hình tương tác](https://github.com/trongeiu/mathcorner/raw/refs/heads/main/proofs/weierstrass/Weierstrass.html)** · Mở tệp HTML bằng trình duyệt và nhấn **Chạy thử** hoặc kéo thanh trượt.

Hãy nhìn đầu trái của mỗi hình, tại $x=0$. Đường xanh chạm mép dưới của dải cam. Khoảng cách từ đó đến đường tím giảm từ khoảng $0{,}645$ xuống $0{,}284$ rồi $0{,}095$. Vì sao vị trí này đặc biệt?

## Từ một điểm đến toàn đoạn

Xét tổng riêng và tổng vô hạn

$$
S_m(x)=\sum_{n=1}^m\frac{\cos(nx)}{n^2},\qquad
S(x)=\sum_{n=1}^\infty\frac{\cos(nx)}{n^2},\qquad 0\le x\le\pi.
$$

Vì $|\cos(nx)|\le 1$, ta có thể dùng cùng một cận cho phần đuôi tại mọi $x$.

$$
|S(x)-S_m(x)|\le \sum_{n=m+1}^\infty\frac{1}{n^2}=R_m.
$$

Tại $x=0$, mọi cosin đều bằng 1 nên dấu bằng xảy ra. Vì vậy, nửa bề rộng theo phương thẳng đứng của dải cam chính là sai số lớn nhất.

$$
\max_{0\le x\le\pi}|S(x)-S_m(x)|
=R_m=\frac{\pi^2}{6}-\sum_{n=1}^m\frac{1}{n^2}
\le\int_m^\infty\frac{ds}{s^2}=\frac1m.
$$

Chẳng hạn, giữ lại 10 số hạng là đủ để sai số nhỏ hơn $0{,}1$ trên **toàn bộ đoạn**. Ta chỉ cần chọn $m$ một lần cho mọi $x$. Đó là ý nghĩa của hội tụ đều.

## Tiêu chuẩn Weierstrass

Giả sử $|f_n(x)|\le M_n$ với mọi $x\in D$, trong đó $M_n$ độc lập với $x$. Nếu $\sum_{n=1}^\infty M_n$ hội tụ thì $\sum_{n=1}^\infty f_n(x)$ hội tụ tuyệt đối và đều trên $D$.

Điểm mấu chốt là tổng các cận của **tất cả các số hạng còn lại** tiến về 0. Riêng điều kiện $M_n\to 0$ chưa đủ, như ví dụ $f_n(x)=1/n$ cho thấy.

## Trở lại bài truyền nhiệt

Với $u_0(x)=x(\pi-x)$, ta đã có $|C_n|\le 4/n^2$. Vì vậy, với mọi $t\ge 0$ và $x\in[0,\pi]$,

$$
|C_ne^{-4n^2t}\sin(nx)|\le\frac{4}{n^2}.
$$

Nếu $u_m$ là tổng của $m$ số hạng đầu trong chuỗi nghiệm $u$, ta thu được

$$
\sup_{x\in[0,\pi],\,t\ge 0}|u(x,t)-u_m(x,t)|\le 4R_m\le\frac4m.
$$

Lần này cùng một dải sai số áp dụng được cho cả vị trí lẫn thời gian.

**Cùng thảo luận.** Nếu thay $\cos(nx)$ bằng $\sin(nx)$ trong ví dụ đầu, cận $R_m$ vẫn đúng. Liệu sai số tại $x=0$ có còn đạt cận đó không?
