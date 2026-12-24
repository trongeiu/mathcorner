# $H^{-1}$ là gì? Từ một hàm sin đến nghiệm yếu của phương trình nhiệt

Khi gặp $\sin x\in H^{-1}(0,\pi)$, ta có thể thắc mắc **nếu đưa $\pi/2$ vào thì kết quả có bằng 1 không?** Câu trả lời phụ thuộc vào cách ta đang dùng ký hiệu $\sin x$.

## 1. Đưa vào một số hay một hàm?

Với hàm $f(x)=\sin x$, ta chọn một điểm trên trục hoành rồi đọc tung độ.

![Điểm giữa có tung độ 1](1.svg)

Bây giờ giữ cố định $f(x)=\sin x$ và cho cả hàm $v$ thay đổi. Mỗi lần chọn $v$, ta nhân hai hàm rồi tính tích phân.

$$
F(v)=\int_0^\pi \sin x\,v(x)\,dx.
$$

Chọn $v(x)=\sin x$. Đồ thị dưới đây vẽ **tích** $\sin^2 x$. Diện tích dưới đường cong chính là số mà $F$ trả về.

![Đồ thị sin bình phương](2.svg)

$$
F(\sin x)=\int_0^\pi\frac{1-\cos(2x)}{2}\,dx=\frac{\pi}{2}.
$$

Đổi đầu vào thành $v(x)=\sin(2x)$. Phần màu cam nằm dưới trục hoành nên đóng góp âm vào tích phân.

![Hai miền bằng nhau và trái dấu](3.svg)

Thật vậy, nguyên hàm của $2\sin^2x\cos x$ là $\frac23\sin^3x$. Tách tích phân tại $\pi/2$, ta được $F(\sin 2x)=2/3-2/3=0$.

**Thử đoán trước khi xem hình.** Nếu thêm $2\sin(2x)$ vào $\sin x$, kết quả thay đổi bao nhiêu?

![Tích thay đổi nhưng tích phân giữ nguyên](4.svg)

Do tính tuyến tính,

$$
F(\sin x+2\sin 2x)=F(\sin x)+2F(\sin 2x)=\frac{\pi}{2}.
$$

Vậy $F$ chỉ đọc được thành phần đầu tiên trong khai triển Fourier sine của $v$. Cụ thể, hệ số Fourier thứ nhất là $2F(v)/\pi$.

## 2. Khi nào một phiếm hàm thuộc $H^{-1}$?

Xét các hàm thực trên $I=(0,\pi)$. Đặt $V=H_0^1(I)$, gồm các hàm thuộc $L^2(I)$ có đạo hàm yếu thuộc $L^2(I)$ và vết bằng 0 ở hai đầu. Ta dùng chuẩn $\|v\|_V=\|v'\|_2$.

$$
\boxed{H^{-1}(I)=V^*}
$$

Một phần tử của không gian này là một quy tắc $F:V\to\mathbb R$ thỏa hai điều kiện.

- **Tuyến tính.** $F(av+bw)=aF(v)+bF(w)$.
- **Liên tục.** Có một hằng số $C$ dùng được cho mọi $v\in V$ sao cho $|F(v)|\le C\|v'\|_2$.

Hãy phân biệt **$F$ là phiếm hàm** và **$F(v)$ là một số**. Chính $F$ thuộc $H^{-1}$. Số $-1$ ở đây chỉ bậc Sobolev âm.

## 3. Đọc hai mũi tên và hiểu chữ “đồng nhất”

$$
j:\quad f\longmapsto
\underbrace{\left[v\longmapsto\int_0^\pi f(x)v(x)\,dx\right]}_{F_f}.
$$

Đọc từ trong ra ngoài. Mũi tên trong mô tả cách $F_f$ nhận một hàm thử và trả về một số. Mũi tên ngoài mô tả cách $j$ nhận $f$ và tạo ra toàn bộ quy tắc $F_f$.

Với $f\in L^2(I)$, tích phân tuyến tính theo $v$. Cauchy–Schwarz và Poincaré trên $(0,\pi)$ cho

$$
|F_f(v)|\le \|f\|_2\|v\|_2\le \|f\|_2\|v'\|_2.
$$

Vậy $F_f\in H^{-1}$. Nếu $F_f=F_g$ thì $f-g$ trực giao với mọi $v\in V$. Vì $V$ trù mật trong $L^2$, ta có $f=g$ hầu khắp nơi. Do đó ta có thể **đồng nhất** $f$ với ảnh $F_f$ mà vẫn biết duy nhất phần tử $L^2$ ban đầu.

| Ký hiệu | Cách đọc | Kết quả |
|---|---|---|
| $f(\pi/2)$ với $f(x)=\sin x$ | Tính giá trị của hàm sin | $1$ |
| $j(f)$ | Lập phiếm hàm | $F_f$ |
| $\langle j(f),\sin x\rangle$ | Cho phiếm hàm tác động lên hàm sin | $\pi/2$ |

Việc tính tại một điểm ở dòng đầu dùng đại diện liên tục cụ thể. Với một phần tử $L^2$ bất kỳ, thay giá trị tại một điểm vẫn cho cùng lớp tương đương.

## 4. Có gì trong $H^{-1}$ mà $L^2$ không biểu diễn được?

Lấy $a=\pi/2$. Phiếm hàm Dirac $\delta_a(v)=v(a)$ chỉ đọc giá trị tại một điểm. Trên khoảng một chiều, mỗi $v\in V$ có một đại diện liên tục duy nhất.

![Đọc giá trị âm một tại điểm giữa](5.svg)

Vì $v(0)=0$, ta có

$$
|\delta_a(v)|=\left|\int_0^a v'(x)\,dx\right|\le \sqrt a\,\|v'\|_2.
$$

Vậy $\delta_a\in H^{-1}(I)$. Liệu có thể tìm một hàm $f\in L^2$ sao cho $\int_I fv=v(a)$ với mọi $v\in V$?

![Ba tam giác có cùng chiều cao và đáy nhỏ dần](6.svg)

Xét $v_h(x)=\max(1-|x-a|/h,0)$ với $0<h<a$. Các hàm tam giác này thuộc $V$ và

$$
v_h(a)=1,\qquad \|v_h\|_2^2=2\int_0^h(1-s/h)^2\,ds=\frac{2h}{3}.
$$

Nếu tồn tại $f$ như trên thì $1\le\|f\|_2\sqrt{2h/3}$ với mọi $h$. Vế phải tiến về 0 khi $h$ giảm về 0, vô lý. Đây là lý do dấu bao hàm thứ hai dưới đây là nghiêm ngặt. Dấu thứ nhất cũng nghiêm ngặt vì $x$ có vết tại $\pi$ khác 0.

$$
H_0^1(I)\subsetneq L^2(I)\subsetneq H^{-1}(I).
$$

## 5. Cùng một hàm, vì sao chuẩn lại khác?

Chuẩn đối ngẫu đo giá trị lớn nhất theo nghĩa supremum mà phiếm hàm có thể đạt được khi ta giới hạn $\|v'\|_2\le1$.

$$
\|F\|_{H^{-1}}=\sup_{\|v'\|_2\le1}|F(v)|.
$$

![Sáu nửa sóng trên khoảng từ 0 đến pi](7.svg)

Với $f_n(x)=\sin(nx)$, tích phân từng phần và điều kiện biên của $v$ cho

$$
\left|\int_0^\pi \sin(nx)v(x)\,dx\right|
=\frac1n\left|\int_0^\pi\cos(nx)v'(x)\,dx\right|
\le\frac{\sqrt{\pi/2}}n\|v'\|_2.
$$

Chọn $v(x)=\sin(nx)/(n\sqrt{\pi/2})$ thì chuẩn của $v'$ bằng 1 và dấu bằng xảy ra. Vì thế

$$
\|f_n\|_2=\sqrt{\pi/2},\qquad
\|j(f_n)\|_{H^{-1}}=\frac{\sqrt{\pi/2}}{n}.
$$

![Tỉ số hai chuẩn tại các tần số nguyên từ một đến mười](8.svg)

Dãy này hội tụ mạnh về 0 trong $H^{-1}$ dù chuẩn $L^2$ giữ nguyên. Đây là một ví dụ minh họa. Để chứng minh tính compact của phép nhúng, ta phải xét mọi dãy bị chặn.

> **Lưu ý về ký hiệu.** Chữ $c$ trên mũi tên nhúng có thể chỉ tính compact tùy tài liệu. Trên khoảng này, cả hai phép nhúng đều liên tục và compact. Phép nhúng thứ nhất giữ nguyên hàm, còn phép nhúng thứ hai là $j$ vừa xây dựng.

## 6. Vì sao $H^{-1}$ xuất hiện khi giải phương trình nhiệt?

Xét $u_t-4u_{xx}=f$ với hai đầu giữ ở nhiệt độ 0. Tại một thời điểm mà $u\in V$, ta đã có $u_x\in L^2$. Vì vậy ta có thể định nghĩa

$$
\langle -u_{xx},v\rangle=\int_0^\pi u_xv'\,dx,\qquad
|\langle -u_{xx},v\rangle|\le\|u_x\|_2\|v'\|_2.
$$

Đây chính là phép kiểm tra ở mục 2. Ta đã biết $-u_{xx}\in H^{-1}$ ngay cả khi chưa biết $u_{xx}$ có thuộc $L^2$ hay không.

Nếu $f\in L^2(I)$ thì dạng yếu tại hầu hết thời điểm là

$$
\langle u_t,v\rangle+4\int_0^\pi u_xv'\,dx
=\int_0^\pi fv\,dx,\qquad v\in V.
$$

Trong phương pháp Faedo–Galerkin, ta lần lượt chọn $v$ là các hàm cơ sở của không gian xấp xỉ. Mỗi lần chọn là một lần biến đẳng thức giữa các phiếm hàm thành một phương trình vô hướng.

**Tự kiểm tra.** Nếu $u(x)=\min(x,\pi-x)$ thì $-u_{xx}$ là gì?

<details>
<summary>Xem lời giải</summary>

Đạo hàm bằng $1$ ở nửa trái và $-1$ ở nửa phải. Với $a=\pi/2$,

$$
\langle -u_{xx},v\rangle
=\int_0^a v'(x)\,dx-\int_a^\pi v'(x)\,dx=2v(a).
$$

Vậy $-u_{xx}=2\delta_a$. Điểm gãy ở giữa thanh nhiệt đưa ta trở lại đúng ví dụ ở mục 4.

</details>
