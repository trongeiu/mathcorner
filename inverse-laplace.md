# Biến đổi Laplace ngược có nhất thiết phải tra bảng?

Khi đọc phần biến đổi Laplace trong *Elementary Differential Equations and Boundary Value Problems* của Boyce, DiPrima và Meade, mình có một thắc mắc. Chiều thuận có hẳn một tích phân để tính. Đến chiều ngược, ta thường phân tích phân thức rồi tra bảng. Nếu quên bảng thì làm thế nào?

**Có thể tính trực tiếp bằng tích phân Bromwich.** Để hiểu vì sao tích phân này lại đi dọc một đường thẳng trong mặt phẳng phức, ta sẽ quay về một công cụ quen thuộc hơn là biến đổi Fourier.

## 1. Một bài toán, hai cách tìm nghiệm

Xét bài toán giá trị đầu

$$
y''+3y'+2y=0,\qquad y(0)=0,\quad y'(0)=1.
$$

Đặt $Y(s)=\mathcal L\{y\}(s)$. Với $\operatorname{Re}s$ đủ lớn, tích phân từng phần cho

$$
\mathcal L\{y'\}=sY(s),\qquad
\mathcal L\{y''\}=s^2Y(s)-1.
$$

Số $-1$ đến từ điều kiện vận tốc ban đầu. Thay vào phương trình, ta được

$$
(s^2+3s+2)Y(s)=1,\qquad
Y(s)=\frac{1}{(s+1)(s+2)}.
$$

Đến đây, ta đã tìm được $Y(s)$. Làm thế nào để trở về $y(t)$?

## 2. Tự lập một dòng trong bảng

Với $a$ thực và $\operatorname{Re}s>-a$, ta có

$$
\mathcal L\{e^{-at}\}(s)
=\int_0^\infty e^{-(s+a)t}\,dt
=\left[-\frac{e^{-(s+a)t}}{s+a}\right]_0^\infty
=\frac{1}{s+a}.
$$

Chỉ cần dòng này, vì

$$
Y(s)=\frac{1}{s+1}-\frac{1}{s+2}.
$$

Theo tính tuyến tính và định lý duy nhất của biến đổi Laplace đối với các hàm liên tục có cấp tăng mũ, ta thu được

$$
\boxed{y(t)=e^{-t}-e^{-2t}}.
$$

![Hai hàm mũ giảm với tốc độ khác nhau](images/laplace-modes.svg)

*Hình 1. Tại mỗi thời điểm, lấy độ cao của đường xanh trừ độ cao của đường đỏ.*

Cả hai hàm đều giảm. Vậy vì sao nghiệm lại tăng lúc đầu? Tại $t=0$, đường đỏ giảm với tốc độ gấp đôi đường xanh. Khoảng cách giữa hai đường vì thế tăng lên.

![Đồ thị hiệu hai hàm mũ](images/laplace-peak.svg)

*Hình 2. Từ $y'(t)=e^{-2t}(2-e^t)$, ta thấy đạo hàm đổi dấu từ dương sang âm tại $t=\ln 2$. Khi đó $y(t)=1/2-1/4=1/4$.*

## 3. Vì sao chiều ngược liên quan đến Fourier?

Viết $s=\gamma+i\omega$. Ta giữ cố định phần thực $\gamma$ và cho $\omega$ chạy trên trục số thực. Khi ấy

$$
Y(\gamma+i\omega)
=\int_0^\infty \underbrace{e^{-\gamma t}y(t)}_{\text{hàm đã nhân trọng số}}
e^{-i\omega t}\,dt.
$$

Để đưa cận dưới về $-\infty$, ta đặt

$$
h(t)=
\begin{cases}
e^{-\gamma t}y(t),&t\ge 0,\\
0,&t<0.
\end{cases}
$$

![Ảnh hưởng của trọng số mũ khi gamma bằng một](images/laplace-weight.svg)

*Hình 3. Với $\gamma=1$, đường xanh dương là hàm $h$ trên nửa trục dương. Trọng số làm phần đuôi giảm nhanh hơn.*

Theo quy ước Fourier dùng tần số góc,

$$
\widehat h(\omega)=\int_{\mathbb R}h(t)e^{-i\omega t}\,dt
=Y(\gamma+i\omega).
$$

Đây là điểm mấu chốt. **Các giá trị của $Y$ trên một đường thẳng đứng chính là biến đổi Fourier của $h$.**

Trong ví dụ này, chọn $\gamma=1$. Ta có $h$ liên tục, khả tích và

$$
|\widehat h(\omega)|
=\frac{1}{\sqrt{4+\omega^2}\sqrt{9+\omega^2}}
\le \frac{1}{4+\omega^2}.
$$

Vì vậy $\widehat h$ cũng khả tích. Áp dụng công thức Fourier ngược rồi nhân lại với $e^{\gamma t}$, ta được, với $t>0$,

$$
y(t)=\frac{1}{2\pi}\int_{-\infty}^\infty
e^{(\gamma+i\omega)t}Y(\gamma+i\omega)\,d\omega.
$$

Đổi biến $s=\gamma+i\omega$ thì $ds=i\,d\omega$. Đây chính là nguồn gốc của chữ $i$ ở mẫu trong **công thức Bromwich**.

$$
\boxed{
y(t)=\frac{1}{2\pi i}\lim_{R\to\infty}
\int_{\gamma-iR}^{\gamma+iR}e^{st}Y(s)\,ds
}
$$

Các điều kiện khả tích ở trên là một bộ điều kiện đủ thuận tiện. Với hàm có bước nhảy, cần xét điều kiện hội tụ của công thức đảo. Theo các giả thiết Dirichlet thông thường, tại điểm nhảy công thức đảo đối xứng trả về trung bình hai giới hạn một bên.

## 4. Đọc đường tích phân trên mặt phẳng phức

![Hai cực và đường thẳng phần thực bằng một](images/laplace-plane.svg)

*Hình 4. Đường xanh dương hướng từ dưới lên. Hai điểm đỏ là các cực của phân thức hữu tỉ.*

Trong ví dụ này, $e^{-t}$ giảm chậm hơn $e^{-2t}$ nên miền hội tụ tuyệt đối là $\operatorname{Re}s>-1$. Ta có thể chọn $\gamma=1$, $\gamma=0$ hoặc thậm chí $\gamma=-1/2$.

Một chi tiết dễ bỏ qua là tại $s=-3$, phân thức vẫn cho giá trị $1/2$, nhưng tích phân Laplace ban đầu trở thành

$$
\int_0^\infty(e^{2t}-e^t)\,dt,
$$

và phân kỳ. Để tính thặng dư ở bên trái miền hội tụ, ta dùng phần mở rộng phân hình của $Y$ do chính phân thức cung cấp.

## 5. Tính trực tiếp mà không phân tích phân thức

Đặt

$$
G(s)=\frac{e^{st}}{(s+1)(s+2)}.
$$

Đi từ $1-iR$ lên $1+iR$, sau đó trở về điểm xuất phát theo nửa đường tròn bên trái tâm $1$, bán kính $R>3$. Đường cong kín được đi theo chiều ngược kim đồng hồ.

![Đường kín bao quanh hai cực](images/laplace-contour.svg)

*Hình 5. Cung xanh lá là nửa đường tròn được vẽ với hai trục khác tỉ lệ. Cả hai cực đều nằm bên trong.*

**Vì sao có thể bỏ tích phân trên cung khi lấy giới hạn?** Trên cung $C_R$, ta có $\operatorname{Re}s\le 1$. Với $t>0$ cố định,

$$
|e^{st}|\le e^t,\qquad
|s+1|\ge R-2,\qquad |s+2|\ge R-3.
$$

Hai đánh giá sau đến từ bất đẳng thức tam giác ngược, chẳng hạn $|s+1|=|(s-1)+2|\ge R-2$. Vì độ dài cung bằng $\pi R$,

$$
\left|\int_{C_R}G(s)\,ds\right|
\le\frac{\pi R e^t}{(R-2)(R-3)}
\longrightarrow 0.
$$

Theo định lý thặng dư, tích phân trên đường kín bằng $2\pi i$ nhân với tổng các thặng dư bên trong. Hệ số $1/(2\pi i)$ trong công thức Bromwich triệt tiêu đúng thừa số này.

Tại cực đơn $s=-1$, ta có

$$
\operatorname{Res}_{s=-1}G
=\lim_{s\to-1}(s+1)G(s)
=\left.\frac{e^{st}}{s+2}\right|_{s=-1}=e^{-t}.
$$

Tương tự, tại $s=-2$,

$$
\operatorname{Res}_{s=-2}G
=\left.\frac{e^{st}}{s+1}\right|_{s=-2}=-e^{-2t}.
$$

![Hai thặng dư và tổng của chúng](images/laplace-residues.svg)

*Hình 6. Dấu trừ xuất hiện khi thay $s=-2$ vào thừa số còn lại ở mẫu.*

Cộng hai kết quả, ta lại được $y(t)=e^{-t}-e^{-2t}$. Nghiệm này thỏa $y(0)=0$ và $y'(0)=-1+2=1$. Hai số $-1,-2$ cũng chính là nghiệm của phương trình đặc trưng, nên mỗi hàm mũ đều thỏa phương trình vi phân đã cho.

## 6. Vì sao tra bảng lại nhanh đến vậy?

Giả sử $Y(s)=P(s)/Q(s)$ là phân thức tối giản với $\deg P<\deg Q$ và các nghiệm của $Q$ đều đơn. Hệ số của $1/(s-a)$ trong khai triển phân thức là

$$
A=\lim_{s\to a}(s-a)Y(s)=\frac{P(a)}{Q'(a)}.
$$

Khi tính tích phân Bromwich, chính cực đó cho

$$
\operatorname{Res}_{s=a}\big(e^{st}Y(s)\big)=Ae^{at}.
$$

Vậy trong trường hợp này, **phép phân tích phân thức đã tính sẵn các hệ số mà phương pháp thặng dư cần tìm**. Đó là lý do chỉ một dòng trong bảng cũng đủ để giải cả bài toán.

### Tự thử với một cực kép

Nếu $Y(s)=1/(s+1)^2$, vì sao nghiệm lại có thêm thừa số $t$?

<details>
<summary>Xem lời giải bằng hai cách</summary>

Tại cực kép, công thức thặng dư yêu cầu lấy một đạo hàm sau khi khử mẫu.

$$
\operatorname{Res}_{s=-1}\frac{e^{st}}{(s+1)^2}
=\left.\frac{d}{ds}e^{st}\right|_{s=-1}=te^{-t}.
$$

Có thể kiểm tra bằng chiều thuận. Với $\operatorname{Re}s>-1$, tích phân từng phần cho

$$
\int_0^\infty t e^{-(s+1)t}\,dt
=\frac{1}{s+1}\int_0^\infty e^{-(s+1)t}\,dt
=\frac{1}{(s+1)^2}.
$$

</details>

### Đọc thêm

- Boyce, DiPrima và Meade, *Elementary Differential Equations and Boundary Value Problems*, chương về biến đổi Laplace.
- [Laplace transform – Inverse Laplace transform](https://en.wikipedia.org/wiki/Laplace_transform#Inverse_Laplace_transform)
- [Inverse Laplace transform – Công thức Bromwich và các công thức đảo khác](https://en.wikipedia.org/wiki/Inverse_Laplace_transform)
