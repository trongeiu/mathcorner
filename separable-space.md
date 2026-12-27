# Không gian khả ly (Separable spaces)

## 1. Định nghĩa

Không gian định chuẩn $X$ gọi là khả ly nếu tồn tại tập con đếm được $D=\{d_1,d_2,\ldots\}$ sao cho $\overline D=X$. Tức là với mọi $x\in X$ và $\varepsilon>0$, tồn tại $d\in D$ sao cho $\|x-d\|<\varepsilon$.

![Tập trù mật](images/separable-density.svg)

## 2. Ví dụ trên trục số

$\mathbb Q$ đếm được và trù mật trong $\mathbb R$. Chẳng hạn, $\sqrt2$ được xấp xỉ bởi $1.4,1.41,1.414,\ldots$. Vì vậy $\mathbb R$ khả ly.

![Xấp xỉ căn hai](images/separable-rational.svg)

## 3. Không gian hàm

Trong $L^2(0,\pi)$, hệ $w_j(x)=\sqrt{2/\pi}\sin(jx)$ là hệ trực chuẩn đầy đủ. Tập các tổng hữu hạn $\sum_{j=1}^m q_j w_j$, với $q_j\in\mathbb Q$, là đếm được và trù mật (xét không gian thực). Tính đếm được theo tính chất hợp đếm được của các tập đếm được; tính trù mật theo tính đầy đủ của hệ và khả năng xấp xỉ hệ số thực bằng số hữu tỉ.

![Xấp xỉ Fourier](images/separable-fourier.svg)

## 4. Ví dụ không khả ly

Trong $L^\infty(0,1)$, đặt $f_a=\mathbf 1_{(0,a)}$ với $a\in(0,1)$. Nếu $a\ne b$ thì $\|f_a-f_b\|_\infty=1$. Các quả cầu mở bán kính $1/3$ quanh chúng đôi một rời nhau. Một tập trù mật phải gặp tất cả các quả cầu này, nên không thể đếm được.

![Hai hàm bậc thang](images/separable-infinity.svg)

## 5. Phân biệt các khái niệm

| Khái niệm | Ý nghĩa |
|---|---|
| Trù mật | Bao đóng của tập bằng toàn bộ không gian |
| Khả ly | Tồn tại tập trù mật đếm được |
| Đầy đủ | Mọi dãy Cauchy hội tụ trong không gian |

Ví dụ $\mathbb Q$ với khoảng cách thông thường khả ly nhưng không đầy đủ; $\mathbb R$ vừa khả ly vừa đầy đủ.

## 6. Banach–Alaoglu và Faedo–Galerkin

Định lý Banach–Alaoglu khẳng định quả cầu đơn vị đóng của $X^*$ compact theo tôpô yếu sao. Nếu $X$ khả ly, quả cầu này còn khả metric trong tôpô yếu sao, do đó mọi dãy bị chặn trong $X^*$ có dãy con hội tụ yếu sao.

Trong phương pháp Galerkin, nếu $\|u_m\|_{L^\infty(0,T;L^2(\Omega))}\le C$, ta có thể trích dãy con hội tụ yếu sao trong không gian này, sử dụng tiền đối ngẫu khả ly $L^1(0,T;L^2(\Omega))$. Với các không gian Hilbert như $L^2(0,T;H_0^1(\Omega))$, tính phản xạ cho phép trích dãy con hội tụ yếu.

![Quy trình Galerkin](images/separable-galerkin.svg)

Lưu ý: giới hạn chưa tự động là nghiệm PDE. Cần cho qua giới hạn trong phương trình xấp xỉ; với nguồn phi tuyến thường cần thêm hội tụ mạnh hoặc lập luận thích hợp.

## 7. Bài tập tự kiểm tra

1. Chứng minh $\mathbb Q^n$ trù mật trong $\mathbb R^n$.
2. Vì sao chỉ lấy các phần tử cơ sở $w_j$ không đủ để tạo tập trù mật trong $L^2$?
3. Chứng minh mọi không gian Hilbert có cơ sở trực chuẩn đếm được đều khả ly.

**Kết luận:** Khả ly nghĩa là có thể xấp xỉ mọi phần tử bằng một tập đếm được.
