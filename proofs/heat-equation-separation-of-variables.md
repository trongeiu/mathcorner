# Solving the One-Dimensional Heat Equation by Separation of Variables

A thin rod of length $\pi$ has initial temperature $u_0(x)=x$. For $t>0$, both ends are held at zero temperature. How does the temperature inside the rod change over time?

We want to solve the heat equation with homogeneous Dirichlet boundary conditions

```math
\begin{cases}
u_t=4u_{xx}, & 0 \lt x \lt \pi,\quad t \gt 0,\\
u(0,t)=u(\pi,t)=0, & t \gt 0,\\
u(x,0)=x, & 0 \lt x \lt \pi.
\end{cases}
```

There is a small puzzle at the right end. Every sine function we use will vanish at $x=\pi$, yet the initial temperature approaches $\pi$ there. We will return to this point after finding the solution.

## 1. Separate the variables

We first look for a nonzero solution of the form $u(x,t)=X(x)T(t)$ that satisfies the equation and the boundary conditions. We will use the initial condition later to combine these solutions.

Substituting $u_t=XT'$ and $u_{xx}=X''T$ into the equation gives

```math
X(x)T'(t)=4X''(x)T(t).
```

Where $X(x)T(t)\ne 0$, we can divide by $4X(x)T(t)$ to obtain

```math
\frac{X''(x)}{X(x)}=\frac{T'(t)}{4T(t)}.
```

The left side depends only on $x$, and the right side depends only on $t$. Since we can vary $x$ and $t$ independently, both sides must equal a constant. We call it $-\lambda$. This gives

```math
X''+\lambda X=0,\qquad T'+4\lambda T=0.
```

Since $T$ is not identically zero, the boundary conditions give $X(0)=X(\pi)=0$. We solve for $X$ first because these two conditions determine which values of $\lambda$ are possible.

## 2. Find the eigenvalues and eigenfunctions

We seek nonzero solutions of

```math
\begin{cases}
X''+\lambda X=0,\\
X(0)=X(\pi)=0.
\end{cases}
```

**Case 1.** If $\lambda=0$, then $X(x)=A+Bx$. The conditions $A=0$ and $A+B\pi=0$ give $A=B=0$.

**Case 2.** If $\lambda<0$, write $\lambda=-\mu^2$ with $\mu>0$. Then

```math
X(x)=Ae^{\mu x}+Be^{-\mu x}.
```

The first boundary condition gives $B=-A$. The second gives

```math
A\left(e^{\mu\pi}-e^{-\mu\pi}\right)=0.
```

The expression in parentheses is positive, so again $A=B=0$.

**Case 3.** If $\lambda>0$, then

```math
X(x)=A\cos(\sqrt{\lambda}\,x)+B\sin(\sqrt{\lambda}\,x).
```

The first boundary condition gives $A=0$. The second gives $B\sin(\sqrt{\lambda} \pi)=0$. For a nonzero solution, we need $B\ne 0$, so $\sqrt{\lambda} \pi=n\pi$ for some positive integer $n$.

Thus the eigenvalues and a corresponding choice of eigenfunctions are

```math
\boxed{\lambda_n=n^2,\qquad X_n(x)=\sin(nx),\qquad n=1,2,\ldots}
```

## 3. Solve the time equation

For each $n$, the time equation becomes

```math
T_n'+4n^2T_n=0.
```

Its general solution is $T_n(t)=b_ne^{-4n^2t}$. Each product $b_ne^{-4n^2t}\sin(nx)$ satisfies the heat equation and both boundary conditions.

By linearity, any finite sum of these products also works. To represent the initial temperature, we look for an infinite series

```math
u(x,t)=\sum_{n=1}^{\infty}b_ne^{-4n^2t}\sin(nx).
```

We will check convergence in Section 5.

## 4. Calculate the Fourier coefficients

At $t=0$, we need the Fourier sine series of $f(x)=x$ on $(0,\pi)$. The sine functions form a complete orthogonal system in $L^2(0,\pi)$, and

```math
\int_0^\pi \sin(nx)\sin(mx)\,dx
=\begin{cases}
0,& n\ne m,\\
\pi/2,& n=m.
\end{cases}
```

Taking the inner product with $\sin(mx)$ removes every term except the one with $n=m$. We obtain

```math
\int_0^\pi x\sin(mx)\,dx=\frac{\pi}{2}b_m.
```

Using integration by parts, we find

```math
\begin{aligned}
b_n
&=\frac{2}{\pi}\int_0^\pi x\sin(nx)\,dx\\
&=\frac{2}{\pi}\left(\left[-\frac{x\cos(nx)}{n}\right]_0^\pi
+\frac{1}{n}\int_0^\pi\cos(nx)\,dx\right)\\
&=\frac{2}{\pi}\left[-\frac{x\cos(nx)}{n}+\frac{\sin(nx)}{n^2}\right]_0^\pi\\
&=-\frac{2\cos(n\pi)}{n}
=\frac{2(-1)^{n+1}}{n}.
\end{aligned}
```

Substituting these coefficients into the series gives the solution

```math
\boxed{u(x,t)=2\sum_{n=1}^{\infty}\frac{(-1)^{n+1}}{n}e^{-4n^2t}\sin(nx).}
```

The first few terms are

```math
u(x,t)=2e^{-4t}\sin x-e^{-16t}\sin(2x)
+\frac{2}{3}e^{-36t}\sin(3x)-\frac{1}{2}e^{-64t}\sin(4x)+\cdots.
```

Higher frequencies decay faster. After a long time, the first term gives a good approximation to the temperature.

## 5. Check the solution and the initial condition

**For positive time.** Fix any $\tau>0$. For $t\ge\tau$, the absolute values of the terms in the series for $u_t$ and $u_{xx}$ are bounded by $8ne^{-4n^2\tau}$ and $2ne^{-4n^2\tau}$, respectively. Both bounds are summable. The series for $u$ and $u_x$ also converge uniformly in this region. We can therefore differentiate term by term and verify $u_t=4u_{xx}$. Each sine term vanishes at both ends, so both boundary conditions hold.

**At interior points.** The odd periodic extension of $f(x)=x$ is continuous at every $x$ in $(0,\pi)$. By the Fourier convergence theorem,

```math
2\sum_{n=1}^{\infty}\frac{(-1)^{n+1}}{n}\sin(nx)=x,
\qquad 0 \lt x \lt \pi.
```

For each fixed interior point, the partial sums of $(-1)^{n+1}\sin(nx)$ are bounded by the geometric sum formula. Since $e^{-4n^2t}/n$ decreases in $n$ and is at most $1/n$, Dirichlet's test gives convergence uniform in $t\ge 0$ at that point. Hence $u(x,t)\to x$ as $t\to 0^+$.

**At the right end.** The initial profile approaches $\pi$ as $x\to\pi^-$, while $u(\pi,t)=0$ for every $t>0$. No choice of $u(\pi,0)$ can make the solution continuous at this corner. This is why the problem states the initial condition only for $0<x<\pi$.

**In the mean-square sense.** Parseval's identity gives

```math
\left\|u(\cdot,t)-u_0\right\|_{L^2(0,\pi)}^2
=2\pi\sum_{n=1}^{\infty}\frac{(1-e^{-4n^2t})^2}{n^2}.
```

For each fixed $n$, the fraction tends to zero as $t\to 0^+$ and is bounded by $1/n^2$. Since the series of these bounds converges, the dominated convergence theorem gives

```math
\boxed{\lim_{t\to 0^+}\left\|u(\cdot,t)-u_0\right\|_{L^2(0,\pi)}=0.}
```

Thus the solution recovers the initial temperature at every interior point and in $L^2(0,\pi)$, even though convergence is not uniform over the whole interval.

## 6. Comparison with the Faedo–Galerkin method

The same problem can be solved using the orthonormal eigenfunctions $w_j(x)=\sqrt{2/\pi}\sin(jx)$. Let $V_m=\operatorname{span}\{w_1,\ldots,w_m\}$ and seek

```math
u_m(x,t)=\sum_{j=1}^m c_{mj}(t)w_j(x).
```

The Galerkin equations and projected initial condition are

```math
(u_{mt},w_k)+4(u_{mx},w_k')=0,\qquad
c_{mk}(0)=(u_0,w_k),\qquad 1\le k\le m.
```

Since $(w_j,w_k)=\delta_{jk}$ and $(w_j',w_k')=j^2\delta_{jk}$, we obtain

```math
c_{mk}'+4k^2c_{mk}=0,\qquad
c_{mk}(t)=\sqrt{2\pi}\frac{(-1)^{k+1}}{k}e^{-4k^2t}.
```

Hence

```math
u_m(x,t)=2\sum_{j=1}^m\frac{(-1)^{j+1}}{j}e^{-4j^2t}\sin(jx).
```

Testing the Galerkin system with $u_m$ yields the uniform energy estimate

```math
\|u_m(t)\|_{L^2}^2+8\int_0^t\|u_{mx}(s)\|_{L^2}^2\,ds
=\|P_m u_0\|_{L^2}^2
\le \frac{\pi^3}{3}.
```

Using the stability of the spectral projection $P_m$ in $H_0^1$, the weak equation also gives $\|u_{mt}\|_{H^{-1}}\le 4\|u_{mx}\|_{L^2}$, where the dual norm uses the gradient norm on $H_0^1$. These bounds allow a subsequence to converge weakly (or weak-star as appropriate) and, by Aubin–Lions, strongly in $L^2(0,T;L^2)$. Passing to the limit in the weak formulation gives a weak solution. Its initial value follows by integrating the Galerkin identity against a time test function vanishing at $T$ and passing to the limit, using $P_m u_0\to u_0$ in $L^2$ and the continuous $L^2$ representative supplied by the Lions–Magenes theorem.

For this linear example, the explicit series even gives convergence of the entire sequence:

```math
\sup_{0\le t\le T}\|u(t)-u_m(t)\|_{L^2}^2
\le 2\pi\sum_{j=m+1}^\infty\frac1{j^2}\longrightarrow 0.
```

Thus both methods produce the same solution. Uniqueness follows by applying the energy identity to the difference of two weak solutions with zero initial data.

The distinction is important: separation of variables constructs the infinite series from separated modes, whereas Faedo–Galerkin first solves a finite-dimensional system and then uses uniform estimates to justify convergence. The latter strategy remains useful even when the finite-dimensional system cannot be solved explicitly.

Here $u_0(x)=x$ belongs to $H^1(0,\pi)$ but not $H_0^1(0,\pi)$ because its right endpoint trace is nonzero. Indeed,

```math
\|(P_m u_0)'\|_{L^2}^2=2\pi m.
```

Consequently, the stronger initial gradient estimate is not uniform in $m$, even though the basic energy estimate remains valid. This illustrates why the regularity and boundary compatibility of the initial data matter in the Galerkin method.

## Discussion

[Join the discussion and leave a comment on GitHub](https://github.com/trongeiu/mathcorner/issues/2). Questions, corrections, and alternative proofs are welcome.
