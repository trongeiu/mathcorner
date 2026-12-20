# A proof of the Gaussian integral

We will prove that

$$
\int_{-\infty}^{\infty} e^{-x^2}\,dx = \sqrt{\pi}.
$$

## Why square the integral?

Squaring gives us two copies of the same integral. If we use $x$ for the first copy and $y$ for the second, their integrands multiply to give $e^{-(x^2+y^2)}$. The quantity $x^2+y^2$ is the square of the distance from the origin. So the new function is constant on each circle centered at the origin. This is why polar coordinates help.

## Proof

Let

$$
I = \int_{-\infty}^{\infty} e^{-x^2}\,dx.
$$

First, $I$ is positive and finite. Indeed, the integrand is continuous on $[-1,1]$. For $|x|\ge 1$, we have $x^2\ge |x|$, so $e^{-x^2}\le e^{-|x|}$, and the latter function is integrable on the real line.

Since the integrand is nonnegative, Tonelli's theorem gives

$$
\begin{aligned}
I^2
&= \left(\int_{-\infty}^{\infty} e^{-x^2}\,dx\right)
   \left(\int_{-\infty}^{\infty} e^{-y^2}\,dy\right)\\
&= \iint_{\mathbb{R}^2} e^{-(x^2+y^2)}\,dx\,dy.
\end{aligned}
$$

Now set $x=r\cos\theta$ and $y=r\sin\theta$. Then $x^2+y^2=r^2$, and the area element becomes $r\,dr\,d\theta$. To cover the whole plane, we let $r$ run from zero to infinity and $\theta$ make one full turn.

$$
\begin{aligned}
I^2
&= \int_0^{2\pi}\int_0^\infty e^{-r^2}r\,dr\,d\theta\\
&= 2\pi\int_0^\infty r e^{-r^2}\,dr.
\end{aligned}
$$

The factor $r$ from the area element is exactly what we need for the substitution $u=r^2$. Since $du=2r\,dr$, we obtain

$$
I^2 = \pi\int_0^\infty e^{-u}\,du
= \pi\left[-e^{-u}\right]_0^\infty
= \pi.
$$

Since $I>0$, we take the positive square root. Therefore,

$$
\boxed{\displaystyle\int_{-\infty}^{\infty} e^{-x^2}\,dx=\sqrt{\pi}}.
$$
