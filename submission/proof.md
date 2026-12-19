# A phase correction in the weighted sphere inequality

**Partial result for Physics Commons PC-90234.** For arbitrary admissible controls on the whole plane,
$$
                         J\ge 28/5=5.60 .
$$
The requested width 0.10 remains open. This proof supplies a new lower endpoint only.

The starting points are Wang's [weighted sphere argument](https://github.com/wjw12/openrsi-two-velocities/blob/588ee36351723b673ebd3e79a7240f596aef75a7/lower/spherical.md) and Zhang and Cui's [separate weights for the two diagonal terms](https://github.com/DelicateNorman/pc-90234/blob/11b3b0e0d9ad7e2f7a86e78b911648967a54ae5f/submission/proof.md). The earlier lower endpoints were 4.59 and 4.76 respectively. The new step is (4) below. A phase change rotates the real and imaginary axes and would usually lose information about parity. We instead subtract two degree identities with the same latitude weight. This lets us use a phase derivative in a test that still distinguishes the two parities. The proof includes the analytic reductions since the finite check only verifies inequalities among numbers.

## 1. Variables and action

Let $c_{1,2}=(13\mp\sqrt{19})/30$ and $D_j=\partial_t+i c_j\partial_X$. As in [the problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/2384), $B$ is an orthonormal frame in the plane perpendicular to $(1,1,1)^t$ with $B^t\operatorname{diag}(0.7,0.4,0.2)B=\operatorname{diag}(c_1,c_2)$. For $P(d)=B^t\operatorname{diag}(d)B$, assume
$$
 (D_j W_j)_{j=1,2}=P(d_e)\Re W+iP(d_o)\Im W,
 \qquad 0\ne W\in L^4(\mathbb R^2;\mathbb C^2)
$$
distributionally, with real $L^2$ three-vectors $d_e,d_o$. All unmarked integrals are on the plane with measure $dt\,dX$. Write $p_{bj}=P(d_b)_{jj}$, $r_b=P(d_b)_{12}$, where $b=e,o$, and
$$
 h_j=(p_{ej}+p_{oj})/2,\qquad k_j=(p_{ej}-p_{oj})/2,
 \qquad Q=\int(r_e^2+r_o^2).
$$
The action whose infimum is $J$ equals
$$
 \mathcal A=\tfrac14\int(|d_e|^2+|d_o|^2)
 =\int (h^t M h+k^t M k)+\tfrac32 Q,\qquad
 M=\tfrac18\begin{pmatrix}9&-3\\-3&9\end{pmatrix}.                 \tag{1}
$$
Indeed for a real $z$ in the column plane one has $\sum z_i^4=|z|^4/2$, by squaring $\sum_{i<j}z_i z_j=-|z|^2/2$. Polarizing gives the Gram matrix of the entrywise column products $B_1^2,B_2^2,B_1B_2$. Its diagonal is $(1/2,1/2,1/6)$ and its only nonzero off-diagonal entries are $1/6$ in positions $12,21$. Invert that Gram matrix and sum over parities to get (1).

## 2. Two degree identities

Suppress the speed index, set $D_\pm=\partial_t\pm i c\partial_X$, $D=D_+$, and take a smooth nontrivial $L^4$ two-vector $w$ with $Dw$ compactly supported and $|Dw|\le C|w|$. Off the zeros put
$$
 S=|w|^2,\quad
 n=(x_s,y_s,z_s)=\frac{(2\Re(w_1\bar w_2),2\Im(w_1\bar w_2),|w_1|^2-|w_2|^2)}{S},
 \qquad R_\pm=-\frac{\det(w,D_\pm w)}{S},\qquad \alpha=\frac{2w_1 w_2}{S}.
$$
Use $\langle g\rangle$ for the mean on the round unit sphere. There is an integer $l\ge1$ such that, for every continuous real $g$,
$$
 \int g(n)(|R_+|^2-|R_-|^2)=4\pi c\,l\langle g\rangle.             \tag{2}
$$

Here are details of this form of the degree formula. Use $x=t,y=X/c$, $z=x+iy$ and $\eta=\Im(w^*dw)/S$. In the chart $\zeta=w_2/w_1$, $2d\eta=4\,d\Re\zeta\wedge d\Im\zeta/(1+|\zeta|^2)^2$, the pullback of sphere area with the chart orientation. Directly $(|R_+|^2-|R_-|^2)dx\wedge dy=-2d\eta$.

To justify the extension of $n$, locally write $Dw=G w$ with $G=(Dw)w^*/S$ taken zero at zeros. On a sufficiently small disk $E_0$, solve
$$
 U=I+(1/(2\pi z))*(\mathbf1_{E_0}G U)
$$
by contraction in the sup norm. Integrating the absolute kernel over a translated disk costs at most a constant times the radius, so $U$ is close to identity. It is continuous by local translation continuity of the kernel in $L^1$, and locally $W^{1,2}$ by the bounded Fourier multipliers for its derivatives. Thus $U^{-1}w$ is holomorphic in the disk by the weak product rule. Holomorphic uniqueness on overlapping disks rules out open zero sets. Zeros are isolated and locally $w=(z-p)^j V$ with positive integer $j$ and continuous locally $W^{1,2}$ vector $V$ nonzero at $p$. In the exterior $w$ is holomorphic and tends to zero by the mean value bound and $L^4$. Its expansion starts with $z^{-k}b$ for $b\ne0$ and $k\ge1$. Consequently there are finitely many zeros and $n$ extends continuously in $W^{1,2}$ over the compactified plane. The two squares in (2) are integrable, since the scalar factors cancel in their absolute values at finite zeros and the expansion gives $R_\pm=O(|z|^{-2})$ in magnitude at infinity.

At a zero the form $\eta$ is $j\,d\arg(z-p)$ plus a square-integrable remainder whose circle integral tends to zero along a sequence of radii by Cauchy–Schwarz and logarithmic divergence. At infinity the counterclockwise integral tends to $-2\pi k$. Stokes gives $l=k+\sum j$ in (2) for $g=1$. For smooth $g$ of mean zero its area form on the sphere is exact, hence integrates to zero after pullback. The extended map can be approximated uniformly and in $W^{1,2}$ by smoothing in charts and projecting back to the sphere, so the smooth-map statement passes to this pullback in $L^1$. Uniform approximation of continuous weights proves (2).

Now let $\chi$ be any smooth compactly supported real function and rotate $w$ to $(e^{-i\chi}w_1,e^{i\chi}w_2)$. The integer $l$ and $z_s$ do not change. The new determinants are $R_\pm-T_\pm$ with
$$
 T_\pm=i\alpha D_\pm\chi,\qquad |T_+|=|T_-|.
$$
Subtract the two versions of (2) with the **same** continuous weight $f(z_s)$. This gives
$$
 \int f(z_s)\Re(R_+\overline{T_+}-R_-\overline{T_-})=0 .          \tag{3}
$$
In particular for any continuous $g>0$ on the sphere the two squares in (2) can be replaced by the squares with $R_\pm$ shifted by $(f/g)T_\pm$. Dropping the subtracted square and using $l\ge1$ yields
$$
 4\pi c\langle g\rangle \le \int g(n)\left|R_+-\frac{f(z_s)}{g(n)}i\alpha D\chi\right|^2 .     \tag{4}
$$
The factor $f/g$ may depend on azimuth. Only $f$ needs to be invariant under the particular rotation.

## 3. A weighted inverse retaining both parities

Use real pairings throughout. For complex $H$ and real $K$ in $L^2$, put $Au=Hu+K\bar u$ and $R=(D-A)^{-1}:L^{4/3}\to L^4$. Let $\Lambda$ act on real and imaginary parts by nonnegative $L^2$ entries $e,o$ respectively. Write $N=\|\sqrt\Lambda R\sqrt\Lambda\|_{2\to2}$. For $m,n_0>0$ and $p\ge0$ take $f,g$ as above satisfying on the sphere
$$
 g\,[r+d(1-f/g)^2]\le1,\quad
 r=1-\tfrac12 y_s^2+m(1-z_s^2)+n_0 x_s^2,\qquad
 d=p(1-z_s^2).                                                     \tag{5}
$$
We claim
$$
 \left[4\pi c\langle g\rangle-
   \frac{\|H-iD\chi\|_2^2}{m}-
   \frac{\|D\chi\|_2^2}{p}-
   \frac{\|K\|_2^2}{n_0}\right]N^2
 \le \int(e^2+o^2).                                                \tag{6}
$$
When $p=0$ take $\chi=0$ and omit the corresponding quotient.

First assume smooth compact coefficients and existence of $R$. For $N>0$, take unit right and left singular vectors of the compact weighted operator, and apply $R\sqrt\Lambda$ to the right vector and $R^*\sqrt\Lambda$ to the left. The resulting $u,v\in L^4$ have $\sqrt\Lambda$ images equal to $N$ times the left and right vectors respectively. The real adjoint of $A$ is $v\mapsto\bar H v+K\bar v$ and $D^*=-D_-$. Testing against smooth compactly supported $\phi$ uses $R(D-A)\phi=\phi$, so $(D-A)^*R^*F=F$ distributionally with real duality. Hence
$$
 Du=Hu+K\bar u+\Lambda v/N,\qquad
 D\bar v=-H\bar v-Kv-\Lambda\bar u/N.
$$
These equations imply local smoothness by iterating the cutoff $L^2$ elliptic derivative estimate from the symbol of $D$. Apply (4) to $w=(u,\bar v)$. With $\gamma=(u^2+\bar v^2)/S$, one gets
$$
 R_+=H\alpha+Kx_s+\frac{(e+o)+(e-o)\gamma}{2N},
 \qquad |\gamma|^2=1-y_s^2,\qquad |\alpha|^2=1-z_s^2.
$$
The corrected $H$ contribution in (4) is
$\alpha[(H-iD\chi)+(1-f/g)iD\chi]$.
Cauchy–Schwarz on these two terms, the $K$ term and the separate $e,o$ terms bounds the squared modulus by
$$
 [r+d(1-f/g)^2]\left[
 \frac{|H-iD\chi|^2}{m}+\frac{|D\chi|^2}{p}+\frac{K^2}{n_0}+\frac{e^2+o^2}{N^2}\right].
$$
Indeed $(|1+\gamma|^2+|1-\gamma|^2)/4=1-y_s^2/2$. This proves (6), including the trivial case $N=0$.

### Analytic details for rough data

The free inverse $C_c$ is convolution by the rescaled Cauchy kernel $1/[2\pi c(t+iX/c)]$. It maps $L^{4/3}\to L^4$ by the [Hardy–Littlewood–Sobolev inequality, (1.1)](https://arxiv.org/pdf/1010.5821) with dimension two and exponent one. An entire free $L^4$ solution vanishes by holomorphicity. For smooth compact $H$ and $K=0$, scalar conjugation gives $R F=e^{C_c H}C_c(e^{-C_c H}F)$ since $C_c H$ is smooth and bounded.

For bounded compact coefficients, $C_c A$ on $L^4$ is compact. Removing distances below $\epsilon$ costs $O(\epsilon)$ by Young's inequality, and the output tail is uniformly $O(1/|z|)$ on the input unit ball because the sources have bounded $L^1$ norm. Smooth truncation in both variables leaves a compact operator. The same truncation proves compactness of $\sqrt\Lambda C_c\sqrt\Lambda$ on $L^2$. Then $R=C_c+C_c A R$ proves weighted compactness whenever the inverse exists.

For the smooth scalar case, use (6) with $p=0$ and $n_0=1$. Take $g=1/r$. Since $r\le 1+(m+1)(1-z_s^2)$, one has $m\langle g\rangle\to\infty$ by monotone convergence on that lower comparison. Given a bound on $\|H\|_2$, one fixed $m$ therefore gives $\|\sqrt q R\sqrt q\|_{2\to2}\le C\|q\|_2$ with $e=o=q$, extending to arbitrary $q\ge0$ in $L^2$ by continuity of the square root into $L^4$. For unit $F,G\in L^{4/3}$ take $q=|F|^{2/3}+|G|^{2/3}$. Each of $F/\sqrt q,G/\sqrt q$ has $L^2$ norm at most one (set $0/0=0$), so $|\langle G,RF\rangle|\le 2C$. This uniform bound and the resolvent identity give convergence in operator norm under smooth approximation of any scalar $H$ in $L^2$. The limit solves the equation. Uniqueness follows by applying each smooth inverse to $(H-H_{\rm smooth})u$ for a putative null solution $u$.

For general $A$, any null solution is also a scalar null solution with coefficient $H+K\bar u/u\in L^2$, taking the ratio zero at zeros. Compactness of $C_c A$ passes by approximation to $L^2$ coefficients, so Fredholm inversion gives $R=(I-C_c A)^{-1}C_c$. This construction is continuous in both coefficients. Approximating $H,K,e,o$ in $L^2$ with smooth compact data preserving nonnegative weights now proves (6). Only smooth $\chi$ is needed before taking limits.

## 4. Coupling the two tests

Use the same $\Lambda=\operatorname{diag}(|r_e|,|r_o|)$ on the real and imaginary parts for both speeds. For a real smooth compact $\psi$, pass to $e^{-\psi}W$ in the original equation. The two diagonal terms become
$$
 H_j=h_j-D_j\psi,\qquad K_j=k_j .
$$
The off-diagonal map remains $\sqrt\Lambda\,T\sqrt\Lambda$ for $T$ the two pointwise signs, a contraction. Applying the scalar inverses to the transformed equations bounds each $\|\sqrt\Lambda e^{-\psi}W_j\|_2$ by $N_j$ times the other. Both norms are positive. If either were zero, the opposite scalar equation would be homogeneous and then both fields would be zero. Thus $N_1N_2\ge1$.

Write $A_0=33/5$, $B_0=11/13$, $E_0=619/1000$. We now prescribe one limiting common $\psi$ and one limiting $\chi$ for the slow speed, leaving $\chi=0$ at the fast speed. The prescribed derivatives are in $L^2$ and are limits of derivatives of real smooth compact functions. The two $N_j$ therefore converge to finite positive limits by Section 3 and the product inequality. Call their limiting ratio $\rho=N_2/N_1$. Then
$$
 1/N_1^2\le\rho,\qquad 1/N_2^2\le1/\rho
$$
for those limits. No convergence of exponentials is required.

Let $u,v\ge0$ now denote **numerical weights** satisfying $u\rho+v/\rho\le3/2$, and let $s,t_0>0$ satisfy $\operatorname{diag}(s,t_0)\le M$ in quadratic form. In (6) use the following parameters, omitting a row if its weight is zero.

| speed | weight | $m$ | $n_0$ | $p$ |
|---|---|---|---|---|
| 1 | $u$ | $u/A_0$ | $u/s$ | $u/E_0-u/A_0$ |
| 2 | $v$ | $v/B_0$ | $v/t_0$ | $0$ |

Divide (6) by $N_j^2$, pass to the limit, multiply by the indicated weights and add. The costs of $k$ and $Q$ are bounded by their terms in (1). The remaining cost is at most
$$
 A_0\|H_1-iD_1\chi\|_2^2+
 \frac{A_0 E_0}{A_0-E_0}\|D_1\chi\|_2^2+
 B_0\|H_2\|_2^2 .                                                \tag{7}
$$
We will bound this by $\int h^t M h$. Consequently for any two allowed choices (5) the action satisfies
$$
 \mathcal A\ge 4\pi\left(u c_1\langle g_1\rangle+v c_2\langle g_2\rangle\right).    \tag{8}
$$

### A single frequency estimate for all weights

Use the unitary Fourier transform at $(\xi,\eta)$, treating complex functions as two real components before transforming. Put $\lambda_j=\xi^2+c_j^2\eta^2$, $x=\xi^2/\lambda_1$, $y=\lambda_2/\lambda_1$, and $a_j=\widehat h_j$. Off the origin take
$$
 \widehat\psi=-\frac{i\xi(A_0a_1+B_0a_2)}{A_0\lambda_1+B_0\lambda_2},
 \qquad
 \widehat\chi=(1-E_0/A_0)\frac{i c_1\eta a_1}{\lambda_1}.
$$
The gradients have bounded multiplier symbols acting on the $a_j$ and the prescriptions have real symmetry. Restrict to annuli exhausting nonzero frequencies and approximate each resulting real $H^1$ function there in physical space by smooth compact functions. This gives the asserted gradient limits.

Indeed $D_j\psi$ has symbol $i(\xi,c_j\eta)\widehat\psi$ and $iD_1\chi$ has symbol $i(-c_1\eta,\xi)\widehat\chi$. The latter removes a fraction $1-E_0/A_0$ of the perpendicular part of $(a_1,0)$, reducing its effective coefficient in (7) from $A_0$ to $E_0$. The $\psi$ prescription minimizes the weighted sum of parallel errors. Thus by expansion (7) is the integral of the quadratic form on $(a_1,a_2)$ with matrix
$$
 \operatorname{diag}(xA_0+(1-x)E_0,B_0)
 -\frac{x}{A_0+B_0 y}
 \begin{pmatrix}A_0^2&A_0B_0\\ A_0B_0&B_0^2\end{pmatrix}.
$$
Here $0\le x\le1$ and $y=x+(1-x)(c_2/c_1)^2\le Y=x+(1-x)4.035583$. Replacing $y$ by $Y$ increases the matrix in quadratic form. Subtract the enlarged matrix from $M$. Its lower right entry is positive since $B_0<9/8$. Its determinant times $A_0+B_0Y$ is a quadratic in $x$ with coefficients in the basis $(1-x)^2,2x(1-x),x^2$ equal to
$$
 \frac{6379379237}{1352000000000},\qquad
 \frac{21400929}{13520000000},\qquad 0.
$$
All are nonnegative, proving the required estimate. The function frequency() in the verifier repeats this calculation by interpolation.

## 5. Integrating the sphere weights from below

The degree identity (2) extends to bounded Borel weights since the two finite signed measures on the sphere agree on continuous functions. Equations (3)–(6) therefore apply to bounded Borel choices with $g$ bounded away from zero, as used here. In sphere averages $z=|z_s|$ is uniform on $[0,1]$, independent of a uniform angle $\theta$ for which $x_s^2=(1-z^2)\cos^2\theta$. Write $T=1-z^2$. In (5) this gives
$$
 r=a\cos^2\theta+b\sin^2\theta,\quad a=1+(m+n_0)T,\quad
 b=1+(m-1/2)T,\quad d=pT.
$$
On each of 4,096 equal $z$ intervals replace $a,b,d$ separately by upper bounds, denoted by the same letters below. They satisfy $a\ge b>0$. A solution of (5) with the upper bounds also works for the true coefficients, because $g>0$ and the correction involves a square.

For the latitude function $f$ take a nonnegative constant $h$ on this interval. If $d=0$, use $h=0$ and $g=1/r$. Otherwise choose
$$
 0\le h\le 0.99\,\frac{1+\sqrt{1+a/d}}{2a}.
$$
Set $S_0=1+2dh$ and $\Delta=1+4dh(1-hr)=S_0^2-4dh^2(r+d)>0$. Use the larger positive root solving (5) with equality for the enlarged values,
$$
 g=\frac{S_0+\sqrt{\Delta}}{2(r+d)}
   =\frac{S_0}{r+d}-\frac{2dh^2}{S_0+\sqrt{\Delta}}.               \tag{9}
$$
At sphere poles the azimuth can be chosen arbitrarily, say zero. There are finitely many latitude intervals and their formulas have positive bounded values. This is sufficient for the Borel version of (4).

The azimuthal mean of the first term on the right in (9) equals $S_0/\sqrt{(a+d)(b+d)}$, by tangent substitution. For the **subtracted** term an upper bound is its average at the 32 points $\theta_j=\pi j/32$, $0\le j<32$. To see this, take $q=4dh^2(r+d)/S_0^2\in[0,1)$. The correction equals
$$
 \frac{2dh^2}{S_0}\frac{1-\sqrt{1-q}}{q}
$$
with continuous value at zero. Its power series in $q$ has nonnegative coefficients by the binomial formula. Also $q=q_0+q_1\cos(2\theta)$ with $q_0,q_1\ge0$. Each power has nonnegative Fourier coefficients, so its discrete average includes the constant coefficient and only nonnegative additional multiples of the grid frequency. The full series converges uniformly on this interval's circle. This proves the one-sided quadrature rule without a truncation assumption.

### Exact arithmetic in the verifier

Run from the materials root with a standard Python 3 interpreter and assertions enabled.

~~~sh
python3 -IBS submission/verify.py
~~~

The script uses rational arithmetic and integer square roots. The bound $\pi>3.1415926535$ is checked by the alternating arctangent series in Machin's formula, and the bounds for $\sqrt{19}$ by squaring. Details of the integration in sphere() and angular() follow.

* The unit for stored integers is $1/U$ with $U=10^{12}$. Round $m+n_0,m-1/2,p$ upward, then multiply by the larger endpoint of $T$ for nonnegative rounded coefficients or the smaller endpoint for negative ones, rounding upward again.
* For $d>0$, take $h$ as the minimum of $1.31/a$, $2/(a+b)$ and the cap above, rounding each down and also rounding down the cap's square root. Once chosen, this $h$ is exact. The positive mean in (9) uses $S_0$ rounded down and the denominator square root rounded up, then rounds the quotient down.
* By symmetry only $0\le j\le16$ are needed, counting the interior nodes twice. Bound $\cos^2\theta_j$ above by $(1+\cos(2\theta_j))/2$ evaluated with the lower $\pi$ and cosine's Taylor polynomial through degree 24, rounded up and capped at 1. This uses monotonicity on $[0,\pi]$ and an alternating tail with decreasing terms. Round $r$ up. This lowers $\Delta$ since $h\ge0$. In integer units the exact numerator for this lowered discriminant over $U^4$ is $U^4+4d_I h_I(U^2-h_I r_I)$ where subscripts mark stored integers. The code checks nonnegativity, rounds its square root down, adds the downward $S_0$ and rounds the quotient for the correction up. Its grid average is rounded up too. Thus every reported sphere integral is a lower bound.

## 6. Cover and result

The array P contains consecutive interval endpoints for $\rho$ in thousandths, with None standing for infinity. On a finite interval $[L,R]$ set
$$
 u=\frac{3}{2(L+R)},\qquad v=LRu.
$$
The function $u\rho+v/\rho$ is convex on positive ratios and equals $3/2$ at both positive endpoints. When $L=0$ it is linear with zero limit at zero. On $[L,\infty)$ set $u=0,v=3L/2$. These choices always meet the coupling constraint. Use the corresponding entry of G divided by 10,000 for $s$ and set
$$
 t_0=9/8-\frac{9/64}{9/8-s}.
$$
The check $0<s<1$ ensures $t_0>0$ and the determinant of $M-\operatorname{diag}(s,t_0)$ is zero with positive diagonal. Hence the table of Section 4 applies. All the choices in (7) are common across these intervals.

The [recorded run](../check_output.txt) passes all 19 intervals. The smallest certified right side of (8) rounded down to six decimals is 5.602447, for $0.805\le\rho\le0.835$. In particular $\mathcal A\ge28/5$ for all admissible pairs, proving the result. The subdivision concerns scalar proof parameters only. Neither the solution nor the controls undergo a grid restriction.
