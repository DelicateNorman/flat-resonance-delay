# Flat group delay with a finite resonance train

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

**Partial result for Physics Commons PC-12845.** We determine the sharp logarithmic loss from the total phase budget in the ideal rational model of [1]. At ten percent ripple a reciprocal lossless two-port attains the bound to within a bounded additive error while transmitting at least 80 percent of the incident power throughout the band. At one common product within that error, every centre phase is attainable.

There is an important physical limitation. No count of poles in terms of thickness and refractive index is supplied here. We have neither a dielectric realization nor a new material bound. The open problem about thin dielectric layers remains open.

## 1. Models and results

Use the time convention $e^{-i\omega t}$, an interval $I$ of angular frequencies of length $W$ centred at $\omega_0>W/2$, and vacuum delay $h/c$. Define
$$
 H=Wh/c,\qquad P=W(\tau_{\rm av}-h/c),\qquad
 \tau_{\rm av}=W^{-1}\int_I \tau(\omega)\,d\omega.
$$
Here $\tau$ is the derivative of a continuous phase of the transmission $t$. Require throughout the closed interval
$$
 |\tau-\tau_{\rm av}|\le\rho\,\tau_{\rm av},\qquad
 |t|^2\ge T .
$$
We fix $W,\omega_0$, hence $\kappa=\omega_0/W$, and fix $H$ and the tolerances. We take $0<\rho<1$ and $0\le H\le H_0$. Only the rational response varies in the supremum $P_n$ below. Error bounds are uniform in this range of $H$.
In particular $h<2\pi c/\omega_0$ implies $H<4\pi$.
Removing $e^{i\omega h/c}$ leaves the following rational responses.

**Scalar transmission.** In the ideal matched case the residual transmission is a finite Blaschke product on the upper half-plane,
$$
 B(z)=\prod_{j=1}^n b_{w_j}(z),\qquad
 b_w(z)=\frac{z-w}{z-\bar w},\qquad \Im w>0 .
 \tag{1}
$$
This model transmits unit power. One factor corresponds to one degenerate Huygens pair in [1]. It uses two determinant poles as a matched two-port.

**General reciprocal two-port.** The residual matrix $S$ is rational, analytic and contractive in the upper half-plane, symmetric, unitary on the real line, and its determinant has degree $n$ after cancellation. Here $0<T\le(1-\rho)/(1+\rho)$. For $\rho=0.10$ the range extends to $T=9/11$, covering the requested $0.80$. The two-port is allowed a constant reflection background, as in [1, Section 2.2]. We also give a variant with a transmission background.

Define $q=1$ for the matched scalar count and $q=2$ for the general determinant count. Write
$$
 b=\operatorname{arcosh}(1/\rho).
$$

**Theorem.** In either model, as $n\to\infty$, the supremum over the specified responses is
$$
 \boxed{\displaystyle
 P_n=\frac1q\left(2\pi n-\frac{2b}{\pi}\log n\right)+O(1).}
 \tag{2}
$$
The logarithm is natural. The same estimate holds with an arbitrary prescribed centre transmission phase, uniformly in the phase. More precisely, for every sufficiently large $n$ there is a single value $P_n^*$ with the expansion (2) at which **every** phase modulo $2\pi$ occurs for some feasible response on the given physical band.

The basic formulation counts all poles in (1) or the residual determinant and permits complex envelopes as in [1, Section 2.1]. Formula (2) and the common-product assertion also hold when a reality condition $S(-\omega)=\overline{S(\omega)}$ (or its scalar analogue) is imposed and the degree is **$2n$ including mirrors**, provided $\omega_0/W>1/2$ is fixed. Constants may depend on this ratio in the latter version. No uniform estimate as the two bands meet at zero is asserted.

## Interpretation

At ten percent ripple the log coefficients in radians are approximately $1.90554485$ in the scalar model and $0.95277242$ in the determinant model. For $N$ matched pairs the first count is $n=N$. For a freely staggered two-port with the same determinant budget the second count is $n=2N$. Both leading budgets are $2\pi N$.

Section 2.3 of [1] fits a scalar log slope near $2.074$ over a small range of orders and estimates $2\log(21)/\pi\approx1.9382$ from a uniform infinite train. Our result concerns the asymptotically optimum coefficient. The improvement over the uniform train comes from lowering the local mean at the ends to the geometric mean of the two ripple limits. We make no claim about exact finite-order optima or their monotonicity.

# 2. Reduction to a phase-density problem

For the two-port write $s=S_{12}=S_{21}$. Unitarity and the inverse formula give $\bar s=-s/\det S$ on the real line. On the band $s\ne0$, whence the excess phase derivative is half the phase derivative of $\det S$. A rational scalar inner function is a constant of modulus one times (1), by reflecting its zeros to its poles using the real-axis modulus. Thus for both counts
$$
 q(\tau-h/c)=D(\omega),\qquad
 D(u)=\frac{d}{du}\arg B(u)
     =\sum_{j}\frac{2\Im w_j}{(u-\Re w_j)^2+(\Im w_j)^2}.
 \tag{3}
$$
In this formula $B$ denotes the scalar transmission factor or the determinant factor. Its constant phase is immaterial. The total integral of $D$ on the line is $2\pi$ times its degree. The integral over $I$ is $L=qP$. In the mirror version $D$ is even and the integral over $-I$ is also $L$, so $L\le 2\pi n$ in either case.

Translate and rescale frequency so $I=[0,L]$ and the rescaled $D$ has mean one, using that $D\,du$ is phase increment. The ripple condition becomes
$$
 a\le D\le A,\qquad
 a=1-\eta,\quad A=1+\eta,\quad
 \eta=\rho(1+qH/L).
 \tag{4}
$$
For the upper bound on $P$ we can assume $L\ge\pi n$, since smaller values satisfy it immediately for large $n$. Hence $\eta=\rho+O(1/n)$. Constants below can be chosen uniformly for $\eta$ in a compact subinterval of $(0,1)$ containing these values.

# 3. A local bound inside the half-plane

Let $z=x+iy$ above the band have $d=\min(x,L-x)$ and let $y\ge 1$ with
$$
 \epsilon=1/y+y/d
$$
sufficiently small. Then
$$
 -\log |B(z)| \ \ge\
 \operatorname{arcosh}(1/\eta)-O(\sqrt{\epsilon}).
 \tag{5}
$$
This statement requires only (4) on the band. It is independent of the number and locations of the zeros.

**Proof.** Push the probability measure
$$
 p(u)\,du=\frac{y\,du}{\pi((u-x)^2+y^2)}
$$
forward by $u\mapsto B(u)$. The result on the unit circle has density
$$
 F(v)=\frac{1-|B(z)|^2}{|e^{iv}-B(z)|^2}
$$
relative to $dv/(2\pi)$. Indeed, for each positive integer $k$ the Poisson formula for the bounded analytic function $B^k$ gives its $k$th moment $B(z)^k$, and conjugation gives all remaining moments.

Write $\theta$ for a lifted phase on the band and $m=\int_0^L pD$. For almost every $v$,
$$
 2\pi\sum_{\substack{0\le u\le L\\ \theta(u)=v\bmod 2\pi}}p(u)
 =m+O(1/y).
$$
To see this, integrate $p(\theta^{-1}(t))$ in $t$, extended by zero outside the lifted interval. The total variation is bounded by the variation of $p$ plus two endpoint jumps, hence $O(1/y)$. The error of a shifted rectangle rule on the line is at most its mesh $2\pi$ times that variation.

Changing variables in the pushforward gives the in-band density $F_I$ by inserting $1/D(u)$ in the sum. Consequently
$$
 \frac{m-O(1/y)}{A}\le F_I(v)\le\frac{m+O(1/y)}{a},
 \qquad
 \int(F-F_I)\frac{dv}{2\pi}=O(y/d),\quad F\ge F_I .
 \tag{6}
$$
Here $m\ge a(1-O(y/d))$. The continuous $F$ therefore has minimum bounded below by a positive constant. Since its minimum is $(1-r)/(1+r)$ with $r=|B(z)|$, $r$ stays away from one and $F$ has a uniformly bounded derivative. Average (6) over an arc of length $\sqrt{\epsilon}$ about a maximum of $F$ to get $\max F\le m/a+O(\sqrt{\epsilon})$. Using the lower bound at the minimum yields
$$
 \left(\frac{1+r}{1-r}\right)^2
 =\frac{\max F}{\min F}\le\frac{A}{a}+O(\sqrt{\epsilon}).
$$
At equality without the error,
$$
 r=\frac{\sqrt A-\sqrt a}{\sqrt A+\sqrt a}
   =e^{-\operatorname{arcosh}(1/\eta)}.
$$
This proves (5), including the trivial case $r=0$. The ratio removes the unknown local mean $m$. Assuming it to be one everywhere would impose an extra restriction.

# 4. Every band edge has a cost

We convert (5) into a lower bound on the phase lost just outside the band. The key point is to approach the real axis in angle while moving farther from it in height. A fixed angle would leave an error in the logarithmic coefficient.

## A curve with a Green function bound

In the infinite strip $\zeta=s+i\phi$, $0<\phi<\pi$, let $\alpha(s)$ be the unique root in $(0,\pi)$ of
$$
 \alpha=e^{-s/2}\cos(\alpha/2).
$$
Set $Z(s)=e^{s+i\alpha(s)}$. For each upper half-plane zero $w$,
$$
 \int_{\mathbb R}-\log|b_w(Z(s))|\,ds
 \le 2\pi\arg w=\pi\int_{-\infty}^0 D_w(u)\,du ,
 \tag{7}
$$
where $D_w$ is the single summand of (3), and $0<\arg w<\pi$.

Indeed the strip function
$$
 U(s,\phi)=\min\{\phi,e^{-s/2}\cos(\phi/2)\}
$$
is nonnegative and superharmonic. Both branches are harmonic. The distribution $-\Delta U$ on their common curve has density
$$
 \left|\nabla(\phi-e^{-s/2}\cos(\phi/2))\right|
$$
with respect to arclength, by integration by parts on the two sides. The $\phi$-component of this gradient is at least one, so this measure dominates $ds$ on the curve. For clarity, the derivative used here is $1+\tfrac12e^{-s/2}\sin(\phi/2)$.

Use the positive Dirichlet Green function normalized by $-\Delta G=2\pi\delta$. In bounded rectangles inside the strip, Green representation at $\log w$ bounds the integral of that Green function against $-\Delta U$ by $2\pi U(\log w)$ since the boundary term is nonnegative. This formula also follows by smoothing $U$ locally and using positivity, first keeping compact pieces of the curve away from the evaluation point. Exhaust the strip by increasing rectangles. Their Green functions increase to the strip Green function by domain monotonicity and exhaustion (equivalently map to the disk and compare with growing concentric disks). The exponential maps the strip onto the half-plane, where the Green function is $-\log|b_w|$. Thus the integral in (7) is at most $2\pi U(\log w)\le2\pi\arg w$. Direct integration gives the last identity. The logarithmic singularity at a point of the curve is integrable.

## Localization and summation

Take an exterior segment $[-R,0]$ adjoining the left edge, $R=c_0 L$ with fixed $0<c_0\le1$. The real Möbius automorphism
$$
 f(z)=\frac{z}{1+z/R}
$$
maps that segment to the negative half-line. Apply (7) to all $f(w_j)$ and add. By invariance of the Green function, or substitution in each factor,
$$
 \pi\int_{-R}^{0}D(u)\,du
 \ \ge\ \int_{\mathbb R}-\log|B(f^{-1}(Z(s)))|\,ds.
 \tag{8}
$$
For $s_0\le s\le\log(R/8)$ and fixed sufficiently large $s_0$, $\alpha(s)\asymp e^{-s/2}$. At $z=f^{-1}(Z)=Z/(1-Z/R)$ one has
$$
 \Re z=\frac{\Re Z-|Z|^2/R}{|1-Z/R|^2}\asymp e^s,\qquad
 \Im z=\frac{\Im Z}{|1-Z/R|^2}\asymp e^{s/2}.
$$
The real part is below $L/2$. Thus (5) applies with error $O(e^{-s/4})$, integrable uniformly up to the upper endpoint. The integrand in (8) is everywhere nonnegative. We obtain
$$
 \int_{-R}^{0} D(u)\,du
 \ge \frac{\operatorname{arcosh}(1/\eta)}{\pi}\log L-O(1).
 \tag{9}
$$
The right edge follows by replacing every zero $w$ by $L-\bar w$ and reversing the band coordinate.

In the one-band version use two exterior segments. With mirrors use four disjoint segments, choosing $c_0$ small enough in terms of the fixed gap divided by $L$. The total loss is $2\pi n-L$ in the former case and twice this in the latter. In both cases
$$
 2\pi n-L\ge(2b/\pi)\log n-O(1)
$$
by (4) and $L\in[\pi n,2\pi n]$. This proves the required upper bound on the usable product. It did not need a positive transmission threshold beyond nonvanishing on the band.

# 5. A train attaining the scalar bound

In the construction we choose an auxiliary frequency coordinate $x$. We will map a slightly shortened interval to the physical band. Constants in the estimates can depend on $\rho$. Write
$$
 a_0=1-\rho,\quad A_0=1+\rho,\quad
 m_*=\sqrt{a_0 A_0},\quad X=2\pi n .
$$
Use the slowly varying density on $[0,X]$
$$
 m(x)=m_*+6(1-m_*)\frac{x}{X}\left(1-\frac{x}{X}\right).
$$
Its mean is one and $m_*\le m\le1+(1-m_*)/2<A_0$. Define the accumulated phase $F(x)=\int_0^x m(u)\,du$, $d(x)=1+\min(x,X-x)$ and
$$
 \begin{aligned}
 g(m)&=\log\frac{A_0+m}{A_0-m},\\
 \beta(x)&=g(m(x))+d(x)^{-1/2},\qquad
 y(x)=\beta(x)/m(x).
 \end{aligned}
$$
In particular $g(m_*)=b$. For $j=0,\ldots,n-1$ choose
$$
 x_j=F^{-1}(2\pi(j+1/2)),\qquad w_j=x_j+i y(x_j).
 \tag{10}
$$
Spacings and heights lie between strictly positive constants. Denote the phase derivative of the resulting train by $D_n$.

## Local comparison

Freeze the train at $x$ to the infinite lattice of heights $y(x)$ and centres
$$
 \widetilde x_j=x+\frac{2\pi(j+1/2)-F(x)}{m(x)},\qquad j\in\mathbb Z .
$$
The corresponding derivative is
$$
 D_\infty(x)=m(x)\frac{\sinh\beta(x)}
 {\cosh\beta(x)-\cos(F(x)-\pi)} .
 \tag{11}
$$
For example, periodizing $2y/(u^2+y^2)$ gives Fourier coefficients $m e^{-|k|my}$ at multiples $km$ of the fundamental frequency, which sum to (11).

Uniformly for $d=d(x)$ sufficiently large,
$$
 |D_n(x)-D_\infty(x)|\le
 C\left(\frac{\log(2n)}n+\frac1d\right).
 \tag{12}
$$
To prove it put $k=j+1/2-F(x)/(2\pi)$. Both the actual and the frozen displacements have the sign of $k$ and size comparable to $|k|$. For $|k|\le c_1d$ with a sufficiently small fixed $c_1$, both indices and the interpolating segments are interior, with $d(u)\ge d/2$ on the segments from $x$ to the actual centres. Taylor expansion of $F$, with $|m'|\le C/n$, gives
$$
 |x_j-\widetilde x_j|\le Ck^2/n,\qquad
 |y(x_j)-y(x)|\le C|k|(1/n+d^{-3/2}).
$$
The latter estimate uses the Lipschitz bound on the truncated distance profile, also valid across the midpoint. The position and height derivatives of the kernel are bounded along interpolation by $C/(1+|k|)^3$ and $C/(1+|k|)^2$, respectively. Summation gives
$O(\log(2n)/n+d^{-3/2}\log(2d))$.
Both far tails have absolute sum $O(1/d)$, proving (12).

The extreme values allowed by (11) are $m\tanh(\beta/2)$ and $m\coth(\beta/2)$. At $\beta=g(m)$ they are $m^2/A_0\ge a_0$ and $A_0$. On the compact parameter ranges in use, increasing $\beta$ by $d^{-1/2}$ moves **both** bounds inward by at least $c_2 d^{-1/2}$ for some $c_2>0$. From (12), taking first a large fixed margin $M$ and then large $n$, we have
$$
 a_0+c_3 d^{-1/2}\le D_n(x)\le A_0-c_3 d^{-1/2},
 \qquad M\le x\le X-M ,
 \tag{13}
$$
where $c_3>0$. In particular the slack is at least a positive multiple of $n^{-1/2}$ everywhere on this interval.

## Phase left outside

At the left end the loss before trimming is
$$
 \int_{-\infty}^0D_n(x)\,dx
 =\sum_{j=0}^{n-1}2\arctan\frac{y(x_j)}{x_j}
 =\frac b\pi\log n+O(1).
 \tag{14}
$$
For $j<n/2$ the centre relation gives
$$
 x_j=\frac{2\pi(j+1/2)}{m_*}+O((j+1)^2/n),\quad
 y(x_j)=b/m_*+O((j+1)/n+(j+1)^{-1/2}).
$$
Since $x_j\asymp j+1$, each summand differs from $b/(\pi(j+1/2))$ by $O(1/n+(j+1)^{-3/2})$, using the cubic remainder of arctangent near zero. The second half contributes $O(1)$ in total. Symmetry handles the right end. The train derivative is uniformly bounded everywhere by spacing and height bounds, so trimming any bounded length also costs $O(1)$.

Every interval obtained by trimming bounded lengths of at least $M$ at each end therefore has
$$
 \int D_n=2\pi n-(2b/\pi)\log n+O(1),\qquad
 \overline D_n=1+O(\log n/n).
 \tag{15}
$$
The error of the actual mean is smaller than the slack in (13). Thus the relative ripple test holds with respect to the **integral average**, even with $H=0$. Adding vacuum delay only relaxes this test. Affine conversion of the chosen interval to the physical band preserves the phase integral and relative excess ripple.

# 6. Staggering two channels

Place the factors of (10) with even $j$ in $E$ and those with odd $j$ in $O$. In the basis of symmetric and antisymmetric port combinations use these two eigenvalues. Equivalently, with reflection background,
$$
 S=\frac12\begin{pmatrix}E+O&E-O\\E-O&E+O\end{pmatrix}.
$$
This realizes a reciprocal lossless rational matrix, contractive above the real line, with determinant $EO$. Its transmission power is $|E/O-1|^2/4$ on the real line. We show that the trim $M$ in (13) can be chosen large enough for $|S_{12}|^2\ge T$ uniformly, for all large $n$.

## Relative phase on a lattice

In the frozen lattice of Section 5 put $u=F(x)-\pi$ and $\beta=\beta(x)$. Pairing the even and odd terms, the ratio $E/O$ for this lattice is
$$
 R_\infty(x)=
 \frac{\tan((u-i\beta)/4)}{\tan((u+i\beta)/4)}.
 \tag{16}
$$
Indeed the even sites give the product of
$(u-4\pi l-i\beta)/(u-4\pi l+i\beta)$ over integers $l$. Symmetric truncations converge to the ratio of the corresponding sines with arguments divided by four, by Euler's sine product. The odd sites shift $u$ by $2\pi$, giving the cosine ratio. A finite change to the endpoint convention does not affect the limit. Directly,
$$
 \frac{|R_\infty-1|^2}{4}
 =\frac{\sinh^2(\beta/2)}
 {\sinh^2(\beta/2)+\sin^2(u/2)}
 \ge\tanh^2(b/2)=\frac{1-\rho}{1+\rho}.
 \tag{17}
$$
The sign in (16) matters. At an even site the ratio is $-1$ and transmission is complete.

## Uniform control after truncation

A single factor at displacement $v=x-x_j$ has phase $-2\arctan(y_j/v)$ modulo $2\pi$ when $v\ne0$, where $y_j=y(x_j)$. On a tail of sites whose index distance from $F(x)/(2\pi)-1/2$ is at least $K\ge2$, its size is $O(1/K)$ in that branch. The alternating sum on either tail is also $O(1/K)$, with constants independent of $n,x$.

For the last assertion, adjacent phases at index distance $k$ on the same tail differ by at most
$$
 C\big(k^{-2}+|y_{j+1}-y_j|/k\big).
$$
This follows by differentiating the arctangent and using the uniform bounds on spacings and widths. The sampled widths have uniformly bounded total variation, since $m$ and $d^{-1/2}$ do and the defining smooth functions have bounded derivatives on the parameter ranges. Pair adjacent terms on each side and include any one unpaired term. The same estimate applies to the infinite frozen tails. This also explains why the grouping of factors in (16) is valid.

## Including the power endpoint

We need the rate of local approximation to reach equality in the condition on $T$. For $k=j+1/2-F(x)/(2\pi)$ use both tails $|k|>c_1 d$ as above, at cost $O(1/d)$. On $|k|<2$ compare factors directly. The bounds from Section 5 and the smoothness of each factor and reciprocal give total error $O(1/n+d^{-3/2})$ there, even if $x$ coincides with a site.

On either remaining range $2\le |k|\le c_1 d$ use $k$ as a real variable. Write
$$
 \begin{aligned}
 u(k)&=F^{-1}(F(x)+2\pi k)-x,\qquad
 \widetilde u(k)=2\pi k/m(x),\\
 Y(k)&=y(x+u(k)),\qquad \widetilde Y=y(x),\qquad
 \lambda=1/n+d^{-3/2}.
 \end{aligned}
$$
Both displacements have size comparable to $|k|$. The bounds used in (12) and differentiation of $u$ yield
$$
 |u-\widetilde u|\le Ck^2/n,\quad
 |u'-\widetilde u'|\le C|k|/n,\quad
 |Y-\widetilde Y|\le C|k|\lambda,\quad
 |Y'|\le C\lambda
$$
almost everywhere. These functions are absolutely continuous there. For the phase $f(u,Y)=2\arctan(Y/u)$ put $e(k)=f(u,Y)-f(\widetilde u,\widetilde Y)$. Then
$$
 |e(k)|\le C\lambda,\qquad |e'(k)|\le C\lambda/|k|.
$$
Indeed $f_u=O(|k|^{-2})$, $f_Y=O(|k|^{-1})$, $f_{uu}=O(|k|^{-3})$ and $f_{uY}=O(|k|^{-2})$ along the segment between parameter pairs. In the derivative, subtract the two $f_u$ terms before multiplying by the bounded $\widetilde u'$, and use the bound on $u'-\widetilde u'$ for the remaining term.

Pairing adjacent terms of the alternating sum of $e$ costs at most its total variation plus a possible unpaired endpoint value on each side. As phases exponentiate with Lipschitz constant one, the full comparison is
$$
 |E/O-R_\infty|\le C(1/d+\lambda\log(2d))
 \le C'\left(\frac1d+\frac{\log(2n)}n\right).
 \tag{18}
$$
The power comparison has at most the same error. In (17) the intermediate lower bound $\tanh^2(\beta/2)$ exceeds $(1-\rho)/(1+\rho)$ by at least a positive multiple of $d^{-1/2}$ since $\beta\ge b+d^{-1/2}$ and the derivative of this function is positive on the compact range. Thus for sufficiently large fixed $M$ and then large $n$, even the endpoint value of $T$ leaves power slack of order at least $n^{-1/2}$. Equations (3) and (15) now prove attainability of (2) for the determinant count.

\newpage

# 7. Mirrors and centre phase at fixed product

Here we make the affine placement explicit. For $v$ in a bounded range about $X/2$ and $\ell=X-O(1)$ use the coordinate
$$
 x=v+\ell(\omega-\omega_0)/W.
$$
The band $[v-\ell/2,v+\ell/2]$ will always lie in $[M,X-M]$. In the basic model insert this $x$ in the train. In the version for real time-domain signals put $\kappa=\omega_0/W>1/2$ and, for each scalar train $A$ (the matched train or each channel individually), use on the real axis
$$
 A(x)\,\overline{A(2v-2\kappa\ell-x)}.
 \tag{19}
$$
In complex frequency the second factor means the rational continuation obtained by conjugating both argument and value of $A$ after frequency reversal. The new zeros in physical coordinates are the negatives of the conjugates of the old ones. Every factor remains analytic and contractive in the upper half-plane, and (19) imposes the required reality symmetry.

Write $\chi=1$ if mirrors are present, $0$ otherwise. The extra argument on the band is to the left of zero by at least a positive multiple of $n$ when mirrors are used. There $D_n=O(1/n)$ by (3), and $E/O=1+O(1/n)$ by the same adjacent pairing as in Section 6, now with all displacements of order $n$. Hence the mirror terms cost at most $O(1)$ in integrated phase, perturb the derivative by $O(1/n)$ and preserve the strict transmission margin. The slack in (13) and the mean estimate (15) still give the stated ripple.

## Keeping the product exactly fixed

The phase integral $qP$ is
$$
 \begin{aligned}
 J(v,\ell)&=\int_{v-\ell/2}^{v+\ell/2}D_n(u)\,du\\
 &\quad+\chi\int_{v-2\kappa\ell-\ell/2}^{v-2\kappa\ell+\ell/2}
                 D_n(u)\,du .
 \end{aligned}
 \tag{20}
$$
Here and below terms prefixed by $\chi$ are omitted when there are no mirrors. Take $X/2\le v\le X/2+B$ with fixed $B>4\pi q/a_0$. Set $\ell_0=X-2(M+B)$. On any fixed range $\ell_0-C\le\ell\le\ell_0$, for sufficiently large $n$,
$$
 J_\ell\ge a_0/2,\qquad |J_v|\le 2A_0+1.
$$
Indeed the first integral gives the endpoint average for $J_\ell$ and an endpoint difference for $J_v$. All mirror endpoint contributions are $O(1/n)$ with $\kappa$ fixed.

Choose $C>2(2A_0+1)B/a_0$. Then $J_*=\min_v J(v,\ell_0)$ lies between $J(v,\ell_0-C)$ and $J(v,\ell_0)$ for every $v$. There is a continuous, differentiable choice $\ell(v)$ solving $J=J_*$, with $|\ell'|$ bounded independently of $n$. This follows from strict monotonicity and implicit differentiation. All trims are of bounded length, so $J_*/q$ has expansion (2).

At the centre the scalar phase for (19) is a difference of the two train phases. In the two-port case the transmission is a difference of two unimodular numbers divided by two. Its phase derivative along any parameter path where transmission stays nonzero is half the sum of their phase derivatives, since the remaining sine is real and of constant sign. The vacuum phase at $\omega_0$ is fixed. Thus the derivative of the lifted physical centre phase along the path is
$$
 \frac1q\left[D_n(v)
 -\chi\,D_n(v-2\kappa\ell(v))(1-2\kappa\ell'(v))\right]
 \ge\frac{a_0}{2q}
$$
for large $n$. The path spans more than a full turn at one exact product, as claimed.

## Optional transmission background

The determinant construction also works if the residual matrix at infinity must exchange the two ports. Start with $n-1$ train sites instead of $n$, then replace the odd channel by $-O$ times an extra scalar inner factor $C_n(\omega)$ which is $-1+O(1/n)$ on the band and tends to one at infinity. Apply this change after (19) when using mirrors. In the basic model take a zero at $\omega_0+i n W$. In the mirror model take two purely imaginary zeros at $i n W$ and $i W/n$. They satisfy the reality symmetry individually. On the fixed positive band these choices have the asserted values and phase derivatives $O(1/(nW))$, the latter with constants depending on $\kappa$ in the mirror case.

The total determinant degree is exactly as required. The extra phase integral is independent of $v,\ell$ and $O(1/n)$, the additional centre phase is fixed, and the added derivative in the train coordinate is $O(1/n^2)$. Transmission and ripple therefore retain their margins, and replacing $n$ by $n-1$ in (2) changes its main expression by $O(1)$. This proves the variant, with the degree in the mirror case counting all poles, including any on the imaginary axis.

\newpage

# 8. Two exact finite checks

To illustrate the distinction between a feasible train and an optimum, the accompanying files specify two particular staggered networks. The band in an auxiliary detuning coordinate is $[-l,l]$ with $l=88672558$. The 33 pairs of integer coordinates $(c_j,y_j)$ in the data file give the zeros $c_j+i y_j$ in alternating channels starting with $E$. The mirror case includes the additional zeros $-4l-c_j+i y_j$ in the same channels, corresponding to $\kappa=1$. The background is reflection. For $H=0$ both networks have minimum transmission power above $0.80$ and relative ripple below $0.10$. Their products satisfy
$$
 \begin{array}{c|c}
 \text{determinant degree}&\text{bounds on } P\\ \hline
 33 & 86.147648937686 < P < 86.147648937688\\
 66\ \text{including mirrors}&86.345643036589 < P <86.345643036591
 \end{array}
$$
The same networks retain feasibility and product for any $H\ge0$ after including the vacuum factor. These examples certify no claim of finite-order optimality.

## Exact verification

Form the complex polynomial
$$
 Q(x)=\prod_j (x-c_j-i\sigma_j y_j),
$$
including all specified zeros with $\sigma_j=1$ for $E$ and $-1$ for $O$. Then $E/O=Q/\bar Q$ on the real axis, so the power is $(\Im Q)^2/|Q|^2$. The denominator $|Q|^2$ is positive and is also a common denominator for (3). We bound $P$ by summing differences of arctangents at the endpoints. The verifier uses rational alternating-series bounds after argument reduction to $[0,1/2]$ and Machin's identity for $\pi/4$. Thus $\overline D=P/l$ is rigorously enclosed.

Clearing denominators gives three integer polynomial positivity tests, for power and the two sides of the ripple bound. For a polynomial $p$ of degree $d$ on $[a,b]$ the transformation
$$
 R(t)=(1+t)^d p\left(\frac{a+bt}{1+t}\right)
$$
reduces this to $t\ge0$ and the endpoint at infinity. A sufficient test is nonnegative coefficients with both extreme coefficients positive. Subdivide if necessary. The polynomials on the two halves, up to positive factors, are $(2+t)^dR(t/(2+t))$ and $R(1+2t)$. Thus the certificate covers the continuum, including the endpoints. Independent numerical checks of the complex matrices and of the curve integral in Section 4 are supplied separately.

\newpage

# Context and sources

[1] Yixiong Chen, [Physics Commons submission 7823](https://github.com/OpenRSI-Foundation/physics-commons/issues/7823), [pinned analysis](https://github.com/Schuture/physics-commons-solutions/blob/63ed8256066cb497a0979fd24e204564942ba480/swarm/PC-012845/solution.md), Sections 2 and 3. The [original check report](https://openrsi.foundation/openrsi-physics/commons/r/PCR-7823/) records the limitations of the finite optimizations and the vacuum-background approximation. The [problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-012845/) asks for a result about materials in addition to resonance count and phase.

[2] E. S. Kuh, [Synthesis of Lumped Parameter Precision Delay Line](https://doi.org/10.1109/JRPROC.1957.278295), Proceedings of the IRE 45 (1957), 1632–1642, Appendix II, equations (42)–(48). The uniform infinite train and its delay extrema are classical. In Section 5 the tuning varies on the scale of the entire band. The lower bound in Sections 3–4 treats arbitrary spacings and widths.

[3] O. Tsilipakos and T. Koschny, [Multiresonant metasurfaces for arbitrarily-broadband pulse chirping and dispersion compensation](https://arxiv.org/abs/2303.17214v1), Section III. This treats truncation of resonance sums for sheet conductivities. The factors in our theorem describe a rational scattering response.

[4] T. Jawecki and P. Singh, [Unitary rational best approximations to the exponential function](https://arxiv.org/abs/2312.13809v1), Section 1. They approximate the exponential uniformly. Our constraint is on the phase derivative relative to its own integral average.
