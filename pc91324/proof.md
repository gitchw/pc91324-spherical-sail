# Five beams first beat radial illumination on a spherical sail

## Results and scope

For [Physics Commons PC-91324](https://github.com/OpenRSI-Foundation/physics-commons/issues/12161), write $C_m$ for the leading barrier with at most $m$ **physical** beams, including the beam near the center. We prove

$$
 0.01944<C_4<0.01995,\qquad C_5>0.02034,\qquad
 0.02156<C_{33}\le C_\infty<0.02324 .
$$

Thus **five is the least number that strictly beats the optimum over all radial illuminations**. For reference, $C_{\rm rad}=0.02003053042143\ldots$ according to [Zhang and Cui, fixed note, §6](https://github.com/DelicateNorman/spherical-sail-barrier/blob/3c9fc8dc2f52b3499641fdaeeb0e3a405383ea17/proof.md). Section 6 below independently encloses the radial value to the precision needed here. Their §7 used 120 beams to prove a strict gain. Our bounds above are independent of their numerical certificates. Moreover, every maximizing rim measure in their limit problem satisfies

$$
 \left|\int_{s<\infty} e\,d\nu(e,s)\right|>0.22 .
$$

This excludes all nontrivial rotational symmetries of the directional marginal, even when depths break that symmetry. The moment measures directional power. The force-balance moment has an extra factor $\sqrt{s}$. Our designs use an off-axis central beam. Whether any finite count attains $C_\infty$ remains open.

## 1. Prior reduction and normalization

We use [Zhang–Cui §§2–4, especially (6)](https://github.com/DelicateNorman/spherical-sail-barrier/blob/3c9fc8dc2f52b3499641fdaeeb0e3a405383ea17/proof.md) as a prior theorem. In their specular unit-sphere model with thrust deficit budget $\delta$, $C_j=\lim_{\delta\downarrow0} B_j(\delta)/\delta^4=8\max D(J_\nu)$, where

$$
 J_\nu(y)=-\tfrac34|y|^2+\int f_s(e\cdot y)\,d\nu,\quad
 f_s(v)=(s+v)_+^{3/2}-s^{3/2}-\tfrac32\sqrt{s}\,v .
$$

Here $D$ takes the infimum of the path maximum over **all continuous paths** from zero to radius 4. The nonnegative measure on unit directions and depths $s\in[0,\infty]$ has mass at most one. Infinite depths contribute zero and may be dropped. For $j=m<\infty$ there are at most $m-1$ rim atoms. The reduction accounts for recentering, the strict local minimum and the extra physical beam. We do not use the proposed value of $C_3$ or the prior universal bound in the derivation.

Fix $b=D(J_\nu)>0$, put $k=(4b)^{1/4}$ and $T=s/k^2$. Then $8b=2k^4$. At $y=k^2 u$ the inequality $J_\nu(y)\ge b$ is equivalent to

$$
 4\int f_T(e\cdot u)\,d\nu\ \ge\ k(1+3|u|^2). \tag{1}
$$

For upper bounds, every ray reaches this level somewhere since its full radial segment is an allowed path. For lower bounds, we choose $k$ in advance and verify (1) on a closed polygon around zero within the end circle. Every escape path must then reach at least $k^4/4$. The case $b=0$ needs no upper estimate.

Every unrestricted maximizer has full mass at finite depths. Indeed, if its finite mass is $0<r<1$, divide that mass by $r$ and multiply all finite depths by $r^{-2}$. Homogeneity gives $J_{\rm new}(r^{-2}y)=r^{-4}J_{\rm old}(y)$. Evaluate the new barrier to radius $4r^{-2}$, which is equivalent to radius 4 by negativity outside 4 (extend or truncate paths). The positive barrier increases by $r^{-4}$, a contradiction. Zero finite mass gives zero barrier, ruled out by §5.

## 2. Opposite rays share a depth

Take a unit direction $n$. Choose points satisfying (1) on both rays and write their coordinates along $n$ as $zq,-z/q$ with $z,q>0$. Weight the inequalities by $1/(1+q^2)$ and $q^2/(1+q^2)$ respectively. The signed coordinate now has mean zero and second moment $z^2$. Put $c=|e\cdot n|$ and take $Q=q$ for a positive projection, $Q=1/q$ for a negative one. Zero projections contribute zero. Homogeneity gives

$$
 k\le \int c^{3/2} L(z) F_Q(T/(zc))\,d\nu,\qquad
 L(z)=\frac{4z^{3/2}}{1+3z^2},
$$

$$
 F_Q(t)=\frac{(t+Q)^{3/2}+Q^2(t-1/Q)_+^{3/2}}{1+Q^2}-t^{3/2}. \tag{2}
$$

The integrand is nonnegative by convexity. $L$ increases to one at $z=1$ and decreases thereafter. On $0<t<1/Q$ the derivative of $F_Q$ is

$$
 \tfrac32\left(\frac{\sqrt{t+Q}}{1+Q^2}-\sqrt t\right).
$$

It changes sign at $t_Q=1/[Q(Q^2+2)]$. Beyond $1/Q$, concavity of the square root makes the derivative nonpositive. Continuity covers the endpoints. Thus

$$
 F_Q(t)\le h(Q):=F_Q(t_Q)=\sqrt{\frac{Q}{Q^2+2}}\le H:=2^{-3/4}. \tag{3}
$$

The last maximum occurs at $Q=\sqrt2$. In particular $k\le H\int |e\cdot n|^{3/2}\,d\nu$ for every $n$.


## 3. Arbitrary measures and directional imbalance

For this section only, pad missing mass by a uniform directional measure (zero additional first moment), **after** applying (3). All added branch bounds are nonnegative. Denote the resulting probability by $\sigma$. With $n=(\cos\theta,\sin\theta)$ put

$$
 P(\theta)=\int |e\cdot n|^{3/2}d\sigma,\qquad
 W(\theta)=\int \operatorname{sign}(e\cdot n)|e\cdot n|^{3/2}d\sigma .
$$

Set $A=(h(q)+h(1/q))/2$, $B=(h(q)-h(1/q))/2$. Equations (2)–(3) give $k\le AP+BW$. The branch factors obey

$$
 A^2+15B^2\le 1/3 .
$$

Indeed, writing $v=q+1/q\ge2$ and $d=2v^2+1$, the left side is $12v/d-7/\sqrt d$. Its value at 2 is $1/3$ and it decreases since $12(2v^2-1)\ge14v\sqrt d$. The difference of the squared sides is $4(v^2-4)(46v^2-9)$. Cauchy–Schwarz and the tangent bound for a square root yield

$$
 P\ge 2^{3/4}k,\qquad
 \sqrt3\,k\le \sqrt{P^2+W^2/15}\le P+\frac{W^2}{30P}. \tag{4}
$$

The chosen ray points need no regularity. Only $P,W$ are averaged below.

Use normalized circular averages $\langle\cdot\rangle$. Put $I=\langle|\cos\theta|^{3/2}\rangle$, $J=\langle|\cos\theta|^{5/2}\rangle$, $m=|\int e\,d\sigma|$ (a moment in this section). Then $\langle P\rangle=I$ and

$$
 \langle W^2\rangle\le\frac4{3\pi}-2J^2(1-m^2). \tag{5}
$$

Decompose $\operatorname{sign}(\cos\theta)|\cos\theta|^{3/2}$ into $2J\cos\theta$ and a remainder orthogonal to both first harmonics. Averaging rotations against $\sigma$ replaces the first harmonic's squared norm $2J^2$ by $2J^2m^2$. The remainder stays orthogonal and Jensen's inequality bounds its squared norm by the original one. The original full squared norm is $\langle|\cos\theta|^3\rangle=4/(3\pi)$.

When $P\ge p>0$, write $\phi$ for the beam angle from the mean direction (any axis if $m=0$). For $x=|\cos\phi|$,

$$
 x\le (2+11x^2-4x^4)/9
 =2/3+(7/18)\cos(2\phi)-(1/18)\cos(4\phi).
$$

The difference from $x$ equals $4(1-x)(x+2)(x-1/2)^2/9$. Integration by parts gives $I_{a+2}=(a+1)I_a/(a+2)$ for $I_a=\langle|\cos\theta|^a\rangle$, $a>-1$. Hence the second and fourth cosine averages of $|\cos\theta|^{3/2}$ are $3I/7$ and $-3I/77$. The corresponding averages of $P$ equal these numbers times $\int\cos(j\phi)\,d\sigma$, with the same axes. Both averages in absolute value are at most $\langle P-p\rangle=I-p$. Integrating the majorant and using $m\le\int x\,d\sigma$ gives

$$
 m\le \frac23+\frac73\,\frac{I-p}{I}. \tag{6}
$$

We use $I<0.55642$ and $IJ=4/(5\pi)$, the latter by the beta integral $I_a=\Gamma((a+1)/2)/(\sqrt\pi\,\Gamma((a+2)/2))$. To check the former expand $(1-\sin^2\theta)^{3/4}$. After the constant all coefficients are negative. Truncation at term 8000 gives an upper bound, also at the endpoints by continuity of the finite bound. The averaged term magnitudes start at one with ratios $|4j-7|(2j-1)/(8j^2)$ for $j\ge1$. The program rounds these magnitudes down at scale $10^{18}$ before subtraction.

For a threshold $k_0$, take $p=1.68179 k_0<2^{3/4}k_0$. If $k\ge k_0$, (4)–(5) imply

$$
 k\le\frac1{\sqrt3}\left[I+\frac{4/(3\pi)-2J^2(1-m^2)}{30p}\right]. \tag{7}
$$

The strict upper bounds below use $3.14159<\pi<3.14160$, $\sqrt3>1.73205$, the upper bound on $I$ and the resulting lower bound on $J$. In (6), use the upper bound on $I$ also in $1-p/I$.

| Assumption | $k_0$ | Upper bound from (7) |
|---|---:|---:|
| unrestricted, using (6) | 0.3283 | 0.32828591 |
| $m\le0.22$ | 0.3222 | 0.32216553 |
| $m=0$ | 0.3215 | 0.32144590 |

Each row contradicts $k\ge k_0$. [moments.py](moments.py) checks the arithmetic, including the bounds on $\pi$ by the alternating series in Machin's identity. The first row gives $C_\infty<0.02324$. The second gives $8D<0.02156$ under its moment constraint, and the last gives $8D<0.02137$ at zero moment. The construction in §5 proves the claimed strict exclusion.


## 4. Why three rim beams cannot beat radial illumination

The key constraint is that a beam seen on two different lines has just **one** depth. We retain that depth when coupling three perpendicular tests. All numbers used in this section are rational inputs or enclosed by integers in [four.py](four.py).

### 4.1. A bound with the physical depth retained

Fix $t=T/c$ for $c>0$. The two signed, unprojected coordinates in (2), with signs switched if needed, define a random variable $X$ with mean zero and second moment $z^2$. Suppressing the factor $c^{3/2}$, the contribution in (2) equals

$$
 \frac{4}{1+3z^2}\left[\mathbb E(t+X)_+^{3/2}-t^{3/2}\right].
$$

For every $d>0$,

$$
 v_+^{3/2}\le\kappa(v+d)^2,\qquad \kappa=\frac{3\sqrt3}{16\sqrt d}.
$$

Indeed the quotient on $v>0$ peaks at $v=3d$ and the other half-line is immediate. Choose $d$ to satisfy $(t+d)^2-t^{3/2}/\kappa=1/3$. The last expectation bound then gives the uniform coefficient $4\kappa/3$, independent of the two radii. An explicit parametrization is

$$
 R(a)=(1-a)^2(9a^2+2a+1),\quad
 d=\frac1{\sqrt{3R(a)}},\quad
 t=3da^2,\quad E(t)=\frac{4\kappa}{3}=\left(\frac{27R(a)}{256}\right)^{1/4},\quad 0\le a<1 .
$$

Substitution gives the stated equation for $d$. The map $t(a)$ increases from zero to infinity since $4R-aR'=4(1-a)(4a^2+a+1)>0$ on this range. Also $R'=12a(3a-1)(a-1)$, so $E$ peaks at $a=1/3$, $t=1/\sqrt{32}$, with value $H$, then decreases. Thus a lower bound on $T/c$ beyond this peak gives a penalty even if both radii are free.

### 4.2. Three tests, one with opposite signs

Drop zero weights and infinite depths. Increase the remaining weights proportionally to sum to one if necessary, which only increases $J$ pointwise. Equivalently one may normalize the nonnegative right sides of the tests. If the directions lie on at most two unoriented lines, take the perpendicular to the heavier line. Then $k\le H/2$, also covering the single-line case. The empty case gives zero.

Otherwise let $e_i$, $w_i$, $T_i$ be the three directions, weights and scaled depths. For $i=1,2,3$ use (2) perpendicular to $e_i$. Put $c_{ij}=|\det(e_i,e_j)|$. At least one test sees the other two beams with opposite signs. Indeed among $\det(e_1,e_2),\det(e_2,e_3),\det(e_3,e_1)$ two have the same sign, and at their common index reversing one determinant gives opposite signs. Call this test 2. Reverse its axis if necessary to have $q\ge1$, and label the positive beam 1, the negative 3.

Multiply test $i$ by $w_i$ and sum. On each unordered pair the two coefficients multiplying the common $c_{ij}^{3/2}$ add. Bounds on these sums are

$$
\begin{aligned}
 g_{12}&=H+L(z) F_q(T_1/(zc_{12})),\\
 g_{23}&=H+L(z) F_{1/q}(T_3/(zc_{23})),\\
 g_{13}&=E(T_1/c_{13})+E(T_3/c_{13}).
\end{aligned} \tag{8}
$$

The first two $H$ terms bound beam 2 in tests 1 and 3. The last line bounds beams 1 and 3 in each other's tests, retaining exactly the depths occurring in test 2. Ignoring the common depth and maximizing (3) independently loses this constraint.

Let $\lambda=949/1000$. The matrix $\sum w_i e_i e_i^\top$ has trace one, so its determinant is at most $1/4$. Expanding the determinant gives $\sum_{i<j}w_i w_j c_{ij}^2$. Therefore, with $a,b',c'$ upper bounds on $g_{ij}c_{ij}^{3/2}-\lambda c_{ij}^2$ for pairs $12,23,13$ respectively,

$$
 k\le\lambda/4 + a w_1w_2+b'w_2w_3+c'w_1w_3
 \le\lambda/4+\frac{ab'c'}{2(ab'+b'c'+c'a)-a^2-b'^2-c'^2}. \tag{9}
$$

For the second step we use positive coefficients satisfying the strict triangle inequalities, checked after enlarging small coefficients. To verify the formula set $w_3=1-w_1-w_2$. The quadratic's Hessian has diagonal entries $-2c',-2b'$ and off-diagonal $a-b'-c'$. Its determinant is the displayed positive denominator. The unconstrained maximum, obtained by solving the two linear derivative equations, is the displayed fraction. This bounds the whole weight simplex, including its boundary.

### 4.3. Coverage of the continuous parameters

For any constant upper coefficient $g\ge0$ over a projection cell $[l,u]$, the maximum of $g x^{3/2}-\lambda x^2$ is at $(3g/(4\lambda))^2$ clipped to the cell. The interior value is $27g^4/(256\lambda^3)$. The routine named cap computes this bound. In the following rules, any bound unrestricted in the projection uses $[0,1]$.

* For $q\ge5/4$ use $2H,H+h(4/5),2H$ as the three coefficients in (8), since $h$ increases up to $\sqrt2$. This covers arbitrarily imbalanced radii.
* For $1\le q\le5/4$ use 50 closed intervals $[u,v]$ of width $1/200$. The two branch maxima are bounded by $h(v)$ and $h(1/u)$. For $z\le0.88$ or $z\ge1.14$ multiply those branch bounds by $\max(L(0.88),L(1.14))$, add $H$ to each and use $2H$ for the last pair. This covers all positive tail radii.
* Within the remaining range use 13 closed $z$-cells of width 0.02. Bound $L$ at the closest point to one. Independently for $T_1,T_3$ use the consecutive endpoints $0,0.16,0.17,\ldots,0.30,\infty$. The projection endpoints are $0,0.70,0.71,\ldots,1$ for each pair. Projections are maximized independently by taking the largest cell bound. Allowing zero enlarges the search.
* On pair 13 a depth cell starting at $s_0$ and a projection cell ending at $c_1$ give $T/c\ge s_0/c_1$. Apply §4.1 with $H$ if the lower bound is below the peak and the decreasing envelope thereafter.
* For pairs 12 and 23 subtract a guaranteed loss from the respective $h$ bound before multiplying by the $L$ bound. With $s_1$ the depth cell's upper endpoint, $z_0,c_0$ lower endpoints, take $t_{\max}=s_1/(z_0 c_0)$. Use zero loss if the depth is unbounded or $c_0=0$. Otherwise the loss is at least

$$
 \Delta(Q_{\max},t_{\max}),\quad
 \Delta(Q,t)= h(Q)-F_Q(\min(t,t_Q)),\qquad
 Q_{\max}=v\ \text{or}\ 1/u
$$

respectively. Indeed $\Delta$ decreases in $t$. It is nonincreasing in $Q$ here because it integrates the positive part of $F_Q'(\tau)$ from $t$ up to the optimum (zero if $t\ge t_Q$). For $\tau\ge0$ the derivative in $Q$ of $\sqrt{\tau+Q}/(1+Q^2)$ has the sign of $1-3Q^2-4Q\tau<0$ for $Q\ge4/5$. This also proves the assertion across the moving endpoint by integrating the positive part of the first-branch derivative formula over $[t,\infty)$.

### 4.4. Integer implementation

The scale is $N=10^{10}$. The function root returns $\lfloor N\sqrt x\rfloor$ by integer square root after flooring $N^2x$. Adding one gives an upper bound. In the loss, the positive terms $h(Q), t^{3/2}$ are rounded down and $(t+Q)^{3/2}/(1+Q^2)$ up before subtraction whenever $t<t_Q$. Taking the maximum with zero preserves a lower bound. Branch and product factors are rounded up. For $E$ on the decreasing branch, bisection compares $3a^4$ with $t^2 R(a)$ exactly. The lower bracket on the $1/N$ grid gives an upper envelope, falling back to $H$ if it crosses the peak. Two nested integer square roots and an added unit round the fourth root up.

The cap routine compares the unclipped maximizer with cell endpoints by cross multiplication. At an endpoint represented by integer $j$, it uses $\lfloor\sqrt{j^3/N}\rfloor+1$ for the scaled $3/2$ power and subtracts the exact quadratic. The interior formula, products and (9) use ceiling division. In (9) all three coefficients are raised to at least $\lfloor N/6\rfloor$ in scaled units. The triangle and denominator checks are explicit, and $N\lambda$ is divisible by four.

There are $1+50(1+13\cdot16^2)=166451$ coefficient triples. The largest rounded right side of (9) is $3159353639/N<0.31602$, which proves $C_4<0.01995$ by $2(0.31602)^4<0.01995$. The finite check covers continuous boxes and unbounded tails. No optimal directions, weights or crossing radii are assumed.


## 5. Three rational polygon certificates

### 5.1. Beam data and physical realization

The files [design4.json](design4.json), [design5.json](design5.json) and [design33.json](design33.json) specify exact designs. Divide the stored k, orbit triples and cosine coefficients by $D_0=10^8$. A triple $(w,T,d)$ gives total mass $w$ split equally between

$$
 e_\pm=\frac{(1-d^2,\ \pm2d)}{1+d^2},\qquad s=k^2T .
$$

When $d=0$ take one beam with the full orbit mass. For example the five-beam design has two pairs with triples

| $w$ | $T$ | $d$ |
|---:|---:|---:|
| 0.42662260 | 0.12973496 | 0.15249787 |
| 0.57337740 | 0.21622634 | 0.62818072 |

Both pairs lie on the positive horizontal side. The directional imbalance is intentional. All depths are positive. Reflection cancels the off-diagonal Hessian term. The verifier checks total mass one and both diagonal inequalities

$$
 \sum_i p_i e_{ij}^2/\sqrt{T_i}>2k,\qquad j=1,2
$$

where $p_i$ are individual rim weights. These imply $\nabla^2 J_\nu(0)\succ0$ since the Hessian is $-3I_2/2+(3/(4k))\sum_i p_i e_i e_i^\top/\sqrt{T_i}$. The gradient vanishes by definition of $f_s$.

For clarity, the physical realization from Zhang–Cui §4 can be applied here without moving the scaled well. Place rim fractions $w_i=\delta(1-\delta)p_i$ at $b_i=\sqrt{1-4\delta^2 s_i}\,e_i$. Put the remaining mass $w_0$ at the small solution of

$$
 w_0 b_0\sqrt{1-|b_0|^2}=-\sum_i w_i b_i\sqrt{1-|b_i|^2}.
$$

The right side is $O(\delta^2)$, giving $b_0=O(\delta^2)$ by local inversion. This enforces exact stationarity. The second moment is at most $\delta(1-\delta)+O(\delta^4)\le\delta$ for small enough $\delta$. All $s_i>0$ ensure local second-derivative convergence in the scaled coordinates, so the strict well persists. This adds exactly one central beam to the 3, 4 or 32 rim beams. This construction concerns the leading high-thrust limit only.

### 5.2. Rational polygon

Here $u$ is the coordinate of (1). For $M=1024$, take the first-quadrant directions

$$
 (x,y)=\frac{(M^2-i^2,\,2Mi)}{M^2+i^2},\qquad i=0,\ldots,M.
$$

Continue to the negative horizontal axis by reversing the sequence, omitting the repeated top and negating the horizontal component. Multiply each unit vector by $\sum_j a_j T_j(x)$ where $a_j$ are the scaled cosine coefficients and $T_j$ here denotes the Chebyshev polynomial of the first kind. Only the vertex values matter. The program computes them by the recurrence $T_{j+1}=2xT_j-T_{j-1}$ with denominators cleared. Round each Cartesian component down on the lattice $1/P_0$, $P_0=10^{12}$. The resulting vertices, joined by straight segments and reflected across the horizontal axis, define the polygon.

The program checks opposite horizontal endpoints, strictly positive interior heights, and positive consecutive determinants on the upper arc. Each segment thus sweeps exactly its intermediate angles, with no reversals, and the reflection closes a positive radial graph. The check $k^2\|u\|_1<4$ at every vertex places the scaled polygon strictly inside the target circle by convexity. Every continuous path from zero to that circle must cross it.

### 5.3. Edge lower bounds

On one segment, fix a beam and put $v=e\cdot u$. Let $\alpha$ be the square root of the positive part of $T+v$ at the midpoint, rounded **down** on the $1/P_0$ lattice. For every real $x$, convexity gives

$$
 x_+^{3/2}\ge \tfrac32\alpha x-\tfrac12\alpha^3.
$$

Use this tangent at $\alpha^2$ for $x=T+v$, then subtract $\sqrt T(T+3v/2)$. The result is affine along the edge, valid even through grazing. After summing and subtracting $k(1+3|u|^2)$ as in (1), the lower function is concave on the segment. Its minimum is at an endpoint. Both endpoints use the **same** tangent for each beam on that edge.

In [lower.py](lower.py), store $T$ as $T'=P_0T$, $e=(A,B)/E_0$, and the endpoint projection as $v=V/(E_0P_0)$. For endpoint numerators $V_1,V_2$, $a=P_0\alpha$ is the integer square root after flooring
$\max(0,2T'E_0+V_1+V_2)P_0/(2E_0)$. Take $R=\lfloor\sqrt{T'P_0}\rfloor$ and $R'=R+1$ when $2T'E_0+3V\ge0$, otherwise $R'=R$. Thus the subtracted product uses an upper bound even for negative multipliers. A lower bound on $P_0 f_T(v)$ is

$$
 \left\lfloor \frac{3a(T'E_0+V)P_0-a^3 E_0-(2T'E_0+3V)R'P_0}{2E_0 P_0^2}\right\rfloor .
$$

The weights have denominator $2D_0$. The verifier sums the lower bounds against their integer numerators, then compares to the exact quadratic after clearing denominators. The Hessian check uses the upper root $R+1$ in each denominator. All tests are integer or rational operations.

| Physical beams | Chosen $k$ | Minimum certified endpoint margin in (1), rounded down in units of $10^{-12}$ | Consequence |
|---:|---:|---:|---:|
| 4 | 0.31400 | 86970152 | $C_4>0.01944$ |
| 5 | 0.31758 | 30287987 | $C_5>0.02034$ |
| 33 | 0.32223 | 31161559 | $C_{33}>0.02156$ |

All 4096 edges per design are covered using reflection. The strict numerical claims follow from $C_j\ge2k^4$ and the exact choices of $k$. Combining §§4–5 with monotonicity in the allowed beam count and the radial enclosure in §6 proves the five-beam threshold. Combining §§3 and 5 shows that no limiting design with directional moment at most 0.22 is globally optimal. Neither comparison establishes finite attainment.

### 5.4. Second check of all edges

The separate [audit.py](audit.py) evaluates the rational vertex polynomial by Clenshaw recurrence and checks orientation and containment again. Let $G(u)=\sum_i p_i f_{T_i}(e_i\cdot u)$, a convex function. For an edge with endpoints $a,b$ and midpoint $m$, set $u=(1-t)a+tb$ and $u'=ta+(1-t)b$. For $0\le t\le1$,

$$
 G(u)\ge 2G(m)-G(u')\ge 2G(m)-tG(a)-(1-t)G(b).
$$

The last expression is affine. Subtracting the quadratic as in (1) again permits endpoint checks. This verification bounds $G(m)$ below and both endpoint values above directly, with rational arithmetic and integer roots at scale $10^{16}$. For a positive argument $v$, the scaled $3/2$ power is enclosed by the integer square root of the floored scaled square $10^{32}v^3$ and the next integer. For the subtracted term choose the root bound according to the sign of its multiplier, and round each weighted summand outward. All three polygons pass this second method, independently of the tangent calculation.


## 6. Independent coarse radial separation

For completeness the threshold comparison needs none of the digits from the prior radial calculator. Following the radial averaging in Zhang–Cui §6, let

$$
 A(t)=\frac1\pi\int_0^\pi(t+\cos\theta)_+^{3/2}\,d\theta,\qquad H_r(t)=A(t)-t^{3/2},\qquad h_r=\sup_{t\ge0}H_r(t).
$$

At radius $\rho$ the radial response is bounded by $\rho^{3/2}h_r-3\rho^2/4\le h_r^4/4$, by averaging over each ring with $t=s/\rho$. This gives $C_{\rm rad}\le2h_r^4$ by the radial upper reduction. Conversely take a uniform ring at $s=0.23\,l^2$ where $l$ is the lower bound below for $H_r(0.23)$. At radius $l^2$ it gives at least $l^4/4$. Since $16s<1$, the Hessian at zero is positive definite by the isotropic version of §5.1. The physical ring and centered remainder realize this lower bound by the same local convergence and radial crossing argument.

[radial.py](radial.py) obtains

$$
 l=0.31618149186390\le H_r(0.23)\le h_r\le 0.31720094492902.
$$

For $t\ge1$, concavity of the square root gives $H_r'(t)\le0$. On $[0,1]$ use the convexity of $A$ to interpolate its upper endpoint bounds on cells of length $1/128$. The interpolation excess for $t^{3/2}$ is at most $(1/128)^{3/2}$ since its tangent remainder is bounded by the displacement to the power $3/2$, by integrating the half-Hölder square root. Thus it suffices to add that error to the largest grid upper bound for $H_r$.

At each depth the angular integrand decreases on $[0,\pi]$. Use 4096 equal cells, left sums for upper bounds and a right sum for the lower bound. Starting at $1,-1$, enclose all cosines by twelve repetitions of the positive half-angle square root and reflection, intersecting with $[-1,1]$. At scale $10^{14}$ each square root is rounded down at the lower input and up at the upper input by integer square root and an extra unit. The same rule applied to the cube of the positive part bounds the $3/2$ power. Round sums and subtractions outward. The check gives $0.01995<2l^4\le C_{\rm rad}\le2h_r^4<0.02034$, completing the comparison.
