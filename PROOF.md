# Prescribing full twists in the planar Newtonian three-body problem

**Oleg Grudinov** · Independent researcher  
Research manuscript for Physics Commons PC-9315 · 28 December 2026  
Computer-assisted partial result · Revision 3

## Abstract

We construct collision-free inertial periodic motions for explicit conjugacy classes in the pure three-strand braid group. For both orientations of the figure-eight commutator at power $n\ge1$ we certify every central exponent $k$ with $2|k|\le n$. For each fixed nonzero integer $k$ this yields infinitely many nonconjugate classes with identical pair windings $(k,k,k)$, realized over least periods. A second construction gives at least nine oriented labeled solutions in $[a^{588}z^{-317}]$ over their least periods, counted modulo time translation and common rotation. At least four remain distinct under permutations, reflections, time reversal and Newtonian similarity. These bounds hold whenever the three masses can be normalized to satisfy $|m_i-1|\le2^{-35}$ independently. The proof combines Fourier enclosures, a scalar intermediate-value argument near a symmetry-breaking branch and the classical retrograde variational construction. An optional application of an earlier continuation extends the eight-solution bound for equal masses to a wider angle interval outside a finite exceptional set. On compact subsets of the wider interval avoiding that set, persistence for nearby masses is qualitative. No numerical radius is asserted there. These are partial results for PC-9315.

## 1. Statements

Put $G=1$. Bodies are labeled, planar, collision-free and in their center-of-mass frame. Identify the plane with $\mathbb C$. Use the coordinates

$$
 x=q_2-q_1,\qquad y=q_3-q_1,\qquad w=y/x.
$$

They identify configuration space with $\mathbb C^*\times(\mathbb C\setminus\{0,1\})$ via $(x,w)$. Indeed $q_1=-(m_2 x+m_3 y)/(m_1+m_2+m_3)$ recovers the configuration. The first factor gives the positive central generator $z$. In the second factor let $a$ go counterclockwise about 1 (the 23 collision) and $b$ about 0 (the 13 collision). Use a base point in $(0,1)$, with simple stems along that interval. Both have zero first coordinate in the fundamental group. Let $W=bab^{-1}a^{-1}$ and $B=z^{-2}a^4$. Brackets denote conjugacy. The pair order is 12, 13, 23.

**Theorem 1.** Suppose a common mass unit can be chosen so that

$$
  |m_i-1|\le 2^{-35}\quad(i=1,2,3).
$$

For integers $n\ge1$ and $k$, each applicable row gives the following lower bound on the number of oriented labeled solutions modulo time translation and common planar rotation. The period over which the braid is read is $2\pi n$ in our normalization. It is the least inertial period if $\gcd(n,k)=1$, and in general the least period is $2\pi n/\gcd(n,k)$.

| Pure braid class | Condition | Pair windings | At least |
|---|---|---|---:|
| $[W^{\pm n}z^k]$ (each sign) | $2\lvert k\rvert\le n$ | $(k,k,k)$ | 1 |
| $[B^nz^k]$ | $-1/4\le k/n\le 11/64$ | $(k-2n,k-2n,k+2n)$ | 2 |
| $[B^nz^k]$ | $-1/16\le k/n\le 1/8$ | same | 4 |

The bounds in overlapping rows are not additive. Time reversal gives the inverse classes. A consistent relabeling gives the corresponding statements for the other pairs. When masses differ, solve first for the inversely permuted mass vector, then put the labels back. Multiplying all masses by the same factor $\lambda>0$ and all lengths by $\lambda^{1/3}$ preserves time. The ordinary Newtonian similarity can then prescribe any positive period of traversal.

For example, for each fixed $k\ne0$, infinitely many **least-period** orbits have identical pair windings $(k,k,k)$ but distinct pure braid classes. Take arbitrarily large $n$ coprime to $k$. Cyclic reduction in the free group gives length $4n$. Even at $k=1,n=2$ the endpoint of the angle interval matters. For $k=0$ the first row alone gives no such infinitude of minimal orbits by repetition. The second construction at $n=1,k=0$ gives four labeled motions with braid $B$ over their least periods although $B$ itself is a square in $P_3$.

A quantitative version follows. At each $n\ge3$ this gives $2\varphi(n)$ pairwise nonconjugate classes which are not proper powers, each realized over a least period. Here $\varphi$ is Euler's totient. Indeed the reduced residues have one representative in the symmetric range because a possible tie at the endpoints is not coprime. The four-letter cyclic word $W$ has no shorter repeating block, and its inverse is not a cyclic shift. A root of degree $d$ of $W^{\pm n}$ in the free group would have $d\mid n$ by cyclic reduction. A root of the full class also requires $d\mid k$. These assertions count classes with fixed labels and orientation.

**Theorem 2 (uniform multiplicity).** With the hypotheses of Theorem 1 there are at least eight oriented labeled solutions of class $[B^nz^k]$ whenever

$$
 \left|\frac{k}{n}-w_0\right|\le 2^{-14},
 \qquad w_0=-\frac{43024368043}{2^{38}} .
$$

There are no exceptional angles in this assertion. The period convention and the least-period formula of Theorem 1 hold for these eight solutions. For reduced slopes at least three remain distinct even after arbitrary fixed permutations, spatial reflections, time reversal and Newtonian similarity. With odd numerator the count increases to at least four by Corollary 3. The proof uses [two scalar crossings](CROSSINGS.md) and family C of Theorem 1.

**Corollary 3 (adding a retrograde orbit).** In the two peripheral rows of Theorem 1 and in Theorem 2 increase the counts to three, five and nine respectively when the specified braid may be read over any period. If $k/n$ is reduced and $k$ is odd, all the increased counts hold over least periods. See [the variational argument](RETROGRADE.md).

Two examples in Theorem 2 illustrate the arithmetic.

| $k/n$ | Braid | Pair windings | Guaranteed count over least periods |
|---|---|---|---:|
| $-23/147$ | $[a^{588}z^{-317}]$ | $(-317,-317,271)$ | 9 |
| $-18/115$ | $[a^{460}z^{-248}]$ | $(-248,-248,212)$ | 8 |

In the second example the additional orbit has to be traversed four times. For an explicit infinite sequence giving nine, put $n=115^2 j$, $k=1-18\cdot115j$ for any integer $j\ge2$. Then $k$ is odd and coprime to $n$ since $k\equiv1\bmod 115j$. The slope differs from $-18/115$ by $1/(115^2j)$ and $|w_0+18/115|<2^{-39}$. The powers $4n$ distinguish the classes.

**Theorem 4 (additional range using PC-14356).** For equal masses there are at least eight oriented labeled least-period solutions of class $[a^{460}z^{-248}]$ with pair windings $(-248,-248,212)$. The same lower bound of eight holds for $[B^nz^k]$ at every reduced fraction $k/n$ with

$$
 -0.9840 \le 2\pi k/n\le -0.9830
$$

outside a finite exceptional set. On compact subsets avoiding that set, the bound persists for all sufficiently close masses. The exceptional set need not be known for the first, explicit assertion. See [the bridge argument](BRIDGE.md) for the precise dependencies and a further persistence statement. Theorems 1 and 2 and Corollary 3 are independent of the validity of the earlier continuation. The conclusion of Corollary 3 applies also to the eight solutions of Theorem 4, restricting the mass neighborhood to the one in the variational argument if necessary.

The convention in the count is important. A permutation of labels, reflection of space or reversal of time is not divided out. In particular the count of nine uses this convention throughout.

## 2. From relative rotations to a pure braid

Use the inertial edges $e^{i\omega t}(x(t),y(t))$, where we now denote the **rotating** edges by $x,y$ and they have period $2\pi$. One relative cycle rotates the state through $2\pi\omega$ radians. In a continuous collision-free family the closed rotating loop has a constant conjugacy class $[z^j V]$. For $\omega=k/n$, follow it for $n$ cycles. The second coordinate $w$ describes $V^n$, while the first coordinate gains $k$ whole turns from the factor $e^{i\omega t}$. Both inertial positions and velocities return. Thus the answer is

$$
 [z^{nj+k} V^n].
$$

For a general word $V$ the three link numbers over one rotating cycle are $j,j+\mathrm{exp}_b V,j+\mathrm{exp}_a V$, by the identities $y=xw$ and $y-x=x(w-1)$. The word itself must be determined separately. No monotonicity of an angle along an arclength parameter is needed.

The calculation below proves the following three connected families for every mass vector in the box. Angles are in **turns** per relative cycle.

| Family | $\omega$ | $j$ | Rotating word, up to cyclic order | Lower bound on all pair distances |
|---|---|---:|---|---:|
| E | $[0,1/2]$ | 0 | $W$ | 0.185 |
| I | $[-1/16,1/8]$ | −2 | $a^4$ | 0.324 |
| C | $[-1/4,11/64]$ | −2 | $a^4$ | 0.295 |

Switching labels 1 and 2 sends $(x,w)$ to $(-x,1-w)$, interchanges the meridians and takes $[W]$ to $[W^{-1}]$. Together with time reversal this gives both signs and both directions of central twist for E. Switching 2 and 3 sends $(x,w)$ to $(xw,1/w)$. For the peripheral word $a^4$ the winding of $w$ about zero is zero and $1/w$ preserves the positive meridian about 1 up to conjugacy. Thus both I and C give partners in the same class.

Write $x_j,y_j$ for Fourier coefficients. The check finds two nonzero consecutive modes of $x$ on each parameter cell. A relative shift by $s$ would require the same multiplier $e^{i(j+\omega)s}$ for both modes. Hence $s\in2\pi\mathbb Z$. The first inertial return now follows by reducing $k/n$. In particular two orbits with the same normalized relative period cannot be identified further by changing the Newtonian scale.

The quantities $J_0=\operatorname{Im}(x_0\overline{y_0})$ and $D_0=|x_0|-|y_0|$ are unchanged by rotation and time shift, including the constant rotation induced by shifting the inertial clock. Both change sign under interchange of 2 and 3. On I we prove $J_0>0.042$. On C both Fourier series have real coefficients, hence $J_0=0$, and $D_0>0.090$. This separates all four solutions even when the swapped construction uses different input masses. It also explains why equal pair windings are insufficient to count or identify the motions.

## 3. Boundary equations

Let $r=(x,y,y-x)$, $f(u)=u/|u|^3$, applied componentwise, and

$$
 M(m)=\begin{pmatrix}m_1+m_2&m_3&-m_3\\m_2&m_1+m_3&m_2\end{pmatrix}.
$$

Subtracting the body equations and undoing the rotation gives the residual

$$
 {\cal F}_j(X)=(j+\omega)^2 X_j-(M(m) f(r))_j,\qquad X=(x,y).
$$

A zero gives a Newtonian solution since the center of mass is fixed. For C restrict to real Fourier coefficients. This subspace is invariant under the equation because $X(-t)=\overline{X(t)}$. For E and I set $\operatorname{Im}x_{\pm g}=0$ and delete the corresponding two residual coordinates, with $g=1$ for E and $g=2$ for I. All estimates refer to the resulting square problem.

Here is why no equation is lost. The mass metric on the edge pair is

$$
 N=\frac{1}{\sum m_i}
 \begin{pmatrix}m_2(m_1+m_3)&-m_2m_3\\-m_2m_3&m_3(m_1+m_2)\end{pmatrix}.
$$

In particular, direct multiplication gives

$$
 NM(m)=\begin{pmatrix}
 m_1m_2&0&-m_2m_3\\
 0&m_1m_3&m_2m_3
 \end{pmatrix},\qquad
 \det N=\frac{m_1m_2m_3}{m_1+m_2+m_3}>0 .
$$

The residual multiplied by $N$ is the gradient of the periodic action with kinetic term $\tfrac12\|X'+i\omega X\|_N^2$ and positive inverse-distance terms $\sum_{i<j}m_im_j/|q_i-q_j|$. Orthogonality to $iX$ and $X'$ follows by invariance under rotation and phase translation. Suppose that only the imaginary residuals $i d_j$ in the first component remain, for $j=-g,g$. Set $c_j=\operatorname{Re}((m_1+m_3)x_j-m_3y_j)$. Pairing with $iX$ and $X'$ in that order, using the real inner product averaged over a period, gives the following equations after dividing out $m_2/(\sum_i m_i)$.

$$
 \underbrace{\begin{pmatrix}
 c_{-g}&c_g\\
 -g c_{-g}&g c_g
 \end{pmatrix}}_{H_g}
 \begin{pmatrix}d_{-g}\\d_g\end{pmatrix}=0,\qquad
 \det H_g=2g\,c_{-g}c_g .
$$

The test in topology.py bounds $|\operatorname{Re}(2x_j-y_j)|$ away from zero with $3\cdot10^{-5}$ allowed for the enclosure and mass change. Thus both $d_j$ vanish.

## 4. Norms and finite polynomials

For a scalar periodic series use $\|v\|=\sum_j(|\operatorname{Re}v_j|+|\operatorname{Im}v_j|)$, summing over edges as well for the unknown pair. This real Wiener algebra norm dominates the uniform norm, is submultiplicative and preserves conjugation. A derivative with two time differentiations has domain $\sum(1+j^2)|v_j|_1<\infty$. The inverse constructed below maps summable forcing into this domain.

On one cell $\omega=\omega_0+h t$, $-1\le t\le1$ (here $t$ is a parameter), represent the predictors by Chebyshev polynomials with Laurent coefficients in the time variable. Add the absolute norms over Chebyshev degrees. This is again a product norm bound by $T_iT_j=(T_{i+j}+T_{|i-j|})/2$. All Taylor or Newton searches used to propose coefficients are dispensable once the arrays have been formed. We interpret their binary values as exact data.

The starting values for E are those of M8 in [Šuvakov, Table I](https://arxiv.org/pdf/1312.7002). The SI and SC zero-angle endpoint files of [PC-14356](https://github.com/persach/pc-14356-bhh45/tree/c2907d9513dbdbdeb6c433fa43eeaaca2d6288f1) give I and C. An ordinary Runge–Kutta trajectory supplies a Fourier guess, scaled to period $2\pi$. We solve finite systems at Chebyshev nodes, extend the tail by division by the kinetic diagonal and refit the coefficients. The proof does not identify a conjectural exact orbit solely by numerical closeness to these seeds.

## 5. Certifying the inverse distances and forces

For each edge $r$ the six auxiliary polynomials $s,u,v,f_0,a_0,b_0$ approximate $s_*=1/|r|$, $u_*=r s_*$, $v_*=s_*^2$, $f_*=u_*v_*$, $a_*=s_*^3$, $b_*=a_*u_*^2$. The code bounds, in order, the norms of

$$
 rs-u,\quad u\bar u-1,\quad s^2-v,\quad uv-f_0,\quad vs-a_0,\quad u^2a_0-b_0
$$

by $e_1,\ldots,e_6$ using **full**, non-circular convolution. Write $S,U,V,A$ for the norms of $s,u,v,a_0$. With $\eta=e_2+e_1(2U+e_1)$ we have $\|r\bar r s^2-1\|\le\eta<10^{-4}$. The conjugate symmetry of $s$ makes it real in time. Its time mean is checked positive on the whole cell. Since it cannot vanish, it is positive everywhere. This proves separation for the predictor and permits the real branch of the binomial series.

A bound for $(1+e)^{-\alpha}-1$ in this algebra is $(1-\|e\|)^{-\alpha}-1$. At the above threshold the bounds are $0.501\eta$ and $1.501\eta$ for $\alpha=1/2,3/2$. Consequently the following majorants apply to the errors of the six polynomials.

$$
\begin{aligned}
 d_s &=0.501 S\eta, & d_u &= e_1+0.501(U+e_1)\eta,\\
 d_v &=e_3+d_s(2S+d_s), & d_0&=e_4+e_1V+(U+e_1)e_3,\\
 d_f &=d_0+1.501(\|f_0\|+d_0)\eta,\\
 d_a &=e_5+d_v S+(V+d_v)d_s,\\
 d_b &=e_6+d_u(2U+d_u)A+(U+d_u)^2d_a .
\end{aligned}
$$

For $d_f$ the uncorrected product is $rs^3$ and the correction has exponent $-3/2$. Each predictor distance is at least $(S+d_s)^{-1}$. In the physical solution we subtract the position error. A perturbation of a single edge, including $y-x$, is bounded by the norm of the pair perturbation.

The real derivative of the force is $v_1\mapsto -a_*v_1/2-3b_*\bar v_1/2$. Put $D_i=(A+d_a)/2+3(\|b_0\|+d_b)/2$ on edge $i$. The error of the assembled force derivative is at most $e=5\max_i(d_a/2+3d_b/2)$. Its full norm is at most $D=5\max_i D_i$ at unit masses. Indeed one input affects its own edge with absolute column sum 3 and the third with column sum 2. At unit masses the residual bound $r_0$ is the norm of the polynomial kinetic term minus $M(1)f_0$, plus $3\sum_i d_{f,i}$ and arithmetic allowances. Here $M(1)$ denotes three unit masses.

For the force Hessian use the local factorization $r^{-1/2}\bar r^{-3/2}$, or differentiate the preceding real derivative. The three coefficients for $rr,r\bar r,\bar r\bar r$ derivatives are
$\frac34 s_*^4\bar u_*$, $\frac34 s_*^4u_*$ and $\frac{15}{4}s_*^4u_*^3$. The mixed term occurs twice. At the predictor, bounds for the two types of factor are

$$
 H_1=(\|f_0\|+d_f)(V+d_v),\qquad
 H_3=(\|b_0\|+d_b)(S+d_s)(U+d_u).
$$

For an edge perturbation $h_1$ of norm $\le2\cdot10^{-6}$ we check $\|h_1/r\|\le 2\cdot10^{-6}(S+d_s)(U+d_u)<0.0002$. The two binomial factors of each Hessian coefficient have negative exponents summing to $-4$, so their combined norm is below $(1-0.0002)^{-4}<1.001$. This uses the increments $h_1/r$ and its conjugate and needs no global choice of a square root of $r$. We use $H=5\max_i 1.001(2.25H_1+3.75H_3)$, with additional enlargement in the code. The same column-sum argument applies to the bilinear norm since each edge of the second input has norm bounded by the full input norm.

## 6. A uniform inverse on the infinite sequence space

Fix the angle. At the predictor let $D_*$ be the derivative of the projected residual at unit masses. Precondition low modes $|j|\le K$ by a polynomial matrix $A(t)$ approximating the inverse of the finite derivative. On high modes use the exact diagonal $(j+\omega)^{-2}$, bounded by $\tau=(K+1-|\omega_0|-h)^{-2}$. Denote this block operator by $P$. The only finite matrix whose numerical inversion is used as input to the proof is subsequently tested by a product. In particular no accuracy assumption is made on a linear solver.

Let $R$ be the maximum column sum of the coefficientwise absolute sum of $A$ over Chebyshev degrees. The bounds for the action of $I-PD_*$ on the pair of low and high norms are encoded by

$$
 J=\begin{pmatrix}l&u\\ b&b\end{pmatrix},\qquad b=\tau D.
$$

Here $l$ bounds the low block defect with the polynomial derivative plus $Re$. For the high-input to low-output block define $\ell_i$ as the largest column sum bound for $A$ at output frequency $i$ of the derivative, inserting zero for omitted coordinates. Write $\alpha_{j,i},\beta_{j,i}$ for the absolute Chebyshev sums at mode $i$ of $a_0,b_0$ for edge $j$. Set

$$
 c_i=\tfrac12(3\max(\alpha_{1,i},\alpha_{2,i})+2\alpha_{3,i}),\qquad
 d_i=\tfrac32(3\max(\beta_{1,i},\beta_{2,i})+2\beta_{3,i}).
$$

Then we may take

$$
 u=Re+\max_{|j|>K}\sum_{|i|\le K}\ell_i(c_{i-j}+d_{i+j}).
$$

The plus sign inside $d$ is caused by conjugation. Only $|j|\le M+K$ can contribute to the sum, where $M$ is the Fourier cutoff of the auxiliary polynomials. Two ordinary convolutions suffice. The high output bounds follow directly from the force derivative since the diagonal cancels. Allowing a large $u$ here matters. Bounding the entire defect by a single column norm discarded useful cells in early attempts.

We test $l,b<1$ and $\Delta=(1-l)(1-b)-ub>0$. Hence $\sum J^s=(I-J)^{-1}$ for $s$ starting at zero. The low matrix $A$ is invertible by the low defect bound. For a summable right hand side $F$ the fixed point equation
$V=(I-PD_*)V+PF$ has a unique summable solution. The high-mode equation gives two summable derivatives, so the solution belongs to the domain of $D_*$ and $D_*V=F$. This also proves injectivity. Summing the two rows of the comparison inverse gives

$$
 \|D_*^{-1}\|\le Q=\frac{\max(R,\tau(1+u))}{\Delta}
$$

as a map from summable forcing to summable displacements. In the actual numerator the second factor can be reduced to $\tau(1-l+u)$.

### Bounding polynomials between mesh points

For the low product use $P_1(t)=I-A(t)D_{\rm poly}(t)$, with the low matrix built from $a_0,b_0$. For mass variations use the matrix $P_2(t)$ with three columns $A(t)\Pi_{\rm low} M(e_i)f_0(t)$, where $e_i$ are the unit mass coordinate vectors and $\Pi$ includes the residual projection. For $P_1$ use the induced 1-norm, for $P_2$ the sum of absolute entries. Degrees are at most $L=p+d$, with $p$ the degree of the orbit and auxiliaries, $d$ that of $A$, and $p\ge2$ in every cell.

We use a mesh including both endpoints and bound neighboring spacings in $\arccos t$ by $1.09/L$. The actual dyadic abscissae are checked. Their upper semicircle lifts have chord lengths below $1.08/L$ up to the small rounding allowance in §9, and $L\ge 10$. For a norming real functional at a maximizer of the norm, its value on $P_i(\cos v)$ is a trigonometric polynomial with second derivative bounded by $L^2\sup\|P_i\|$. At the maximum its first derivative vanishes, also at endpoints by evenness. Taylor's inequality at the nearest node gives the factor $(1-1.09^2/8)^{-1}<1.18$ used in the program.

For completeness, the derivative inequality follows by comparison with a sinusoid. If a real trigonometric polynomial bounded by one had derivative of magnitude greater than $L$, take a sinusoid of frequency $L$ and amplitude slightly above one agreeing in value there, with the same direction of crossing. At consecutive extrema of the sinusoid the difference has alternating strict signs. In the interval containing the chosen point it has at least three zeros since its crossing there goes in the opposite direction to that forced by the endpoint signs. This exceeds $2L$ zeros per circle, impossible after multiplication by $e^{iLv}$. Apply the first-derivative bound twice.

## 7. Mass perturbations and nonlinear closure

Put $\delta=2^{-35}$. The calculation does not invert a new matrix for every mass. For $|\Delta m_i|\le\delta$, the perturbation of the derivative at the predictor has norm at most $\delta D$ by the same absolute column bounds. The perturbed Hessian bound is $(1+\delta)H$. Let $Z_m$ bound the second polynomial norm of §6 and $F_h$ be three times the norm of the high part of $f_0$. The norm of the mass-dependent residual after applying $D_*^{-1}$ is at most $\delta\,C_m$ with

$$
 C_m=\frac{Z_m+\tau(1+u)F_h}{\Delta}+Q r_0.
$$

Indeed the two inhomogeneous terms before the comparison solve are bounded by $Z_m$ and $\tau F_h$ per unit of mass variation. The force approximation error costs at most $3Q\sum d_{f,i}\le Qr_0$. Keeping the action on the three mass columns avoids an especially pessimistic product of norms.

Use the linearized inverse at unit masses and set

$$
 Y=Q r_0+\delta C_m,\qquad Z=Q\delta D,\qquad L_2=Q(1+\delta)H,\qquad \rho=2Y .
$$

On the radius $\rho$ ball of displacements, apply $-D_*^{-1}$ to the residual at the predictor plus its increment with the linear part $D_*V$ removed. This formula extends to summable $V$ because the unbounded kinetic diagonal cancels. The map has norm at most $Y+Z\rho+L_2\rho^2/2$ and Lipschitz bound $Z+L_2\rho$. We verify $\rho<2\cdot10^{-6}$ and $2Z+L_2\rho<1$. The fixed point has two summable derivatives by the inverse argument. The same derivative estimate on line segments gives uniqueness up to the radius

$$
 r_{\rm uniq}=\min(1.99\cdot10^{-6},0.98(1-Z)/L_2).
$$

Uniform contraction gives continuous dependence. For consecutive predictors at their shared endpoint we pad with zero Fourier coefficients and bound their distance by $g_0$. The test is the smaller of $(g_0+\rho_1)/r_{\rm uniq,2}$ and $(g_0+\rho_2)/r_{\rm uniq,1}$ being below one. This proves equality of the actual solutions on the overlap. It is not necessary to identify the new Fourier roots with the previously published shooting roots.

## 8. The words and the enclosures

At $\omega=0$ we use the predictor at the left endpoint of the cell beginning there. The separation estimates give a straight homotopy from the solution to this predictor. To compute its braid we cover the time circle by four quadrants of the rational parametrization $(1+iu)/(1-iu)$, $u=(j+1/4)/1024$, $0\le j<1024$, and quarter rotations. Angular spacing is at most $2/1024$. Evaluate $x,y$ and round the vertices to the $2^{-28}$ grid. Over a cell the whole curve is within

$$
 E=\frac{2.01}{1024}\max_{v=x,y}\sum_j |j|\ |v_j|_1+2\cdot10^{-6}
$$

of either corresponding endpoint. At grid vertices $\hat x,\hat y$ choose the dyadic $\hat w$ by rounding their ratio. We check $|\hat x|>2E$ and $|\hat w\hat x-\hat y|<10^{-6}$. The actual shape in the cell is within

$$
 B_0=\frac{(1+|\hat w|)E+2\cdot10^{-6}}{|\hat x|-E}
$$

of $\hat w$. At every vertex $\min(|\hat w|,|\hat w-1|)>2B_0+10^{-5}$. Hence each segment of the polygon and its corresponding arc are in one disk avoiding both punctures, and similarly for the first coordinate and zero. The straight homotopies in the two factors are therefore valid.

Use the negative real ray for $x$, counting downward crossings positively. For $w$ use the same cut at zero for $b$ and the ray $(1,\infty)$ with upward crossings positive for $a$. The complement of these two cuts is simply connected, so the signed word gives the free class after cyclic reduction. All segment tests use integer cross multiplication on grid coordinates. Vertices on the cutting line are rejected. The raw words in the program, with upper case denoting inverse, are BAba on E and aaaa on I and C. BAba is cyclically equivalent to $bab^{-1}a^{-1}$.

### Numerical margins

The following bounds are rounded outwards from the archived Windows run. A second run on Linux is documented in [the reproduction notes](REPRODUCTION.md). The bounds apply uniformly, including endpoints. The join column is the largest of the minima in §7. The distance bounds are in §2.

| Family | Cells | Minimum comparison determinant | Maximum $2Z+L_2\rho$ | Maximum $\rho$ | Maximum join ratio |
|---|---:|---:|---:|---:|---:|
| E | 10 | $>0.852$ | $<0.620$ | $<2.42\cdot10^{-7}$ | $<0.381$ |
| I | 9 | $>0.946$ | $<0.115$ | $<6.19\cdot10^{-8}$ | $<0.063$ |
| C | 11 | $>0.962$ | $<0.149$ | $<3.87\cdot10^{-7}$ | $<0.0013$ |

For the smaller of the two consecutive mode magnitudes the proved lower bounds exceed $0.291,0.098,0.081$ on E, I, C respectively. The restored-equation margins exceed $0.916$ on E and $0.891$ on I. Each bound comes from the constant Chebyshev coefficient minus the absolute sum of the others and a safety margin $3\cdot10^{-5}$. For the sign of $J_0$ use disks centered at the two constant-in-parameter zero modes, with radii $r,s$ covering the parameter tails and the same margin. The error of their product is bounded by $r|y_0^{\rm ctr}|+s|x_0^{\rm ctr}|+rs$. These checks complete the proof of Theorem 1 under the arithmetic model below.

## 9. Arithmetic model and error accounting

This is a computer-assisted proof with explicit rounding budgets. It is not a proof-assistant formalization. Readers can regenerate all arrays from the source. The program treats numerical predictions, including the FFT, Newton solves and fitted inverse matrices, as arbitrary finite binary input. It requires ordinary IEEE binary64 real operations with rounding to nearest, gradual underflow, direct dot-product convolutions and classical double-precision matrix products. Fused multiply-add and changes of summation order within dot products are allowed. Reduced-precision products, algebraic fast matrix multiplication and FFT convolution in the verification stage are outside this model. There is no assumption of a validated numerical inverse from the linear algebra library.

Here are details for auditing bounds.py.

1. For a real sum of products with at most $m$ rounded operations along a term path use $\gamma_m=mu_0/(1-mu_0)$ times the sum of absolute products, $u_0=2^{-53}$. This follows by expanding the factors $1+\epsilon$ with $|\epsilon|\le u_0$. With complex numbers work componentwise, estimating by the real-plus-imaginary norm. The sum of absolute products over every coefficient of a convolution is at most the product of those two norms. The shorter vector has length at most 1001, even in the final $u^2a_0$ convolution. Fewer than 10000 rounding stages suffice per term path for a direct complex dot product and the extra low-part addition. The program uses $2\cdot10^{-12}$, and another $10^{-12}$ for the unsplit products.
2. To resolve the small residuals, split each Laurent row into a high part on a power-of-two grid and its remainder. The scaled high components have magnitude at most $2^{20}$ by the choice of the exponent of the largest magnitude. The high-high convolution is evaluated as four real convolutions. Each real or imaginary integer subtotal has magnitude at most $2\cdot1001\cdot 2^{40}<2^{53}$ before restoring the common scale. This part is exact apart from negligible underflow. The other products are $L_A B+H_A L_B$ for high and low parts $H,L$. Charge the dot-product budget to these alone, including subtraction to obtain the low parts. Powers of two are exact scalings. The $10^{-250}$ absolute allowance per product dominates binary64 underflow errors, including the sums and subsequent scaling of tiny terms in this calculation.
3. The residual starts at the negative target. Terms with at least one Chebyshev index zero are added first, high then low, charging $2\cdot10^{-16}$ times the resulting norm for each rounded addition. For the other pairs split the coefficient equally between the sum and difference degrees. If $P$ is the output row count, at most $2P$ such additions affect one row. The total starting magnitude of this phase is bounded by the final residual norm plus the magnitudes of all added terms and their rounding errors. The additional allowance $8\cdot10^{-16}(P+1)$ multiplies the sum of the product of the two positive-degree norms, the residual norm and prior errors. It covers this bound by $\gamma_{2P+3}$, including forming the recombined terms. The rounded third edge costs an additional $2\cdot10^{-16}\|X\|\|s\|$ in $e_1$. Two consecutive multiplications by the affine kinetic factor and the three-term force assembly have fewer than 24 stages along each product path. The allowance is $3\cdot10^{-15}$ times the absolute kinetic majorant plus four times the force norm.
4. Matrix sampling uses degrees at most 24 for each factor. On $[-1,1]$ a local error in the Chebyshev recurrence propagates by second-kind polynomials of magnitude at most the remaining degree plus one. Thus even a $10^{-15}$ error per stage gives less than $4\cdot10^{-13}$ absolute basis error (inductively the values stay below 1.001 in magnitude). The maximum matrix dimension is 1442. The allowance $10^{-10}R$ times the matrix coefficient majorant, plus $10^{-12}$, covers evaluation, assembly, multiplication and summation. The majorant for the derivative is $(K+|\omega_0|+h)^2+\sum(c_i+d_i)$ and for the three forcing columns together $4\|f_0\|$. These are absolute bounds before cancellation. In particular a $\gamma_{3000}$ matrix-product error and errors from at most 4326 terms in an output norm fit within this allowance. The cosine routine merely selects trial points. The semicircle ordinate is checked by squaring to $10^{-13}$, giving absolute error below $4\cdot10^{-7}$ even near an endpoint. This is smaller than the chord-to-angle slack for the degrees used.
5. The remaining positive bounds use short sums or norms of arrays with fewer than $10^7$ entries per reduction in the certificate. Even serial summation has relative error below $2\cdot10^{-9}$ per such reduction. The program inflates the comparison entries and the final positive estimates by factors at least $1.001$, and reduces the determinant by $0.999$ after inflating its subtrahends. In the archived run it exceeds 0.85. Bounds for $\eta$ and the neighborhood use thresholds far below the radii of convergence. For the polygon, elementary complex arithmetic on unit-modulus arguments over at most 1500 Horner and monomial steps with coefficient norm below 30 contributes less than $10^{-8}$ (use $30((1+10^{-13})^{1501}-1)$). The mesh and vertex allowances in §8 are larger. The quotient is checked by multiplication. The returned join distances include $10^{-11}$ for endpoint summation, and the inputs have norm below 30 in this run.

Output decimals are diagnostics. Strict inequalities are checked on the actual arrays. The publicly inspectable calculation, its assumptions and the analytic argument together constitute the certificate. The small mass box is a sufficient bound, with no assertion of optimality.
