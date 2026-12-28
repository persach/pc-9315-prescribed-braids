# Two scalar crossings in a prescribed rotation interval

This is a self-contained addition to the Fourier calculation of Theorem 1. The input state in the program comes from the earlier symmetry-breaking search. It contributes a starting guess only. The proof here uses no result about the rank of the old shooting system.

## 1. A conditional equation with two parameters

Use the notation of the main proof. The full fixed-angle equation is poorly conditioned close to a bifurcation. Make one of the unknowns a prescribed coordinate instead. Use $g=2$, retain the same two phase gauges, and prescribe

$$
 \operatorname{Im}y_0=c+h t,\qquad -1\le t\le1 .
$$

Delete the imaginary $y_0$ row in addition to the two phase rows. Let $j_*$ denote this scalar row. This is code index g=3, with $8K+1$ low unknowns. Vary $\omega=w_0+d_w u$ independently, $|u|\le1$. Use the center and half-width $w_0=-43024368043\cdot2^{-38}$ and $d_w=2^{-14}$. Denote the two rectangles by P and S. Each row gives the exterior ends of a full rectangle.

| Rectangle | Range of $\operatorname{Im}y_0$ | Scalar sign at left | Scalar sign at right |
|---|---|---|---|
| P | $[-13,-2]/64$ | negative | positive |
| S | $[-16,-14]/64$ | positive | negative |

For P subdivide the prescribed coefficient at $-10/64,-7/64,-5/64$. Use the midpoint and half-width of each resulting cell for $c,h$. For S one cell suffices. For each of the three internal joins compare the endpoints as in §7 of the main proof, summing over the power index as well. This gives agreement for the whole frequency interval and mass box. The predictor is a polynomial in $T_i(t)u^j$ with degrees 14 and 4 and Laurent cutoff $M=295$. The preconditioner on $K=95$ has degree 8 in $t$ and is independent of $u$. The coefficient sums from the main proof now also sum absolutely over ordinary powers of $u$. The conditional problem is a contraction for the full product of each rectangle and the mass box. The scalar is evaluated on the *true conditional solution* by the estimates below. Continuity and opposite signs restore this last equation for each choice of frequency and masses. The argument from rotational and time invariance then restores both phase rows. Uniqueness of the scalar zero is unnecessary.

![The scalar residual on the two prescribed coefficient intervals](crossings.svg)

*Figure 1. Numerical illustration at equal masses. The blue, brown and green curves use the lower, central and upper rotation rates respectively. Curves are interpolations of finite Fourier calculations. The sign enclosures in §5 are used in the proof.*

## 2. Changes to the estimates

The products in the inverse-distance test use ordinary convolution in the power index. For power pair $(0,0)$ use the same operations as in the main calculation, including the target at degree zero. For all other pairs use the basic unsplit budget of §9 and add the resulting rows, then subtract the positive-degree target. A skipped product costs the product of the two norms. An additional $2\cdot10^{-14}$ times the sum of the computed product norms and the positive-degree target norm covers the outer additions. At most nine contributions enter any one power. The kinetic multiplier now shifts the power degree by one and is applied twice. The code zeros out the three deleted rows in the polynomial residual and uses the full force and rounding allowances. The inverse-distance and Hessian inequalities are unchanged.

To bound the finite inverse defect without introducing a second sampling mesh, write $Y_i$ for the coefficient of $u^i$ in the auxiliary array. Apply the matrix tests of §6 twice with $Y_0\pm Y_1$ and $w_0\pm d_w$. For this paragraph only, subscripts on $a,b,f$ refer to the power index of the force derivative and force polynomials. An affine combination of these two operator models with weights $(1\pm u)/2$ has defect bounded by the maximum of the two defects. This works also for the high-input to low-output block since $A(t)$ is held fixed. The difference in the kinetic diagonal is $d_w^2(u^2-1)$. Thus to each of the two low-output bounds add $R$ times

$$
 d_w^2+5\sum_{i\ge2}\left(\tfrac12\|a_i\|+\tfrac32\|b_i\|\right)+10^{-11}.
$$

The correction to the mass column bound is $R(3\sum_{i\ge2}\|f_i\|+10^{-11})$. The factor 3 bounds the sum of entries over all output rows and mass columns for each input force. Norms on arrays in these two expressions may sum over all edges. The $10^{-11}$ terms cover addition of the coefficients at the two signs under the verified array bound 500. Use the full series for high outputs, the derivative error and all other estimates. This proves the claimed contraction and the enclosure $\rho$ on both rectangles.

## 3. Evaluating the omitted row

Simply multiplying a force derivative bound by $\rho$ is too costly here. At each required end $t=\pm1$ select a real row $\Lambda$ supported on the low modes. Its entry at $j_*$ is one, its entries at the two phase rows are zero, and the remaining entries are the negative of the modeled omitted derivative row on the free columns times the fitted low inverse, at $u=0$. Only the resulting stored numbers are used, so accuracy in this choice is immaterial. Let $\ell=\|\Lambda\|_\infty$.

Compute the degree-four polynomial derivative model $D_i$ at that end, including the kinetic diagonal. Its power-one and power-two kinetic terms are $2d_w(j+w_0)$ and $d_w^2$ respectively. Compute

$$
 E=\sum_{i=0}^4\|(\Lambda D_i)_{\rm free}\|_\infty
$$

from columns of frequencies through $K+M$. Higher columns have no low output in the model. Add to $E$ the quantity

$$
 \ell\left(e+2\cdot10^{-10}((K+0.6)^2+10\|(a,b)\|)\right)
$$

and inflate by 1.01 to give $E_1$. Here $e$ is the full derivative error from §5 of the main proof. The matrix arithmetic budget covers five real row products of length at most 764, assembly and endpoint evaluations of degree 14. The sum of the absolute operator majorants fits in the indicated expression before multiplication by the roundoff factor.

At any conditional solution the omitted equation equals the full residual multiplied by $\Lambda$: all other retained rows vanish. At the predictor use only the omitted component of the polynomial residual at unit masses, say $\sum f_i u^i$. For the projected components use the residual bound $r_0$. The total error of the scalar approximation is bounded by

$$
 1.01\left[
 \ell\left(r_0+\delta(3\|f_{\rm force}\|+D\rho)
       +0.501H\rho^2\right)+E_1\rho+10^{-11}\right] .
$$

Here $f_{\rm force}$ denotes the three auxiliary force polynomials. Indeed the full approximation and arithmetic errors on the retained rows and omitted row together were included once in $r_0$. The linear correction uses only free columns, the mass difference is linear in the force, and Taylor's remainder uses the perturbed Hessian. The extra $10^{-11}$ covers evaluation of the scalar polynomial. The gap checked is $|f_0|-\sum_{i>0}|f_i|$ less the entire error. Thus no mesh assumption in the frequency variable enters the scalar signs.

## 4. Counting the solutions

The cut test of §8 in the main proof is applied at $u=0$ at one end of a parameter cell. Throughout the rectangles even the conditional functions, before the scalar vanishes, avoid collisions. Their braid class and the nonvanishing consecutive modes pass to the true solutions. At the anchors the central exponent is $-2$ and the word is $a^4$.

For $D_0,J_0$ evaluate the zero-frequency-in-time pair at $u=0$ and at $t=j/256$, $-256\le j\le256$. A uniform error on this pair in the sum norm is given by the norm of the positive powers of $u$, plus the sum of the norms at $u=0$ weighted by $i^2/256$ for Chebyshev index $i$, plus $6\cdot10^{-5}$. Indeed $|T_i'|\le i^2$ by the multiple-angle identity. The slack covers the displacement and evaluation errors. For an error bound $r$, the difference of moduli changes by at most $r$ and the product by at most $r(\max(|x_0|,|y_0|)+r)$ with the values taken at the node.

The explicitly checked inequalities are

$$
 \begin{array}{c|cc}
     & D_0 & J_0\\\hline
 \mathrm P & >0.030 & >0.006 \\
 \mathrm S & |D_0|<0.019 & >0.034
 \end{array}
$$

where the $J_0$ bound for S uses the archived numerical output. Only $0.006$ is required in either row. The transversality and consecutive-mode lower bounds exceed 0.84 and 0.14 respectively. Write $R$ for the operation $q(t)\mapsto\overline{q(-t)}$ in this paragraph only. It fixes the prescribed rotation and acts by conjugating each rotating coefficient. It preserves the braid here since both the central factor and the orientation of a meridian are reversed twice. It preserves $D_0$ and changes the sign of $J_0$. An exchange of 2 and 3 changes the signs of both invariants. As in Theorem 1, use exchanged input masses when necessary.

* The P solution, its $R$ image and their exchanged counterparts realize all four sign pairs of $(D_0,J_0)$ with $|D_0|>0.030$.
* The S solution and its $R$ image have opposite nonzero $J_0$ and $|D_0|<0.019$.
* The two C solutions have $J_0=0$ and opposite nonzero $D_0$.

Thus there are at least eight oriented labeled solutions. The least-return argument in §2 of the main proof applies verbatim.

**Even after further identifications.** Over least periods for reduced slopes, the pair windings have just one positive entry, on the 23 pair. A reflection alone or a reversal of time alone changes the number of positive entries. Any equivalence by a fixed permutation, a fixed orthogonal transformation, a time shift, possible time reversal and Newtonian similarity can therefore use only the identity or the 23 exchange on labels, and must pair reflection with time reversal. Normalize the least relative period before comparing. The absolute invariants just used distinguish P, S and C under every such equivalence. The additional retrograde solution of Corollary 3 for odd $k$ has winding one instead of four about the 23 puncture per least relative period. The exchange preserves that number here since $w$ has zero winding about 0. Thus **at least four** motions remain distinct even under all those identifications. This last assertion concerns the physical motions including their time parametrizations up to similarity.

## 5. Margins from the run

Entries for the four exterior ends are in units of $10^{-9}$. The central column bounds the absolute central coefficient from below. The next two columns bound the frequency variation and the error from above. Conservative independent rounding was used.

| End | Sign | Center magnitude | Variation | Error | Remaining margin exceeds |
|---|---|---:|---:|---:|---:|
| P left | − | 78.88 | 74.74 | 2.64 | 1.49 |
| P right | + | 66.55 | 46.52 | 2.17 | 17.85 |
| S left | + | 61.40 | 52.73 | 3.11 | 5.55 |
| S right | − | 48.19 | 40.98 | 2.69 | 4.51 |

All five determinants exceed 0.816, $2Z+L_2\rho<0.100$, $\rho<1.04\cdot10^{-7}$, and the maximum join ratio is below 0.042. The pair distances exceed 0.282. These diagnostics describe the archived Windows run of bifurcation.py in run-P.json and run-S.json. The [Linux run](REPRODUCTION.md) gives slightly different bounds and the same four strict signs. The calculation does not assert that there is exactly one crossing in either rectangle.
