# PC-9315 · Prescribing full twists in the planar Newtonian three-body problem

**Oleg Grudinov** · Independent researcher  
Partial result for [Physics Commons PC-9315](https://openrsi.foundation/openrsi-physics/commons/p/PC-009315/) · Revision 3 · 28 December 2026

**Main example.** At least nine oriented labeled periodic solutions realize $[a^{588}z^{-317}]$ over their least inertial periods, modulo time translation and common rotation. At least four remain distinct after permutations, spatial reflection, time reversal and Newtonian similarity.

## Scope and conventions

In the chart $x=q_2-q_1,\ w=(q_3-q_1)/x$, let $z$ be one positive full twist, $a,b$ the positive meridians of $1,0$ with constant $x$, $W=bab^{-1}a^{-1}$ and $B=z^{-2}a^4$. Take $n\ge1$ and $k\in\mathbb Z$. Theorems 1 and 2 and Corollary 3 apply to the full box $|m_i-1|\le2^{-35}$ after a common choice of mass unit.

* Every $[W^{\pm n}z^k]$ with $2|k|\le n$ is realized by a collision-free, inertially periodic orbit. For any fixed nonzero $k$ this yields infinitely many classes with identical pair windings over least periods.
* For $[B^nz^k]$ the Fourier calculation guarantees two motions for $k/n\in[-1/4,11/64]$, four for $[-1/16,1/8]$ and eight for $|k/n+43024368043/2^{38}|\le2^{-14}$. These periods are least for reduced fractions. Counts are for oriented labeled solutions modulo time shift and common rotation.
* A one-meridian variational orbit adds one more, also over its least period if the fraction is reduced with odd numerator. The example above has $k/n=-23/147$ and windings $(-317,-317,271)$. At $-18/115$ the lower bound is eight over least periods. A ninth orbit realizes the stated class on its fourth traversal.
* The optional Theorem 4 identifies the full lift of BHH:45. For equal masses it gives eight solutions at reduced slopes with $-0.9840\le 2\pi k/n\le-0.9830$ outside a finite exceptional set. On compact subsets avoiding those angles, persistence holds for nearby masses with no explicit radius. The explicit $2^{-35}$ box still applies on the separate interval in Theorem 2.

## Reading order

1. [The statements and independent Fourier proof](PROOF.md) give the pure braid convention, lifting formula, projected boundary equations, infinite-dimensional estimates, rounding model and words.
2. [Two scalar crossings](CROSSINGS.md) proves the uniform eight-solution count. A single real coordinate is prescribed temporarily. After a contraction in the remaining equations, a rigorous sign change restores the scalar.
3. [The additional retrograde solution](RETROGRADE.md) gives the analytic action estimate and distinguishes prime relative periods.
4. [Optional extension using PC-14356](BRIDGE.md) gives the BHH:45 computation, a second proof at one angle and the wider generic statement.
5. [Comparison and sources](RELATED.md) explains the roles of the known rotating Eight, BHH satellites, the reduced realization theorem, the insertion paper and Chen's retrograde minimizers.

The problem still asks for all noncentral classes and all central shifts. Neither a complete solution nor a stability theorem is claimed. This is a computer-assisted proof under stated floating-point assumptions, subject to expert review. It has no official machine checker.

## Reproduction

[Comparison of the Windows and Linux runs](REPRODUCTION.md) includes the different diagnostics, four scalar signs, a replay with fixed inputs and the scope of the additional checks.

The original calculations used CPython 3.12.14 and NumPy 2.3.5 on 64-bit Windows. No external files or network calls are needed for the new calculations. Run in this directory with a standard double-precision CPU build of NumPy.

~~~sh
python -m pip install numpy==2.3.5
python verify.py
python bifurcation.py
python anchor.py imported
python half.py imported imported
python gaps.py imported
~~~

The first two commands after installation are the entire numerical part of Theorems 1 and 2. They check 30 frequency cells and five cells with two independent parameters. The certificates are inequalities for the whole cells. The last three commands support the optional Theorem 4 only. The programs set one BLAS thread. To reduce peak memory use run one family at a time in fresh processes.

~~~sh
python verify.py E
python verify.py I
python verify.py C
python bifurcation.py P
python bifurcation.py S
~~~

The numerical predictors use FFT and linear solves. The validators take the resulting floating-point coefficients as exact inputs and recompute bounds by direct polynomial products. See §9 in PROOF.md for the precise arithmetic model. Any failure raises an exception. Different builds can yield slightly different upper bounds. The important outputs are successful checks with strict margins. Each successful family writes its own run-*.json, replacing the supplied record in the working copy. Keep the original ZIP when comparing runs.

* [computation.txt](computation.txt) contains the captured successful runs, grouped by family. Its labels show equivalent commands using the included input paths. This is the author's calculation.
* For E, I, C the integer interval endpoints in JSON are in units of $1/256$ turn. For P and S the integer endpoints are in units of $1/64$ of the prescribed imaginary coefficient. Scalar arrays give signed center, absolute variation, error, row norm and derivative bound. Every join is stored with the cell on its right.
* [log.md](log.md) gives the timestamped research record including failures. The optional command `python figure.py` regenerates the [illustrative curves](crossings.svg) and their CSV. The curves are finite-dimensional estimates and play no role in the certificate.

## Dependence on earlier work

[Issue 10732](https://github.com/OpenRSI-Foundation/physics-commons/issues/10732) links the [prior repository at c2907d9](https://github.com/persach/pc-14356-bhh45/tree/c2907d9513dbdbdeb6c433fa43eeaaca2d6288f1). The SI and SC endpoints and the I26-28 predictor provided numerical seeds. Only the optional extension invokes its shooting enclosures. To audit those enclosures from scratch follow that revision's README and verify.sh in its specified GNU environment. The second review also repeated that calculation under Linux. Three key outputs agreed byte for byte with the original archive.

The directory imported/ contains syzygies.py from that revision (Git blob 96ac7b23ea07ec45715f52c09b20b57ff5e5c838) and the SI-32--28 predictor and diagnostic from the earlier archive. The archive SHA-256 is `09f947d8fbf856cf210451867e6022adc71d93203a2f9bc0729aade1565f876e`. The predictor SHA-256 is `4c6e0849cae3b0100c28c407caced5a91419f2f2142270ed72462ec3983d6609`. The same archive supplies `imported/spectrum/certificate_115.txt` (SHA-256 `bec60d8e7922450aef39173412ea8f6ff7cf161ca173e8164454461c5ac11788`). The scripts anchor.py, half.py and gaps.py are new.

## Revision and disclosure

The second AI review examined revision 2. Revision 3 adds the second run, spells out the phase and variational arguments and clarifies the comparison with earlier work. The original source programs, inputs, Windows output records and theorem statements are unchanged. The results are conditional on the arithmetic assumptions of §9 and, for the extension, those of PC-14356.

AI assistance was used for literature searches, proof development, coding, computation, drafting and pre-submission review.
