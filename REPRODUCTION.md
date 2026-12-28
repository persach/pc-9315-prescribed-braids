# Reproduction across two platforms

The author and the second AI referee ran the same Python verification sources with NumPy 2.3.5. The root JSON files record the original Windows x64 run with CPython 3.12.14. The [Linux directory](reproduction/linux/) holds the second run, made in a separate session on Linux x86_64 with CPython 3.12.16, glibc 2.41 and OpenBLAS 0.3.30. Both computations use a single BLAS thread. They share the implementation and arithmetic assumptions of §9.

The reviewer received revision 2 (input ZIP SHA-256 `c8667fc79a8779be5bc004a2653d83871e91e512ea18d7c6d69a0f7fe3be6477`). The calculation sources, input data, original run records and theorem statements are unchanged in revision 3. The logs keep the commands, times, numerical outputs and exit codes. Local executable, build and working-directory paths have been removed.

## Five families

Each row aggregates a complete run of one family. Numbers are rounded for comparison. The programs apply the strict inequalities before formatting the output. The Windows bounds in the paper refer to the specific predictors used in that run. Recomputing the approximate inputs on another system can change the diagnostics. In both runs the determinant stays positive, the score $2Z+L_2\rho$ stays below one, the radius is below its uniqueness bound and every required join ratio is below one. S uses one rectangle, so there is no internal join.

| Family | Run | Cells | Minimum determinant | Maximum score | Maximum radius | Maximum join ratio | Minimum separation bound |
|---|---|---:|---:|---:|---:|---:|---:|
| E | Windows | 10 | 0.8524473 | 0.6197560426 | 2.412215e-07 | 0.3805470 | 0.1858556 |
| E | Linux | 10 | 0.8524473 | 0.6224628618 | 2.422751e-07 | 0.3787236 | 0.1858556 |
| I | Windows | 9 | 0.9468084 | 0.1145716820 | 6.186706e-08 | 0.0620999 | 0.3243835 |
| I | Linux | 9 | 0.9468084 | 0.1182255950 | 6.200250e-08 | 0.0640799 | 0.3243835 |
| C | Windows | 11 | 0.9624092 | 0.1480361436 | 3.860237e-07 | 0.0012245 | 0.2952041 |
| C | Linux | 11 | 0.9624092 | 0.1480257636 | 3.859967e-07 | 0.0012349 | 0.2952041 |
| P | Windows | 4 | 0.8369708 | 0.0549306965 | 7.685796e-08 | 0.0419589 | 0.2826204 |
| P | Linux | 4 | 0.8369708 | 0.0551141312 | 7.711462e-08 | 0.0419077 | 0.2826204 |
| S | Windows | 1 | 0.8162489 | 0.0993669552 | 1.036997e-07 | — | 0.2824725 |
| S | Linux | 1 | 0.8162488 | 0.1037169118 | 1.082394e-07 | — | 0.2824725 |

## Four exterior scalar signs

The table gives the signed constant, total frequency variation, correction and remaining margin in units of $10^{-9}$. The margin is the absolute constant minus both allowances. Its smallest value occurs on the left face of P. All eight margins exceed the program threshold of one in these units.

| Face | Run | Constant | Variation | Correction | Margin |
|---|---|---:|---:|---:|---:|
| P left | Windows | -78.882216887 | 74.730717048 | 2.637752367 | 1.513747472 |
| P right | Windows | +66.553365400 | 46.513148095 | 2.161205649 | 17.879011655 |
| P left | Linux | -78.882216936 | 74.730717577 | 2.639606425 | 1.511892934 |
| P right | Linux | +66.553365456 | 46.513147947 | 2.139693678 | 17.900523832 |
| S left | Windows | +61.405727117 | 52.724039364 | 3.103235289 | 5.578452463 |
| S right | Windows | -48.192094400 | 40.972765939 | 2.684201221 | 4.535127240 |
| S left | Linux | +61.405727480 | 52.724040148 | 3.135388959 | 5.546298373 |
| S right | Linux | -48.192094301 | 40.972766639 | 2.711376351 | 4.507951311 |

The Linux run was followed by two exact polynomial checks on this face. The [direct calculation](reproduction/linux/exact_scalar_face.json) reconstructs the scalar and the full model row using dyadic arithmetic. It gives a margin above $1.513322602\cdot10^{-9}$. The [packed-integer calculation](reproduction/linux/exact-face-results.json) recomputes all six auxiliary force defects on each edge. It gives a margin above $1.882773642\cdot10^{-9}$. These are alternative estimates for the same sign. Both retain some bounds from the verified rectangle. Neither constitutes an independent implementation of the full existence proof.

**Frozen-input replay.** For the first P rectangle only, we then fed the saved Linux predictors $X,Y,A$ into the unchanged verifier on Windows. The [replay log](reproduction/windows-replay.log) shows the same printed binary64 values as the Linux JSON for the determinant, score, radius, scalar center, frequency variation and correction. The negative sign margin was $1.5118929335981065\cdot10^{-9}$. The optional companion archive `PC-9315-P-left-v3.zip` contains the actual arrays and the replay and exact-check scripts. It is unnecessary for regenerating the proof from the main sources.

## Additional checks

- The [variational comparisons](reproduction/linux/retrograde_checks.json) record rational bounds. After normalizing the doubled action as in the variational appendix, the trial action is below $2.110492$ and the collision action is above $2.15197848$. The difference of these two comparison constants is exactly $0.04148648$.
- The [anchor](reproduction/linux/anchor.log), [half-period](reproduction/linux/half.log) and [gap](reproduction/linux/gaps.log) commands all exited successfully. These calculations are used only for the optional extension.
- The second review also ran `bash verify.sh 4` with GNU G++ 14.2.0 in a clean working copy of the PC-14356 package. The [run log](reproduction/linux/prior-verify.log) reports 74 patches in four chains and the subsequent checks. There are 70 adjacent joins. The three outputs below were compared byte for byte with the original archive. Only Theorem 4 relies on that earlier continuation.

| Repeated PC-14356 output | SHA-256, identical for both copies |
|---|---|
| [summary.csv](reproduction/linux/PC-14356/summary.csv) | `08c5763cf6c25be0668b026bad69d6a7dd8347a4e327f20931a25c035593ed9e` |
| [verified.txt](reproduction/linux/PC-14356/verified.txt) | `3aaf1a563c3dc3e99090656c5c17fabb991ca74ebbd4beb69b3cdf04bf2a4662` |
| [spectrum/certificate_115.txt](reproduction/linux/PC-14356/spectrum/certificate_115.txt) | `bec60d8e7922450aef39173412ea8f6ff7cf161ca173e8164454461c5ac11788` |
