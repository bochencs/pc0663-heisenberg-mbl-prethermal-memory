# PC-663 | Prethermal memory in the random-field Heisenberg chain

**Abstract.** A volume-uniform dynamical replacement theorem controls the first loss of local spin memory by the sum of incident resonant-dimer losses. Its leading disorder average is $d_j\pi L/[4W(L-1)]$, with boundary degree $d_j\in\{1,2\}$ and canonical correction $L/(L-1)$. The result is the error control for the interacting chain, not a new dimer coefficient.

## Model and main theorem

Take an open chain of even length $L\ge2$, with $\hbar=1$, $S_j^\alpha=\sigma_j^\alpha/2$ (Pauli matrices) and independent identically distributed fields $h_j\sim\mathrm{Unif}[-W,W]$. The isotropic spin-$1/2$ Hamiltonian is

$$
H=\sum_{j=1}^{L-1}(S_j^x S_{j+1}^x+S_j^y S_{j+1}^y+S_j^z S_{j+1}^z)+\sum_{j=1}^L h_j S_j^z.
$$

Write $S^z_{\rm tot}=\sum_j S_j^z$. The infinite-temperature canonical average is exactly $\tau(A)=\langle A\rangle_{S^z=0}=\operatorname{Tr}_{S^z_{\rm tot}=0}(A)/\binom{L}{L/2}$. With $A(t)=e^{itH}Ae^{-itH}$ and $Z=2S_j^z$, define

$$
\overline C_j(T)=\frac1T\int_0^T 4\,\langle S_j^z(t)S_j^z(0)\rangle_{S^z=0}\,dt
=\frac1T\int_0^T\tau(Z(t)Z)\,dt.
$$

**Prethermal memory.** For sufficiently large $W$, uniformly in $L,j$ and $0<T\le T^*=\exp(10^{-5}\log^2 W)$ (natural logarithms),

$$
\mathbb E\,\overline C_j(T)=1-\frac{d_j L}{4(L-1)}\frac{\pi}{W}
+O\!\left(W^{-1.04}+(WT)^{-1}\right).
$$

Here $\mathbb E$ averages the fields, $d_j\in\{1,2\}$ counts incident bonds (one at either end), and $L/(L-1)$ is the exact canonical enhancement of the leading loss. Along a bulk sequence $j\to\infty$ and $L-j\to\infty$, this gives

$$
1-\frac{\pi}{2W}+O\!\left(W^{-1.04}+(WT)^{-1}+L^{-1}\right),
$$

with the sharper size error $O(1/(WL))$ once $d_j=2$. The window grows faster than every power of $W$ but is finite at fixed disorder. This does **not** settle thermodynamic stability or instability of many-body localization.

## Dynamical replacement

Set $C(T)=\overline C_j(T)$, $d=d_j$, $r=\lfloor 0.001\log W\rfloor$ and $\operatorname{sinc}(x)=\sin(x)/x$ with value one at zero. On diagonal functions $\tau$ averages uniformly over balanced strings $s_i=\pm1$. For $e=(a,a+1)$ put missing spins equal to zero and define

$$
\delta_e=h_a-h_{a+1}+(s_{a-1}-s_{a+2})/2,\qquad
g_T(u)=\frac{1-\operatorname{sinc}(T\sqrt{1+u^2})}{1+u^2},\qquad
F_e(T)=\tau\big(\mathbf1_{s_a\ne s_{a+1}}g_T(\delta_e)\big).
$$

The stronger assertion controls the sample-dependent error **before** averaging over disorder:

$$
\mathbb E\sup_{0<T\le T^*}\left|1-C(T)-\sum_{e\ni j}F_e(T)\right|=O(W^{-1.04}).\tag{1}
$$

In particular, even at short times,

$$
\mathbb E C(T)=1-\frac{dL}{4(L-1)W}\int_{\mathbb R}g_T(u)\,du+O(W^{-1.04}).\tag{2}
$$

If $\max(j-1,L-j)\le r$, both statements extend to all positive times and the Cesàro limit. This covers every fixed length eventually as $W$ grows.

[Read the proof](PROOF.md). The argument isolates at most one small field direction in a logarithmic box, constructs a nearly conserved part of the spin and estimates the remaining transitions without a phase error growing linearly in time.

## Related work

- Janarek, Delande and Zakrzewski ([arXiv:1712.03776](https://arxiv.org/abs/1712.03776), Eqs. 7–9 and 14–15) derived the two-site resonant-dimer $\pi/(2W)$ leading loss for unit exchange in their imbalance model. The exact triangular average contains a subleading logarithm.
- Haldar, Scoquart, Alet and Laflorencie ([arXiv:2601.05177](https://arxiv.org/abs/2601.05177), Table I and Eqs. 4.2–4.5) gave the balanced orientation probabilities and the canonical $S^z_{\rm tot}=0$ enhancement $1+1/(L-1)=L/(L-1)$ in their autocorrelation model. Here (1) controls the full-chain replacement, including rare samples, rather than modeling the fluctuating fraction.
- De Roeck, Giacomin, Huveneers and Prośniak ([arXiv:2408.04338](https://arxiv.org/abs/2408.04338), 2024–2026) bound conductance. De Roeck, Huveneers, Meeus and Prośniak ([arXiv:2308.08462](https://arxiv.org/abs/2308.08462)) construct quasi-invariants. McDonough, Lemm and Lucas ([arXiv:2510.11831](https://arxiv.org/abs/2510.11831)) bound propagation under nonresonance. These quantities differ from the amplitude of local memory loss.
- Abanin, De Roeck, Ho and Huveneers (2017, [arXiv:1509.05386](https://arxiv.org/abs/1509.05386)) establish long prethermal lifetimes from separated energy scales. Imbrie (2016, [arXiv:1403.7837](https://arxiv.org/abs/1403.7837)) proves localization under a level-statistics assumption in a different chain. No such assumption enters (1).
- De Roeck and Imbrie (2017, [arXiv:1705.00756](https://arxiv.org/abs/1705.00756)) discuss stability and instability; Sierant et al. (2025, [arXiv:2403.07111](https://arxiv.org/abs/2403.07111)) review the difficulty of extrapolating finite-size and finite-time evidence. No priority or record-lifetime claim is made here.

## Reproduction

With Python 3.10 or newer and NumPy, SciPy and SymPy installed, run offline:

```sh
python certify_pc0663.py
shasum -a 256 -c SHA256SUMS.txt
```

1. **Exact checks.** SymPy verifies the rotating-spin identities and both triangular integrals in the proof. Rational inequalities check the power margins in thousandths, using positive exponential series truncations to bound logarithms.
2. **Tuned regression.** Full balanced-sector exact diagonalization (ED) at even lengths 2 through 14 (largest dimension 3432) uses seed $663+L$, $W=10^4$ and a forced central field difference of magnitude 0.37. The code compares losses at $T=3$ and the infinite-time plateau. Both are outside the generic window ($r=0$, $T^*\approx1.00084866$). The loose absolute tolerance 0.01 catches implementation errors, not violations of an asymptotic bound. These fields are not iid.
3. **Disorder average.** For each $W$, reset `default_rng(663)` and use 50 independent batches of 4000 four-site samples. Conditional on sites 1, 3 and 4, draw site 2 from an equal mixture of the box law and two unit Cauchys centered at sites 1 and 3, each normalized on the box. Multiply each loss by $(2W)^{-1}$ divided by the mixture density, without self-normalizing. This targets the iid law. The nondegenerate plateau uses the mean squared diagonal spin in the energy basis.

Reported values are $W$ times mean plateau loss ± one standard error across batches:

| $W$ | End (site 1) | Interior (site 2) |
|---:|---:|---:|
| 50 | 1.0577 ± 0.0027 | 2.0447 ± 0.0032 |
| 200 | 1.0496 ± 0.0031 | 2.0800 ± 0.0032 |
| 800 | 1.0504 ± 0.0039 | 2.0900 ± 0.0035 |
| Limit | $\pi/3\approx1.0472$ | $2\pi/3\approx2.0944$ |

Sampling errors exclude finite-disorder bias. At 800 both limits lie within two standard errors; at smaller disorder the interior bias is visible. The regression allows $4/W$ plus four standard errors and additionally checks three standard errors at 800. These floating-point checks do not prove the theorem.
